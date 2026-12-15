import pandas as pd
from itertools import chain
import os
import io
import gzip
import base64
import binascii
import zlib
from cyvcf2 import VCF
import numpy as np
from .rle import rle
from .genome_builds import BUILD_NAMES, BuildError, detect_build, header_contigs
from .repeats import COMPARED_WITH
import logging


def parse_input(vcf_fofn, sample_info, repeats):
    # read the file of filenames
    fofn = pd.read_csv(
        vcf_fofn, header=None, names=["vcf", "build", "caller"], sep="\t"
    )
    # read in the VCFs
    calls = [
        parse_vcf(vcf, build, caller, repeats)
        for (vcf, build, caller) in fofn.itertuples(index=False, name=None)
    ]
    # make a dataframe and join with the sample info
    df = (
        pd.DataFrame(
            flatten(calls),
            columns=[
                "chrom",
                "gene",
                "sample",
                "allele",
                "length",
                "ref_diff",
                "sequence",
                "support",
                "dataset",
            ],
        )
        .set_index("sample", drop=False)
        .join(
            pd.read_csv(
                sample_info,
                sep="\t",
                usecols=[
                    "sample",
                    "Sex",
                    "Superpopulation code",
                    "source",
                    "hg38_path",
                ],
            )
            .set_index("sample")
            .rename(columns={"Superpopulation code": "Superpopulation"})
        )
    ).assign(Group="1000 Genomes")

    # for every repeat in the dataframe, divide the length by the motif length
    # playing a bit of a tricky game here, as the motif length for hg38 is used
    # this is under the very reasonable assumption that the motif length is the same for all genome builds
    # it is, at this stage, rather hard to run this function for multiple builds
    # but maybe one day this comes back to bite us
    df["length"] = df.apply(
        lambda x: x["length"] / repeats.motif_length(x["gene"], build="hg38"), axis=1
    ).round(2)
    df["ref_diff"] = df.apply(
        lambda x: x["ref_diff"] / repeats.motif_length(x["gene"], build="hg38"), axis=1
    ).round(2)
    # Remove duplicate hits for males on chrX
    df = df[
        ~(
            (df["chrom"] == "chrX")
            & (df["Sex"] == "male")
            & df.duplicated(subset=["dataset", "sample", "gene", "length"], keep="first")
        )
    ]
    return df


def parse_vcf(vcf, build, caller, repeats, name=None, dataset=None):
    """
    Parse a VCF file and return a list of calls
    The chromosome and position are used to get the gene from the repeats object
    If necessary, the chromosome is prefixed with "chr"
    Positions are matched exactly, so the bed file for genotyping should be the same as the one used for the repeats object here
    The calls are labelled with dataset, by default <caller>_<build>; an upload against
    another build than the cohort's (hg19) is labelled with the dataset it is compared with.

    This function expects that the VCF contains only one sample
    """
    caller_ = caller.lower()
    if dataset is None:
        dataset = f"{caller}_{build}"
    calls = []
    skipped = 0
    if name is None:
        name = os.path.basename(vcf).replace(".vcf.gz", "")
    for v in VCF(vcf):
        chrom = v.CHROM if v.CHROM.startswith("chr") else "chr" + v.CHROM
        if caller_ == "strdust":
            gene = repeats.coords_to_gene(chrom, v.POS, v.end, build=build)
        elif caller_ == "longtr":
            # LongTR may adjust the POS field to include a SNV https://github.com/gymrek-lab/LongTR/issues/8
            start = v.INFO.get("START")
            gene = repeats.coords_to_gene(chrom, start, v.end, build=build)
        else:
            raise ValueError("Unexpected caller")
        if gene is None:
            # log the first few only: an upload can contain many unrelated records
            if skipped < 5:
                logging.warning(
                    f"Skipping {chrom}:{str(v.POS)}-{str(v.end)} from {caller}:{build} in {name} - interval not found in bed file."
                )
            skipped += 1
            continue
        if caller_ == "strdust":
            frb = v.format("FRB")
            rb = v.format("RB")
            sup = v.format("SUP")
            if frb is None or rb is None:
                # STRdust's QUICKREF mode (hom-ref shortcut) emits only GT:SUP — no
                # per-allele FRB/RB assembly. Both alleles match REF, so derive lengths
                # from the REF sequence and set ref_diff to 0.
                ref_len = v.end - v.POS + 1
                full_lengths = [ref_len, ref_len]
                ref_diff = [0, 0]
                support = sup[0] if sup is not None else [-1, -1]
            else:
                full_lengths = frb[0]
                ref_diff = rb[0]
                support = sup[0]
        elif caller_ == "longtr":
            # GB is presented as 'x|y' with the difference with the reference per allele
            ref_diff = [int(i) for i in v.format("GB")[0].split("|")]
            # LongTR may adjust the POS field to include a SNV, and does not have a field for the full repeat length
            full_lengths = (
                ref_diff[0] + v.end - start + 1,
                ref_diff[1] + v.end - start + 1,
            )
            # LongTR does not have a field for the support, so I use the depth, which is the total number of reads
            # this is however not the support per allele, so I duplicate the total depth for both alleles
            support = (f"total:{v.format('DP')[0][0]}", f"total:{v.format('DP')[0][0]}")
        else:
            raise ValueError("Unexpected caller")
        genotype = v.genotypes[0]  # cyvcf2: allele indices followed by the phased flag
        if len(genotype) == 2:
            # Haploid call (STRdust >= 1.x with --haploid, e.g. chrX/chrY in males): one GT
            # allele and one value per FORMAT field. Older STRdust wrote these as a duplicated
            # diploid call, which the rest of the app expects (males on chrX are deduplicated
            # in parse_input), so the haploid allele is duplicated here to keep that contract.
            genotype = [genotype[0], genotype[0], genotype[1]]
            full_lengths = [full_lengths[0], full_lengths[0]]
            ref_diff = [ref_diff[0], ref_diff[0]]
            support = [support[0], support[0]]
        sequences = parse_alts(v.ALT, genotype)
        # missing genotypes end up as -2147483648 for FRB and RB.
        # that is odd and problematic, so I replace them with np.nan
        # I don't know if that is only the case for STRdust, or if it is a general issue
        calls.append(
            (
                chrom,
                gene,
                name,
                "Allele1",
                full_lengths[0] if full_lengths[0] > -2147483648 else np.nan,
                ref_diff[0] if ref_diff[0] > -2147483648 else np.nan,
                sequences[0],
                support[0],
                dataset,
            )
        )
        calls.append(
            (
                chrom,
                gene,
                name,
                "Allele2",
                full_lengths[1] if full_lengths[1] > -2147483648 else np.nan,
                ref_diff[1] if ref_diff[1] > -2147483648 else np.nan,
                sequences[1],
                support[1],
                dataset,
            )
        )
    if skipped:
        logging.warning(f"Skipped {skipped} records in {name} not overlapping a catalog locus.")
    return calls


def parse_alts(alts, genotype):
    sequences = []
    for phase in [0, 1]:
        if genotype[phase] in [0, -1]:
            sequences.append(None)
        elif genotype[phase] == 1:
            sequences.append(alts[0] if not alts[0] == "<DEL>" else None)
        elif genotype[phase] == 2:
            sequences.append(alts[1] if not alts[1] == "<DEL>" else None)
        else:
            # >2 ALT alleles in a single-sample VCF is unexpected for STRdust/LongTR output —
            # surface what was actually seen so the caller can report it clearly instead of
            # falling back to the generic "not a valid VCF" upload error.
            raise ValueError(
                f"Unexpected genotype index {genotype[phase]} (allele {phase}); "
                f"single-sample VCFs are expected to have at most 2 ALT alleles, got {len(alts)}: {alts}"
            )
    return sequences


def flatten(it):
    return chain.from_iterable(it)


# Limits on untrusted uploads. dcc.Upload's max_size is only enforced in the browser, so the
# server must check sizes itself. A gzip bomb of ~100 KB can expand to ~100 MB, hence the cap
# on the decompressed size. A VCF genotyped for the STRchive loci is far below these limits.
MAX_UPLOAD_BYTES = 100_000
MAX_DECOMPRESSED_BYTES = 20_000_000


class UploadError(ValueError):
    pass


class UploadBuildError(Exception):
    """The upload's reference genome cannot be compared with the selected dataset.
    The message is meant for the user."""


def vcf_header_text(data):
    """The meta-information lines of an uncompressed VCF, as text"""
    end = data.find(b"\n#CHROM")
    return data[: end if end != -1 else len(data)].decode("utf-8", errors="replace")


def resolve_upload_build(contigs, dataset, available_builds):
    """The build to look up the loci of an uploaded VCF in, for comparison with dataset.

    The build is recognised from the header's contig lengths; without them, the uploaded
    file is assumed to match the dataset. A VCF of a lookup-only build (hg19) is compared
    with the cohort of COMPARED_WITH[build]. Raises UploadBuildError otherwise."""
    caller, dataset_build = dataset.split("_")
    try:
        detected = detect_build(contigs)
    except BuildError as e:
        raise UploadBuildError(str(e)) from e
    if detected is None or detected == dataset_build:
        return dataset_build
    compared_with = COMPARED_WITH.get(detected, detected)
    if compared_with == dataset_build:
        if detected not in available_builds:
            raise UploadBuildError(
                f"VCFs from {BUILD_NAMES[detected]} are not supported by this version of the database"
            )
        return detected
    raise UploadBuildError(
        f"the VCF is from {BUILD_NAMES[detected]}: select the {caller}_{compared_with} dataset to compare it"
    )


def decode_upload(contents):
    """Decode a Dash upload (data URL with base64 payload) into uncompressed VCF bytes.
    Raises UploadError on malformed, oversized or over-expanding content."""
    if not isinstance(contents, str) or "," not in contents:
        raise UploadError("upload is not a base64 data URL")
    content_string = contents.split(",", 1)[1]
    # base64 inflates by 4/3; reject before decoding
    if len(content_string) > MAX_UPLOAD_BYTES * 4 // 3 + 4:
        raise UploadError("upload exceeds maximum size")
    try:
        decoded = base64.b64decode(content_string, validate=True)
    except (binascii.Error, ValueError) as e:
        raise UploadError(f"invalid base64 content: {e}") from e
    if decoded[:2] == b"\x1f\x8b":
        # GzipFile handles the multi-member streams of BGZF; read at most one byte past the cap
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(decoded)) as gz:
                decoded = gz.read(MAX_DECOMPRESSED_BYTES + 1)
        except (OSError, EOFError, zlib.error) as e:
            raise UploadError(f"invalid gzip content: {e}") from e
    if len(decoded) > MAX_DECOMPRESSED_BYTES:
        raise UploadError("decompressed upload exceeds maximum size")
    return decoded


def parse_vcf_bytes(data, build, caller, repeats, name, dataset=None):
    """Parse an in-memory (uncompressed) VCF without writing it to disk.
    The bytes go into an anonymous in-memory file (memfd, Linux) that cyvcf2 opens by its
    /proc path. A pipe does not work: cyvcf2 holds the GIL while blocked on the read, so a
    writer thread cannot fill it, and writing first deadlocks beyond the pipe buffer size."""
    fd = os.memfd_create("upload", os.MFD_CLOEXEC)
    try:
        with os.fdopen(os.dup(fd), "wb") as f:
            f.write(data)
        return parse_vcf(f"/proc/self/fd/{fd}", build, caller, repeats, name=name, dataset=dataset)
    finally:
        os.close(fd)


def parse_uploaded_vcf(contents, uploaded_filename, repeats, build, caller):
    """
    Parse the uploaded VCF file and return a dataframe
    :param contents: contents of the uploaded file
    :param uploaded_filename: name of the uploaded file
    :param repeats: repeats object
    :param build, caller: of the selected dataset the upload is compared with

    This function expects that the VCF contains only one sample
    The file is expected to be a VCF or a gzipped VCF. It is decoded from base64 and decompressed
    with a size cap, and kept in memory, never written to disk (the app promises users that
    uploads are not stored).

    The reference genome of the upload is recognised from its header. Raises UploadBuildError,
    with a message for the user, if it cannot be compared with the selected dataset. When it
    is compared across builds (hg19 with hg38), loci whose reference interval differs between
    the builds are left out; df.attrs["note"] then says so.
    """
    dataset = f"{caller}_{build}"
    note = None
    try:
        logging.info(f"Decoding {uploaded_filename!r}")
        decoded = decode_upload(contents)
        name = str(uploaded_filename).replace(".vcf", "").replace(".gz", "")
        vcf_build = resolve_upload_build(
            header_contigs(vcf_header_text(decoded)), dataset, repeats.builds()
        )
        calls = parse_vcf_bytes(decoded, vcf_build, caller, repeats, name=name, dataset=dataset)
        if vcf_build != build:
            comparable = repeats.comparable_genes(vcf_build, build)
            left_out = sorted({c[1] for c in calls} - comparable)
            calls = [c for c in calls if c[1] in comparable]
            note = f"{uploaded_filename}: {BUILD_NAMES[vcf_build]} VCF, compared with the {build} cohort"
            if left_out:
                note += f" (left out, as the locus differs between the builds: {', '.join(left_out)})"
        logging.info(f"Parsed {uploaded_filename!r}")
    except UploadBuildError as e:
        logging.warning(f"Rejected upload {uploaded_filename}: {e}")
        raise
    except UploadError as e:
        logging.warning(f"Rejected upload {uploaded_filename}: {e}")
        return None
    except OSError as e:
        # this happens when the file is not a VCF, or malformed
        logging.warning(e)
        return None
    except Exception as e:
        logging.error(e)
        return None
    else:
        if len(calls) == 0:
            logging.warning(f"No valid calls found in {uploaded_filename}")
            return None
        df = pd.DataFrame(
            calls,
            columns=[
                "chrom",
                "gene",
                "sample",
                "allele",
                "length",
                "ref_diff",
                "sequence",
                "support",
                "dataset",
            ],
        )
        # for every repeat in the dataframe, divide the length and ref_diff by the motif length
        df["length"] = df.apply(
            lambda x: round(
                x["length"] / repeats.motif_length(x["gene"], build=build), 2
            ),
            axis=1,
        )
        df["ref_diff"] = df.apply(
            lambda x: round(
                x["ref_diff"] / repeats.motif_length(x["gene"], build=build), 2
            ),
            axis=1,
        )
        df["Group"] = "Uploaded"
        df["Superpopulation"] = "Uploaded"
        df["Sex"] = "Uploaded"
        df.attrs["note"] = note
        return df


def stats(df):
    """Calculate summary statistics mean and standard deviation for the data"""
    return df.groupby(["dataset", "gene"])["length"].agg(["mean", "std"]).round(1)


def create_details_table(df, repeats):
    """
    Reformat the df to an easier format for querying the details per individual
    """
    # playing a bit of a tricky game here, as the motif length for hg38 is used
    # this is under the very reasonable assumption that the motif length is the same for all genome builds
    # it is, at this stage, rather hard to run this function for multiple builds
    # but maybe one day this comes back to bite us
    df["sequence_rle"] = df.apply(
        lambda x: rle(x["sequence"], repeats.motif_length(x["gene"], build="hg38")),
        axis=1,
    )
    logging.info("Creating run-length encoded sequences")
    df = (
        df.drop(columns=["Group", "chrom", "hg38_path", "sequence"])
        .round(1)
        .pivot(
            index=["dataset", "gene", "sample"],
            columns="allele",
            values=[
                "length",
                "ref_diff",
                "sequence_rle",
                "support",
                "Sex",
                "Superpopulation",
                "source",
            ],
        )
        .reset_index()
    )

    # fill in missing columns with the information from the other allele and assign to a new column
    df["sex"] = df[("Sex", "Allele1")].fillna(df[("Sex", "Allele2")])
    df["superpopulation"] = df[("Superpopulation", "Allele1")].fillna(
        df[("Superpopulation", "Allele2")]
    )
    df["data_source"] = df[("source", "Allele2")].fillna(df[("source", "Allele1")])

    return df.drop(
        columns=[
            ("Sex", "Allele1"),
            ("Sex", "Allele2"),
            ("Superpopulation", "Allele1"),
            ("Superpopulation", "Allele2"),
            ("source", "Allele1"),
            ("source", "Allele2"),
        ]
    ).set_index("sample")
