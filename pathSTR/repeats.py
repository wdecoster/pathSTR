import json
import logging
import os

import pandas as pd

from pathSTR.segment import canonical, primitive

# The STRchive release the database is built from. Pinned so that the catalog the
# genotyping workflow uses and the one the web app reads are always the same release.
# Bump this (and rerun the workflow and the database build, and regenerate the shipped
# motif classes with `python -m pathSTR.repeats`) to update STRchive.
STRCHIVE_VERSION = "v2.30.0"


def strchive_url(path, version=STRCHIVE_VERSION):
    """URL of a file in the STRchive repository at a release tag"""
    return f"https://raw.githubusercontent.com/dashnowlab/STRchive/{version}/{path}"


# The builds of the cohort datasets, and those only used to look up loci of uploaded VCFs.
# Uploads against a lookup build are compared with the cohort of COMPARED_WITH[build].
COHORT_BUILDS = ["hg38", "t2t"]
LOOKUP_BUILDS = ["hg19"]
COMPARED_WITH = {"hg19": "hg38"}

# Loci whose TRGT region includes a flanking repeat that pathogenic_min does not count:
# their threshold is raised by the length of that flank (see Repeats.add_flank_to_threshold).
# Temporary, until STRchive settles how the threshold relates to the TRGT region.
FLANK_IN_THRESHOLD = {"CCD_RUNX2"}

# STRchive's classes of the motifs observed at a locus, in the order they are listed in
MOTIF_CLASSES = ("pathogenic", "benign", "reference", "unknown")
# These classes, per STRchive locus id, for STRCHIVE_VERSION. Shipped with the app rather
# than stored in the database, so that existing databases get them without a rebuild.
# Regenerate with `python -m pathSTR.repeats` when bumping STRCHIVE_VERSION.
MOTIF_CLASSES_FILE = os.path.join(os.path.dirname(__file__), "strchive_motifs.json")


def strchive_motif_classes(version=STRCHIVE_VERSION):
    """
    From STRchive-loci.json: per locus id, its motifs per class in reference orientation
    (as the sequences STRdust reports), the same in gene orientation (as "<class>_gene",
    not for the reference motif) and the gene's strand
    """
    loci = pd.read_json(strchive_url("data/STRchive-loci.json", version))
    classes = {}
    for locus in loci.to_dict(orient="records"):
        entry = {"strand": locus.get("gene_strand")}
        for c in MOTIF_CLASSES:
            entry[c] = list(locus.get(f"{c}_motif_reference_orientation") or [])
            if c != "reference":
                entry[f"{c}_gene"] = list(locus.get(f"{c}_motif_gene_orientation") or [])
        classes[locus["id"]] = entry
    return {"version": version, "loci": classes}


def load_motif_classes(path=MOTIF_CLASSES_FILE):
    """The shipped motif classes (see strchive_motif_classes), or None if there are none"""
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError) as e:
        logging.warning(f"Could not read STRchive motif classes from {path}: {e}")
        return None


class Repeats(object):
    def __init__(self, df=None, build=COHORT_BUILDS + LOOKUP_BUILDS):
        if df is not None:
            self.df = df
        else:
            self.df = pd.concat(self.get_repeat_info(b) for b in build)
        self._build_overlap_index()
        classes = load_motif_classes()
        self._motif_classes = classes["loci"] if classes else {}

    def _build_overlap_index(self):
        """Per-(build, chrom) list of (start, end, name) for overlap-based locus lookup.
        Used by `coords_to_gene` because the (start, end) reported by callers can vary by a
        few bp depending on the genotyper's anchoring convention (STRdust historically used
        POS=BED.start, then POS=BED.start+1, current builds POS=BED.start+2). An exact
        coordinate match is too brittle; an overlap test tolerates all conventions while
        STRchive's loci are far enough apart that ambiguity is not a concern."""
        self._intervals = {}
        for idx, row in self.df.iterrows():
            chrom, coords = idx.split(":")
            start_s, end_s = coords.split("-")
            self._intervals.setdefault((row["build"], chrom), []).append(
                (int(start_s), int(end_s), row["name"])
            )

    def get_repeat_info(self, build):
        """
        This function parses a bed file as obtained from STRchive, which is intended for TRGT, but also works for STRdust.
        Also a CSV is downloaded, with extra information about the repeats.
        A dataframe is constructed, which is the data underlying the Repeats class instance

        The motif length that is used for e.g. kmer plots is the shortest motif that is not 1.
        Using the longest motif causes kmer file sizes to explode for genes with long motifs.
        """
        urls = {
            "hg38": strchive_url("data/catalogs/STRchive-disease-loci.hg38.TRGT.bed"),
            "t2t": strchive_url("data/catalogs/STRchive-disease-loci.T2T-chm13.TRGT.bed"),
            "hg19": strchive_url("data/catalogs/STRchive-disease-loci.hg19.TRGT.bed"),
        }
        bed = pd.read_csv(
            urls[build], sep="\t", header=None, names=["chrom", "start", "end", "info"]
        )
        bed["reflen"] = bed["end"] - bed["start"]
        # isolating the id to match up with the repeat info csv that is downloaded from STRchive
        bed["id"] = bed["info"].apply(
            lambda x: [i for i in x.split(";") if i.startswith("ID=")][0].replace(
                "ID=", ""
            )
        )
        # download the csv file from STRchive, and join it with the bed file to get the pathogenic_min length column
        # (and the coordinates of the pathogenic repeat itself, see add_flank_to_threshold)
        bed = bed.join(
            pd.read_json(strchive_url("data/STRchive-loci.json"))
            .set_index("id")[["pathogenic_min", f"start_{build}", f"stop_{build}"]]
            .rename(columns={f"start_{build}": "strchive_start", f"stop_{build}": "strchive_stop"}),
            on="id",
        )

        # the TRGT bed file has as ID the <disease>_<gene> and we only care about the gene for pathSTR
        bed["name"] = bed["id"].apply(lambda x: x.split("_")[1])
        # in case there are duplicates in the name column, use the original ID from the info field
        dups = bed.duplicated(subset="name", keep=False)
        bed.loc[dups, "name"] = bed.loc[dups, "info"].apply(
            lambda x: [
                Repeats.fix_name(i) for i in x.split(";") if i.startswith("ID=")
            ][0].replace("ID=", "")
        )
        # extracting the motifs and their length based on the bed info field
        bed["motifs"] = bed["info"].apply(self.get_motifs)
        bed["motif_length"] = bed["motifs"].apply(self.get_motif_length)
        bed = self.add_flank_to_threshold(bed).drop(columns=["strchive_start", "strchive_stop"])
        # currently overwriting the id field of the table, but it would make more sense to have a more descriptive column name, e.g. "coords"
        bed["id"] = (
            bed["chrom"] + ":" + bed["start"].astype(str) + "-" + bed["end"].astype(str)
        )
        bed["build"] = build
        return bed.set_index("id")

    @staticmethod
    def add_flank_to_threshold(bed):
        """
        Raise pathogenic_min of the loci in FLANK_IN_THRESHOLD by the flanking repeat that the
        TRGT catalog includes, in motif units. pathogenic_min counts the pathogenic repeat only,
        while STRdust reports the length of the whole TRGT region.

        Since STRchive v2.24.2 the TRGT region of RUNX2 also spans the adjacent CAG tract
        (flank_repeat in locus_structure, 69 bp in hg38), so most samples would look pathogenic.
        STRchive's own coordinates (start_<build>/stop_<build>) still cover the GCN tract only.

        >>> bed = pd.DataFrame({"id": ["CCD_RUNX2", "HD_HTT"], "start": [45422681, 3074876],
        ...     "end": [45422801, 3074966], "strchive_start": [45422750, 3074876],
        ...     "strchive_stop": [45422801, 3074933], "pathogenic_min": [20.0, 36.0],
        ...     "motif_length": [3, 3]})
        >>> Repeats.add_flank_to_threshold(bed)["pathogenic_min"].tolist()
        [43.0, 36.0]
        """
        bed = bed.copy()
        loci = bed["id"].isin(FLANK_IN_THRESHOLD)
        flank_bp = (bed["strchive_start"] - bed["start"]).clip(lower=0) + (
            bed["end"] - bed["strchive_stop"]
        ).clip(lower=0)
        bed.loc[loci, "pathogenic_min"] += flank_bp[loci] / bed.loc[loci, "motif_length"]
        return bed

    @staticmethod
    def fix_name(name):
        return f"{name.split('_')[1]}_{name.split('_')[0]}"

    @staticmethod
    def get_motifs(info):
        """
        For every info field from the bed file, get the value at the MOTIFS key
        """
        return [
            i.replace("MOTIFS=", "").split(",")
            for i in info.split(";")
            if i.startswith("MOTIFS=")
        ][0]

    @staticmethod
    def get_motif_length(motifs):
        """
        Return the length of the shortest motif that is not 1
        Falls back to 1 if all motifs have length 1
        """
        lengths = sorted([len(m) for m in motifs])
        # Return the first motif length that is not 1, or 1 if all are 1
        for length in lengths:
            if length > 1:
                return length
        return lengths[0]

    def strchive_version(self):
        """The STRchive release the repeat catalog was read from"""
        return STRCHIVE_VERSION

    def query(self, dataset, gene, column):
        """
        Generic method to query the dataframe based on a dataset, gene and column (or list of columns).
        Raises KeyError if no row matches — the caller is responsible for handling it. We don't
        sys.exit here because this method is called from Dash callbacks; a missing gene must not
        bring down the whole server.
        """
        build = dataset.split("_")[1]
        try:
            return self.df.loc[
                (self.df["build"] == build) & (self.df["name"] == gene), column
            ].values[0]
        except IndexError as e:
            logging.error(f"Query in repeats failed for build={build}, gene={gene}, column={column}")
            raise KeyError(
                f"No repeat entry for build={build}, gene={gene}"
            ) from e

    def builds(self):
        return set(self.df["build"])

    def comparable_genes(self, build, other):
        """Genes with the same reference interval length and motifs in both builds, so that
        allele lengths and differences from the reference compare between them."""
        cols = ["name", "reflen", "motifs"]
        a = self.df.loc[self.df["build"] == build, cols].set_index("name")
        b = self.df.loc[self.df["build"] == other, cols].set_index("name")
        shared = a.index.intersection(b.index)
        return {
            g for g in shared
            if a.at[g, "reflen"] == b.at[g, "reflen"]
            and list(a.at[g, "motifs"]) == list(b.at[g, "motifs"])
        }

    def motif_length(self, gene, dataset=None, build=None):
        if not build and not dataset:
            raise ValueError("Either build or dataset must be given")
        if dataset:
            return self.query(dataset, gene, "motif_length")
        else:
            # use dummy dataset name
            return self.query(f"dataset_{build}", gene, "motif_length")

    def motifs(self, gene, dataset):
        return self.query(dataset, gene, "motifs")

    def motif_class_lists(self, gene, dataset):
        """
        STRchive's motifs of a locus per class (see MOTIF_CLASSES), in reference orientation,
        and per class but the reference in gene orientation (as "<class>_gene"), plus the
        gene's strand (see strchive_motif_classes). Empty if they are not known.
        """
        if "info" not in self.df.columns:
            return {}
        locus_id = self.query(dataset, gene, "info").split(";")[0].removeprefix("ID=")
        return self._motif_classes.get(locus_id, {})

    def motif_classes(self, gene, dataset):
        """For a locus, the STRchive classes of every motif, keyed by its canonical form (see
        classify_motifs)"""
        return classify_motifs(self.motif_class_lists(gene, dataset))

    def coords_to_gene(self, chrom, start, end, build):
        """Return the catalog gene whose interval overlaps the query, or None.

        Overlap is half-open: a catalog [s, e) and query [start, end) match iff s < end
        and e > start. This tolerates the small anchor/padding differences that arise
        between STRdust versions (and between STRdust and LongTR) — e.g. POS = BED.start
        + 0, +1, or +2 all still resolve to the same locus.
        """
        chrom_norm = chrom if chrom.startswith("chr") else f"chr{chrom}"
        intervals = self._intervals.get((build, chrom_norm), [])
        matches = [name for (s, e, name) in intervals if s < end and e > start]
        if not matches:
            return None
        if len(matches) > 1:
            logging.warning(
                f"Multiple catalog hits for {chrom_norm}:{start}-{end} in {build}: "
                f"{matches} — returning first."
            )
        return matches[0]

    def gene_to_coords(self, gene, dataset):
        build = dataset.split("_")[1]
        return self.df.loc[
            (self.df["name"] == gene) & (self.df["build"] == build)
        ].index[0]

    def pathogenic_min_length(self, gene, dataset):
        return self.query(dataset, gene, "pathogenic_min")

    def reflen(self, gene, dataset, unit="units"):
        if unit == "units":
            return self.query(dataset, gene, "reflen")
        elif unit == "bp":
            return self.query(dataset, gene, "reflen") * self.motif_length(
                gene, dataset
            )
        else:
            raise ValueError("unit must be 'bp' or 'units'")

    def start(self, gene, dataset):
        return self.query(dataset, gene, "start")

    def end(self, gene, dataset):
        return self.query(dataset, gene, "end")

    def chrom(self, gene, dataset):
        return self.query(dataset, gene, "chrom")

    def coords(self, gene, dataset):
        return self.query(dataset, gene, ["chrom", "start", "end"])


def classify_motifs(lists):
    """
    The STRchive classes of a locus's motifs, keyed by the motif's canonical form (smallest
    rotation of its shortest repeating unit), so that every phase and spelling of a motif
    finds its classes. A motif can have more than one class (RFC1's AAAAG is both the
    reference motif and benign). Motifs with an N match no sequence and are left out.

    >>> classes = classify_motifs({"pathogenic": ["AAGGG"], "benign": ["AAAAG"],
    ...     "reference": ["AAAAG"], "unknown": ["AAAAA"]})
    >>> classes["AAGGG"], classes["AAAAG"], classes["A"]
    (['pathogenic'], ['benign', 'reference'], ['unknown'])
    """
    classes = {}
    for c in MOTIF_CLASSES:
        for m in lists.get(c, []):
            m = str(m).upper()
            if not m or "N" in m:
                continue
            key = canonical(primitive(m))
            if c not in classes.setdefault(key, []):
                classes[key].append(c)
    return classes


def motif_class_label(unit, classes):
    """
    A unit or k-mer with its STRchive classes appended, as shown in legends and on hover

    >>> classes = {"AAGGG": ["pathogenic"], "A": ["unknown"]}
    >>> motif_class_label("GGGAA", classes), motif_class_label("AAAAA", classes)
    ('GGGAA (pathogenic)', 'AAAAA (unknown)')
    >>> motif_class_label("ACAGG", classes), motif_class_label("other", classes)
    ('ACAGG', 'other')
    """
    if not classes or not isinstance(unit, str) or unit == "other":
        return unit
    found = classes.get(canonical(primitive(unit.upper())))
    return f"{unit} ({', '.join(found)})" if found else unit


if __name__ == "__main__":
    # regenerate the shipped motif classes for STRCHIVE_VERSION
    with open(MOTIF_CLASSES_FILE, "w") as f:
        json.dump(strchive_motif_classes(), f, indent=1, sort_keys=True)
        f.write("\n")
    print(f"Wrote the motif classes of STRchive {STRCHIVE_VERSION} to {MOTIF_CLASSES_FILE}")
