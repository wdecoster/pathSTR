import base64
import unittest

import pandas as pd

from pathSTR import parse_input as parse
from pathSTR.genome_builds import CONTIG_LENGTHS, BuildError, detect_build, header_contigs
from pathSTR.repeats import Repeats

HG18_CHR1 = 247249719


def contigs(build, names=("1", "2", "X")):
    return {f"chr{n}": CONTIG_LENGTHS[build][n] for n in names}


class DetectBuildTests(unittest.TestCase):
    def test_supported_builds_are_recognised(self):
        for build in ["hg19", "hg38", "t2t"]:
            self.assertEqual(detect_build(contigs(build)), build)

    def test_contig_names_without_chr_prefix(self):
        # b37 / GRCh37 naming
        b37 = {n: CONTIG_LENGTHS["hg19"][n] for n in ["1", "2", "X", "Y"]}
        self.assertEqual(detect_build(b37), "hg19")

    def test_any_main_chromosome_identifies_the_build(self):
        self.assertEqual(detect_build(contigs("hg19", names=("X",))), "hg19")

    def test_other_contigs_are_ignored(self):
        header = {**contigs("hg38"), "chrUn_KI270302v1": 2274, "chrM": 16569, "HLA-A*01:01:01:01": 3503}
        self.assertEqual(detect_build(header), "hg38")

    def test_no_main_chromosomes_is_undetermined(self):
        self.assertIsNone(detect_build({}))
        self.assertIsNone(detect_build({"chrM": 16569}))

    def test_unknown_build_is_rejected(self):
        with self.assertRaisesRegex(BuildError, "could not be recognised.*247,249,719"):
            detect_build({"chr1": HG18_CHR1})

    def test_mixed_builds_are_rejected(self):
        with self.assertRaisesRegex(BuildError, "different reference genomes"):
            detect_build({"chr1": CONTIG_LENGTHS["hg19"]["1"], "chr2": CONTIG_LENGTHS["hg38"]["2"]})
        with self.assertRaisesRegex(BuildError, "different reference genomes"):
            detect_build({"chr1": CONTIG_LENGTHS["hg38"]["1"], "chr2": 1234})

    def test_main_chromosome_lengths_are_unique_across_builds(self):
        lengths = [n for table in CONTIG_LENGTHS.values() for n in table.values()]
        self.assertEqual(len(lengths), len(set(lengths)))


class HeaderContigsTests(unittest.TestCase):
    def test_contig_lines_are_parsed(self):
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=249250621>\n"
            "##contig=<ID=2,assembly=b37,length=243199373,md5=abc>\n"
            "##contig=<ID=chrNoLength>\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "##contig=<ID=chr3,length=1>\n"
        )
        self.assertEqual(header_contigs(header), {"chr1": 249250621, "2": 243199373})

    def test_header_text_stops_at_column_line(self):
        data = b"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1>\n#CHROM\tPOS\nchr1\t5\n"
        self.assertEqual(parse.vcf_header_text(data), "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1>")


class ResolveUploadBuildTests(unittest.TestCase):
    available = {"hg19", "hg38", "t2t"}

    def resolve(self, build, dataset, available=None):
        header = contigs(build) if build else {}
        return parse.resolve_upload_build(header, dataset, available or self.available)

    def test_matching_build(self):
        self.assertEqual(self.resolve("hg38", "STRdust_hg38"), "hg38")
        self.assertEqual(self.resolve("t2t", "STRdust_t2t"), "t2t")

    def test_without_contigs_the_dataset_build_is_assumed(self):
        self.assertEqual(self.resolve(None, "STRdust_t2t"), "t2t")

    def test_hg19_is_compared_with_hg38(self):
        self.assertEqual(self.resolve("hg19", "STRdust_hg38"), "hg19")

    def test_hg19_against_t2t_names_the_dataset_to_select(self):
        with self.assertRaisesRegex(parse.UploadBuildError, "select the STRdust_hg38 dataset"):
            self.resolve("hg19", "STRdust_t2t")

    def test_other_build_names_the_dataset_to_select(self):
        with self.assertRaisesRegex(parse.UploadBuildError, "T2T-CHM13: select the STRdust_t2t dataset"):
            self.resolve("t2t", "STRdust_hg38")

    def test_hg19_needs_the_hg19_catalog_in_the_database(self):
        with self.assertRaisesRegex(parse.UploadBuildError, "not supported by this version of the database"):
            self.resolve("hg19", "STRdust_hg38", available={"hg38", "t2t"})

    def test_unknown_build(self):
        with self.assertRaisesRegex(parse.UploadBuildError, "could not be recognised"):
            parse.resolve_upload_build({"chr1": HG18_CHR1}, "STRdust_hg38", self.available)


class Hg19UploadTests(unittest.TestCase):
    """HG00096 genotyped by STRdust v1.7.0 on hg19: DAB1 has the same reference interval in
    hg19 and hg38, MUC1 does not (1049 vs 3734 bp)."""

    def setUp(self):
        rows = [
            ("chr1:57832715-57832793", "hg19", "DAB1", 78, ["GAAAT", "TGAAA", "AAAAT"]),
            ("chr1:155160981-155162030", "hg19", "MUC1", 1049, ["CCG" * 20]),
            ("chr1:57367043-57367121", "hg38", "DAB1", 78, ["GAAAT", "TGAAA", "AAAAT"]),
            ("chr1:155188505-155192239", "hg38", "MUC1", 3734, ["CCG" * 20]),
        ]
        df = pd.DataFrame(rows, columns=["id", "build", "name", "reflen", "motifs"]).set_index("id")
        df["motif_length"] = df["motifs"].apply(Repeats.get_motif_length)
        self.repeats = Repeats(df=df)
        with open("test/HG00096_strdust_v1.7_hg19.vcf.gz", "rb") as f:
            self.upload = "data:application/gzip;base64," + base64.b64encode(f.read()).decode()

    def test_hg19_upload_is_labelled_as_hg38_without_incomparable_loci(self):
        df = parse.parse_uploaded_vcf(self.upload, "HG00096.vcf.gz", self.repeats, "hg38", "STRdust")
        self.assertEqual(set(df["dataset"]), {"STRdust_hg38"})
        self.assertEqual(set(df["gene"]), {"DAB1"})
        # lengths in motif units, as for the hg38 call of the same sample
        self.assertEqual(sorted(df["length"]), [14.6, 16.6])
        self.assertIn("compared with the hg38 cohort", df.attrs["note"])
        self.assertIn("MUC1", df.attrs["note"])

    def test_hg19_upload_against_t2t_is_rejected(self):
        with self.assertRaises(parse.UploadBuildError):
            parse.parse_uploaded_vcf(self.upload, "HG00096.vcf.gz", self.repeats, "t2t", "STRdust")



class RejectedUploadsMessageTests(unittest.TestCase):
    def test_single_file(self):
        import app
        self.assertEqual(
            app.rejected_uploads_message([("a.vcf.gz", "the VCF is from T2T-CHM13")], 1),
            "Could not use a.vcf.gz: the VCF is from T2T-CHM13.",
        )

    def test_every_rejected_file_is_named(self):
        import app
        message = app.rejected_uploads_message(
            [("a.vcf.gz", "from hg19/GRCh37"), ("c.vcf.gz", "from hg38/GRCh38")], 3
        )
        self.assertTrue(message.startswith("Could not use 2 of 3 files, so nothing was uploaded."))
        self.assertIn("a.vcf.gz: from hg19/GRCh37", message)
        self.assertIn("c.vcf.gz: from hg38/GRCh38", message)


if __name__ == "__main__":
    unittest.main()
