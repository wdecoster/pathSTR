import unittest

import pandas as pd

from pathSTR.parse_input import parse_vcf
from pathSTR.repeats import Repeats


class HaploidCallTests(unittest.TestCase):
    """STRdust >= 1.x writes haploid calls (--haploid chrX,chrY) with a single GT allele and
    one value per FORMAT field; older versions wrote a duplicated diploid call."""

    def setUp(self):
        repeats = pd.DataFrame(
            {"build": ["hg38", "hg38"], "name": ["DAB1", "BCLAF3"]},
            index=["chr1:57367043-57367121", "chrX:19990922-19990967"],
        )
        calls = parse_vcf(
            "test/HG00096_strdust_v1.7_haploid.vcf.gz", "hg38", "STRdust", Repeats(df=repeats)
        )
        self.calls = pd.DataFrame(
            calls,
            columns=["chrom", "gene", "sample", "allele", "length", "ref_diff", "sequence", "support", "dataset"],
        ).set_index(["gene", "allele"])

    def test_diploid_call_is_unchanged(self):
        self.assertEqual(self.calls.loc[("DAB1", "Allele1"), "length"], 73)
        self.assertEqual(self.calls.loc[("DAB1", "Allele2"), "length"], 83)

    def test_haploid_call_is_duplicated(self):
        for allele in ["Allele1", "Allele2"]:
            row = self.calls.loc[("BCLAF3", allele)]
            self.assertEqual(row["length"], 45)
            self.assertEqual(row["ref_diff"], -6)
            self.assertEqual(row["support"], 11)
            self.assertIsNotNone(row["sequence"])


if __name__ == "__main__":
    unittest.main()
