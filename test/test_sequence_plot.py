import unittest
from types import SimpleNamespace

import pandas as pd

from pathSTR.plot import kmer_plot_sequence
from pathSTR.repeats import classify_motifs
from scripts.aSTRonaut import plot_sequence


class SequencePlotTests(unittest.TestCase):
    def setUp(self):
        self.repeats = pd.DataFrame(
            {
                "sample": ["short", "long", "medium"],
                "allele": ["1", "2", "1"],
                "sequence": ["AT", "ATATAT", "ATAT"],
                "length": [2, 6, 4],
                "case": [0, 0, 0],
            },
            index=[10, 20, 30],
        )
        self.kmers = pd.DataFrame({"AT": [1, 3, 2], "length": [2, 6, 4]})

    def test_app_order_with_filtered_indices_and_direction(self):
        for direction in ("left-to-right", "right-to-left"):
            with self.subTest(direction=direction):
                fig = kmer_plot_sequence(
                    self.kmers,
                    self.repeats,
                    "test",
                    length_range=[3, 6],
                    direction=direction,
                )
                self.assertEqual(
                    tuple(fig.layout.yaxis.categoryarray), ("long_2", "medium_1")
                )
                self.assertEqual(
                    sum(len(trace.x) for trace in fig.data), 10
                )
                if direction == "right-to-left":
                    self.assertEqual(fig.layout.xaxis.autorange, "reversed")

    def test_non_acgt_bases_and_hex_colormap(self):
        repeats = self.repeats.assign(sequence=["AN", "ATATnT", "AT-T"])
        fig = kmer_plot_sequence(
            self.kmers, repeats, "test", colormap="Plotly", direction="left-to-right"
        )
        self.assertEqual(sum(len(trace.x) for trace in fig.data), 12)
        self.assertIn("rgb(99, 110, 250)", [t.marker.color for t in fig.data])

    def test_mixed_periods_get_their_own_unit(self):
        # GOLGA8A-like: a tetramer run, then a dimer run, then a hexamer run
        seq = "CCTT" * 5 + "CT" * 10 + "CCCTCT" * 4
        repeats = pd.DataFrame(
            {"sample": ["s"], "allele": ["1"], "sequence": [seq], "length": [len(seq)]}
        )
        fig = kmer_plot_sequence(
            None,
            repeats,
            "test",
            motifs=["CT", "CCTT", "CCCTCT"],
            direction="left-to-right",
        )
        counts = {t.name: len(t.x) for t in fig.data}
        self.assertEqual(counts, {"CCCTCT": 24, "CT": 20, "CCTT": 20})

    def test_other_loci_keep_kmers(self):
        # motifs of 5 and 6 bp (like RFC1) do not divide each other: k-mer plot
        fig = kmer_plot_sequence(
            self.kmers, self.repeats, "test", motifs=["AAGGG", "AAAGGG"]
        )
        self.assertEqual(fig.layout.legend.title.text, "<i>k</i>-mer")

    def test_motif_classes_in_legend(self):
        classes = classify_motifs({"pathogenic": ["CT"], "benign": ["CCTT"], "reference": ["TTTC"]})
        seq = "CCTT" * 5 + "CT" * 10 + "CCCTCT" * 4
        repeats = pd.DataFrame(
            {"sample": ["s"], "allele": ["1"], "sequence": [seq], "length": [len(seq)]}
        )
        # runs path: units are labelled whatever their phase, unclassified ones unchanged
        fig = kmer_plot_sequence(
            None, repeats, "test", motifs=["CT", "CCTT", "CCCTCT"], motif_classes=classes
        )
        self.assertEqual(
            {t.name for t in fig.data}, {"CT (pathogenic)", "CCTT (benign)", "CCCTCT"}
        )
        # k-mer path: TA is a phase of the pathogenic AT motif
        fig = kmer_plot_sequence(
            self.kmers, self.repeats, "test",
            motif_classes=classify_motifs({"pathogenic": ["TA"], "unknown": ["AAAAA"]}),
        )
        self.assertEqual([t.name for t in fig.data], ["AT (pathogenic)"])
        # a single classified motif (like HTT's CAG) is not labelled
        fig = kmer_plot_sequence(
            self.kmers, self.repeats, "test",
            motif_classes=classify_motifs({"pathogenic": ["AT"], "reference": ["AT"]}),
        )
        self.assertEqual([t.name for t in fig.data], ["AT"])
        # without classes, the labels are as before
        fig = kmer_plot_sequence(self.kmers, self.repeats, "test", motif_classes={})
        self.assertEqual([t.name for t in fig.data], ["AT"])

    def test_grey_bases_show_their_sequence_on_hover(self):
        repeats = self.repeats.assign(sequence=["AT", "ATATGGAT", "ATAT"])
        fig = kmer_plot_sequence(self.kmers, repeats, "test")
        hover = {h for t in fig.data for h in t.customdata[:, -1]}
        self.assertTrue({"AT", "gg"} <= hover)

    def test_astronaut_order_with_non_default_indices(self):
        args = SimpleNamespace(
            alphabetic=False,
            hide_allele_label=False,
            somatic=False,
            size=3,
            hide_labels=False,
            label_size=10,
            publication=False,
            minimal=False,
            height=800,
            width=None,
            legend_corner="outside",
        )
        fig = plot_sequence(self.repeats.copy(), ["AT"], "chr1:1", args)
        self.assertEqual(
            tuple(fig.layout.yaxis.categoryarray), ("short_1", "medium_1", "long_2")
        )
        self.assertEqual(sum(len(trace.x) for trace in fig.data), 12)


if __name__ == "__main__":
    unittest.main()
