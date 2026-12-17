import unittest

import pandas as pd

from pathSTR.repeats import (
    STRCHIVE_VERSION,
    Repeats,
    load_motif_classes,
)


def texts(component):
    """All strings and title attributes in a tree of Dash components"""
    if isinstance(component, str):
        return [component]
    if component is None:
        return []
    found = [getattr(component, "title", None)] if getattr(component, "title", None) else []
    children = getattr(component, "children", None)
    for child in children if isinstance(children, list) else [children]:
        found += texts(child)
    return found


class MotifClassTests(unittest.TestCase):
    def setUp(self):
        rows = [
            ("chr4:39348424-39348483", "hg38", "RFC1", "ID=CANVAS_RFC1;MOTIFS=AAGGG,AAAAG"),
            ("chr1:57367043-57367121", "hg38", "DAB1", "ID=SCA37_DAB1;MOTIFS=GAAAT,TGAAA,AAAAT"),
            ("chr1:1-2", "hg38", "NEWGENE", "ID=NEW_NEWGENE;MOTIFS=CAG"),
        ]
        df = pd.DataFrame(rows, columns=["id", "build", "name", "info"]).set_index("id")
        self.repeats = Repeats(df=df)

    def test_shipped_classes_match_the_pinned_release(self):
        # regenerate with `python -m pathSTR.repeats` after bumping STRCHIVE_VERSION
        self.assertEqual(load_motif_classes()["version"], STRCHIVE_VERSION)

    def test_classes_of_a_locus(self):
        lists = self.repeats.motif_class_lists("RFC1", "STRdust_hg38")
        self.assertEqual(lists["strand"], "-")
        self.assertIn("AAGGG", lists["pathogenic"])
        self.assertIn("CCCTT", lists["pathogenic_gene"])
        classes = self.repeats.motif_classes("DAB1", "STRdust_hg38")
        # TGAAA in STRchive, GAAAT in the catalog: the same motif
        self.assertEqual(classes["AAATG"], ["pathogenic"])

    def test_unknown_locus_and_catalog_without_info(self):
        self.assertEqual(self.repeats.motif_class_lists("NEWGENE", "STRdust_hg38"), {})
        bare = Repeats(df=self.repeats.df.drop(columns=["info"]))
        self.assertEqual(bare.motif_classes("RFC1", "STRdust_hg38"), {})

    def test_text(self):
        import app

        lists = self.repeats.motif_class_lists("RFC1", "STRdust_hg38")
        found = " ".join(texts(app.motif_classes_text(lists, STRCHIVE_VERSION)))
        self.assertIn("pathogenic: ", found)
        self.assertIn("14 motifs", found)
        # minus strand: gene orientation on hover
        self.assertIn("Gene orientation: CCCTT", found)
        self.assertIn("not alleles", found)
        self.assertIsNone(app.motif_classes_text({}, STRCHIVE_VERSION))


if __name__ == "__main__":
    unittest.main()
