import math
from pathlib import Path
import tempfile
import unittest

from compare import (SourceAnnotations, bh, exact_signature_test, mapped_items,
                     mw_p, pearson, ranks, rebuild_expression, signature_scores,
                     spearman, write_table)


class ComparisonTests(unittest.TestCase):
    def empty_crosswalk(self):
        from collections import defaultdict
        mapping = SourceAnnotations.__new__(SourceAnnotations)
        mapping.symbol_ids = defaultdict(set)
        mapping.date_ids = defaultdict(set)
        mapping.id_symbols = defaultdict(set)
        mapping.evidence = set()
        return mapping

    def test_no_guess_for_ambiguous_dates_or_aliases(self):
        mapping = self.empty_crosswalk()
        mapping.add("1-Mar", "55016", "source")
        mapping.add("1-Mar", "64757", "source")
        mapping.add("MARCH1", "55016", "source")
        self.assertIsNone(mapping.resolve("1-Mar")[0])
        self.assertIsNone(mapping.resolve("01-Mar")[0])
        self.assertEqual(mapping.resolve("MARCH1")[0], "ENTREZ:55016")
        self.assertEqual(mapping.resolve("1-Mar", "55016")[0], "ENTREZ:55016")
        mapping.add("OLD", "1", "source")
        mapping.add("OLD", "2", "source")
        self.assertIsNone(mapping.resolve("OLD")[0])
        self.assertEqual(mapping.resolve("UNANNOTATED")[0], "LITERAL:UNANNOTATED")

    def test_many_to_one_drops_all_members_without_p_selection(self):
        mapping = self.empty_crosswalk()
        mapping.add("OLD", "1", "source")
        mapping.add("NEW", "1", "source")
        audit = []
        result = mapped_items({"OLD": {"p": 1e-9}, "NEW": {"p": 0.5}}, "TCGA", mapping, audit)
        self.assertEqual(result, {})
        self.assertTrue(all(r["method"] == "many_to_one_excluded" for r in audit))

    def test_correlations_handle_ties_and_constant_vectors(self):
        self.assertEqual(ranks([3, 1, 1, 2]), [4, 1.5, 1.5, 3])
        self.assertAlmostEqual(spearman([1, 1, 2, 3], [3, 3, 2, 1]), -1)
        self.assertIsNone(pearson([1, 1], [1, 2]))
        self.assertIsNone(pearson([], []))

    def test_statistics_match_existing_analysis(self):
        self.assertAlmostEqual(mw_p([4, 5, 6], [1, 2, 3]), 0.0808555983700523)
        self.assertEqual(mw_p([0, 0, 0], [0, 0, 0]), 1)
        self.assertEqual(bh([0.04, 0.001, 0.03]), [0.04, 0.003, 0.04])

    def test_signature_selects_using_only_tcga_and_accounts_for_gene_direction(self):
        reference = {"UP": {"FDR": 0.01, "effect": 1}, "DOWN": {"FDR": 0.01, "effect": -1},
                     "UNSELECTED": {"FDR": 0.2, "effect": 1}, "FLAT": {"FDR": 0.01, "effect": 1}}
        expression = {"UP": list(range(9)), "DOWN": list(range(8, -1, -1)),
                      "UNSELECTED": [100] * 9, "FLAT": [1] * 9}
        genes, scores = signature_scores(reference, expression, 9)
        self.assertEqual(genes, ["UP", "DOWN"])
        self.assertLess(scores[0], scores[-1])
        groups = ["low"] * 3 + ["middle"] * 3 + ["high"] * 3
        effect, p, partitions = exact_signature_test(scores, groups)
        self.assertGreater(effect, 0)
        self.assertEqual(partitions, 1680)
        self.assertAlmostEqual(p, 2 / 1680)
        reversed_effect, reversed_p, _ = exact_signature_test([-v for v in scores], groups)
        self.assertEqual(effect, -reversed_effect)
        self.assertEqual(p, reversed_p)
        self.assertEqual(exact_signature_test([1] * 9, groups)[1], 1)

    def test_raw_reconstruction_splits_collapsed_names_and_preserves_library_total(self):
        import gzip
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            raw = root / "high_low_data/GSE104836"
            old = root / "high_low_results/GSE104836"
            raw.mkdir(parents=True)
            old.mkdir(parents=True)
            write_table(raw / "samples.tsv", ["sample", "condition", "title"], [["S1", "tumor", "1C"]])
            with gzip.open(raw / "GSE104836_gene_exp.txt.gz", "wt") as stream:
                stream.write("gene\tX1C_TPM\tWeb\n1-Mar\t2\thttps://x/?term=55016\n"
                             "1-Mar\t3\thttps://x/?term=64757\nA1BG\t5\thttps://x/?term=1\n")
            write_table(old / "expression_log2_per_million.tsv", ["gene", "S1"],
                        [["1-Mar", math.log2(1 + 5e5)], ["A1BG", math.log2(1 + 5e5)]])
            mapping = self.empty_crosswalk()
            mapping.add("A1BG", "1", "source")
            expression, labels = rebuild_expression(root, "GSE104836", ["S1"], mapping, [])
            self.assertEqual(set(expression), {"ENTREZ:55016", "ENTREZ:64757", "ENTREZ:1"})
            self.assertAlmostEqual(expression["ENTREZ:55016"][0], math.log2(1 + 2e5))
            self.assertAlmostEqual(expression["ENTREZ:64757"][0], math.log2(1 + 3e5))
            self.assertEqual(labels["ENTREZ:55016"], "1-Mar")


if __name__ == "__main__":
    unittest.main()
