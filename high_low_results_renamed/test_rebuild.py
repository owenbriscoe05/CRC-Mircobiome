import collections
import unittest

from identifier_utils import SourceAnnotations, bh, mapped_items
from rebuild import annotations, preferred_symbols


class IdentifierTests(unittest.TestCase):
    def crosswalk(self):
        result = SourceAnnotations.__new__(SourceAnnotations)
        result.symbol_ids = collections.defaultdict(set)
        result.date_ids = collections.defaultdict(set)
        result.id_symbols = collections.defaultdict(set)
        result.evidence = set()
        return result

    def test_unrecoverable_date_collision_is_not_guessed(self):
        crosswalk = self.crosswalk()
        crosswalk.add("1-Mar", "55016", "GSE104836/source")
        crosswalk.add("1-Mar", "64757", "GSE104836/source")
        self.assertIsNone(crosswalk.resolve("1-Mar")[0])
        self.assertIsNone(crosswalk.resolve("01-Mar")[0])
        self.assertEqual(crosswalk.resolve("1-Mar", "55016")[0], "ENTREZ:55016")

    def test_readable_symbol_is_source_supported_and_id_stays_primary(self):
        crosswalk = self.crosswalk()
        crosswalk.add("OLD", "1", "high_low_data/GSE104836/file")
        crosswalk.add("NEW", "1", "high_low_data/GSE137327/file")
        result = annotations("GSE104836", {"ENTREZ:1": [1]}, {"ENTREZ:1": "OLD"}, crosswalk, preferred_symbols(crosswalk))
        self.assertEqual(result["ENTREZ:1"]["gene"], "ENTREZ:1")
        self.assertEqual(result["ENTREZ:1"]["gene_symbol"], "NEW")
        self.assertEqual(result["ENTREZ:1"]["source_symbols"], "NEW|OLD")

    def test_unknown_symbol_remains_explicit_name_fallback(self):
        crosswalk = self.crosswalk()
        gene, method, _ = crosswalk.resolve("UNANNOTATED")
        self.assertEqual(gene, "LITERAL:UNANNOTATED")
        result = annotations("GSE95132", {gene: [1]}, {gene: "UNANNOTATED"}, crosswalk, {})
        self.assertEqual(result[gene]["gene_symbol"], "UNANNOTATED")
        self.assertEqual(result[gene]["NCBI_gene_id"], "")

    def test_symbol_is_left_blank_if_no_valid_source_name_exists(self):
        crosswalk = self.crosswalk()
        crosswalk.add("1-Dec", "50514", "GSE104836/source")
        result = annotations("GSE95132", {"ENTREZ:50514": [1]}, {"ENTREZ:50514": "1-Dec"}, crosswalk, {})
        self.assertEqual(result["ENTREZ:50514"]["gene_symbol"], "")
        self.assertIn("experimental", result["ENTREZ:50514"]["identifier_basis"])

    def test_many_to_one_mapping_never_selects_by_statistical_significance(self):
        crosswalk = self.crosswalk()
        crosswalk.add("OLD", "1", "source")
        crosswalk.add("NEW", "1", "source")
        self.assertEqual(mapped_items({"OLD": 0.001, "NEW": 0.5}, "test", crosswalk, []), {})

    def test_fdr_changes_when_testing_family_changes(self):
        self.assertEqual(bh([0.01, 0.5]), [0.02, 0.5])
        self.assertEqual(bh([0.01]), [0.01])


if __name__ == "__main__":
    unittest.main()
