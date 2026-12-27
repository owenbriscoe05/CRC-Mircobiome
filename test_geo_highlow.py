import csv
import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from GEO_highlow_download_5 import condition, download, prepare, write_tsv
from GEO_highlow_expression_6 import analyze, bh, expression_table, mw_p


class HighLowTests(unittest.TestCase):
    def test_signature_exact_permutations(self):
        from GEO_highlow_compare_7 import signature_test
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            samples = [f"S{i}" for i in range(9)]
            write_tsv(folder / "expression_log2_per_million.tsv", ["gene"] + samples,
                      [["UP"] + list(range(9)), ["DOWN"] + list(range(8, -1, -1)), ["FLAT"] + [1] * 9])
            write_tsv(folder / "Faecalibacterium_groups.tsv", ["sample", "relative_abundance", "group"],
                      [[s, i, "low" if i < 3 else "middle" if i < 6 else "high"] for i, s in enumerate(samples)])
            reference = {g: {"FDR": "0.01", "log2FC_high_minus_low": str(v)} for g, v in [("UP", 1), ("DOWN", -1), ("FLAT", 1)]}
            result = signature_test(folder, reference)
            self.assertEqual(result[0], 2)
            self.assertEqual(result[3], 1680)
            self.assertAlmostEqual(result[2], 2 / 1680)

    def test_tissue_labels(self):
        for title, expected in [("29C", "tumor"), ("29N", "normal"),
                                ("T1: Colon cancer No.1", "tumor"),
                                ("C1: Control No.1", "normal"),
                                ("metastasized cancer AMC_2-3", "metastasis"),
                                ("RNA-seq on ACF, patient #165_S1", "precursor")]:
            self.assertEqual(condition(title), expected)

    def test_statistics(self):
        self.assertAlmostEqual(mw_p([4, 5, 6], [1, 2, 3]), 0.0808555983700523)
        self.assertEqual(mw_p([0, 0, 0], [0, 0, 0]), 1)
        self.assertAlmostEqual(mw_p([1, 1, 2], [0, 0, 0]), 0.05934643879191985)
        self.assertEqual(bh([0.04, 0.001, 0.03]), [0.04, 0.003, 0.04])

    def test_download_types(self):
        with self.assertRaises(ValueError):
            download("https://example.org/file.tar", Path("file.tar"))

    def test_prepare_maps_experiments_and_downloads_only_tumor_expression(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance = root / "abundance"
            abundance.mkdir()
            write_tsv(abundance / "GSE137327_abundance.tsv", ["species", "SRR1", "SRR2"], [["Bacteroides", 10, 20]])
            def fake_download(url, path):
                path.parent.mkdir(parents=True, exist_ok=True)
                if path.name == "metadata.txt":
                    path.write_text("^SAMPLE = GSM1\n!Sample_title = T1: Colon cancer No.1\n"
                                    "!Sample_relation = SRA: https://example.org/SRX1\n"
                                    "!Sample_supplementary_file_1 = ftp://example.org/GSM1.txt.gz\n"
                                    "^SAMPLE = GSM2\n!Sample_title = C1: Control No.1\n"
                                    "!Sample_relation = SRA: https://example.org/SRX2\n")
                elif path.name == "runs.tsv":
                    write_tsv(path, ["run_accession", "experiment_accession", "sample_alias"],
                              [["SRR1", "SRX1", ""], ["SRR2", "SRX2", ""]])
                else:
                    self.assertEqual(path.name, "GSM1.txt.gz")
                    with gzip.open(path, "wt") as f:
                        f.write("gene\tFPKM\nA\t1\n")
            with patch("GEO_highlow_download_5.download", side_effect=fake_download):
                prepare("GSE137327", root / "data", abundance)
            with (root / "data/GSE137327/samples.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([r["sample"] for r in rows], ["GSM1", "GSM2"])
            self.assertTrue(rows[0]["expression_file"].endswith("GSM1.txt.gz"))
            self.assertEqual(rows[1]["expression_file"], "")

    def test_expression_formats(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "expression.txt"
            record = dict(study="GSE50760", patient="GSE50760_2", sample="GSM1", title="primary colorectal cancer AMC_2-1", description="")
            path.write_text("A\t7\nB\t3\n")
            self.assertEqual(dict(expression_table(path, [record])["GSM1"]), {"A": 7, "B": 3})
            record["study"] = "GSE137327"
            path.write_text("gene_id\tlength\tFPKM\nA\t100\t2.5\n")
            self.assertEqual(expression_table(path, [record])["GSM1"]["A"], 2.5)
            record.update(study="GSE95132", patient="GSE95132_32")
            path.write_text("gene_id\tX32T\nA\t7\n")
            self.assertEqual(expression_table(path, [record])["GSM1"]["A"], 7)
            path.write_text("gene_id\tX132T\nA\t7\n")
            with self.assertRaisesRegex(ValueError, "Cannot uniquely match"):
                expression_table(path, [record])
            record["description"] = "5672_32T_TAGCTT_L002_R1_001.fastq | Barcode: TAGCTT"
            path.write_text("Gene_symbol\t5672_32T_TAGCTT_L002_R1_001.fastq\nA\t7\n")
            self.assertEqual(expression_table(path, [record])["GSM1"]["A"], 7)

    def test_end_to_end_replicates_qc_and_zero_contrast(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            data, abundance, output = root / "data", root / "abundance", root / "out"
            folder = data / "GSE104836"
            folder.mkdir(parents=True)
            abundance.mkdir()
            records = [["GSE104836", f"SRR{i}", f"GSM{i}", f"GSE104836_{i}", "tumor", f"{i}C", "", "GSE104836/expression.txt"] for i in range(10)]
            records.append(["GSE104836", "SRR10", "GSM0", "GSE104836_0", "tumor", "0C", "", "GSE104836/expression.txt"])
            write_tsv(folder / "samples.tsv", ["study", "run", "sample", "patient", "condition", "title", "description", "expression_file"], records)
            write_tsv(folder / "expression.txt", ["gene"] + [f"{i}C" for i in range(10)],
                      [["UP"] + [i + 1 for i in range(10)], ["DOWN"] + [20 - i for i in range(10)]])
            write_tsv(abundance / "GSE104836_abundance.tsv", ["species"] + [f"SRR{i}" for i in range(11)],
                      [["Bacteroides fragilis"] + list(range(1, 10)) + [0, 1],
                       ["Other species"] + list(range(19, 10, -1)) + [0, 19],
                       ["Homo sapiens"] + [1000] * 11])
            analyze("GSE104836", data, abundance, output, 3)
            folder = output / "GSE104836"
            with (folder / "DE_Bacteroides_high_vs_low.tsv").open() as f:
                rows = {r["gene"]: r for r in csv.DictReader(f, delimiter="\t")}
            self.assertGreater(float(rows["UP"]["log2FC_high_minus_low"]), 0)
            self.assertLess(float(rows["DOWN"]["log2FC_high_minus_low"]), 0)
            with (folder / "matched_samples.tsv").open() as f:
                samples = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(samples), 9)
            self.assertEqual(samples[0]["retained_counts"], "40.0")
            with (folder / "summary.tsv").open() as f:
                summary = {r["microbe"]: r for r in csv.DictReader(f, delimiter="\t")}
            self.assertEqual(summary["Bacteroides"]["n_per_group"], "3")
            self.assertEqual(summary["Fusobacterium"]["status"], "no_abundance_contrast")
            self.assertFalse((folder / "DE_Fusobacterium_high_vs_low.tsv").exists())


if __name__ == "__main__":
    unittest.main()
