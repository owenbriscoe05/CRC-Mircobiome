"""Validate the GEO-only delivery without needing TCGA inputs."""

import argparse
import collections
import hashlib
import json
import math
from pathlib import Path

from identifier_utils import DATE, bh, load_expression, read_dicts
from rebuild import HERE, STUDIES, MICROBES


def close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12)


def validate(root, output):
    counts = collections.Counter()
    for study in STUDIES:
        original = root / "high_low_results" / study
        folder = output / study
        samples, expression = load_expression(folder / "expression_log2_per_million.tsv")
        annotations = read_dicts(folder / "gene_annotations.tsv")
        assert len({r["gene"] for r in annotations}) == len(annotations) == len(expression)
        assert {r["gene"] for r in annotations} == set(expression)
        for row in annotations:
            assert not DATE.fullmatch(row["gene"])
            assert not DATE.fullmatch(row["gene_symbol"])
            assert row["gene"].startswith(("ENTREZ:", "LITERAL:"))
            if row["NCBI_gene_id"]:
                assert row["gene"] == "ENTREZ:" + row["NCBI_gene_id"]
            counts["unique_annotated_gene_rows_checked"] += 1
        for values in expression.values():
            assert len(values) == len(samples)
            assert all(math.isfinite(v) and v >= 0 for v in values)
        original_status = {r["microbe"]: r for r in read_dicts(original / "summary.tsv")}
        for row in read_dicts(folder / "summary.tsv"):
            before = original_status[row["microbe"]]
            for field in ("study", "microbe", "matched_tumors", "n_per_group", "status"):
                assert row[field] == before[field]
            microbe = row["microbe"]
            group_file = f"{microbe}_groups.tsv"
            assert (folder / group_file).read_bytes() == (original / group_file).read_bytes()
            counts["unchanged_group_files"] += 1
            path = folder / f"DE_{microbe}_high_vs_low.tsv"
            if row["status"] != "ok":
                assert not path.exists()
                assert row["genes"] == "0"
                continue
            result = read_dicts(path)
            assert len(result) == int(row["genes"]) == len(expression)
            assert {r["gene"] for r in result} == set(expression)
            adjusted = bh([float(r["p"]) for r in result])
            for gene, expected_q in zip(result, adjusted):
                assert close(gene["FDR"], expected_q)
                assert 0 <= float(gene["p"]) <= float(gene["FDR"]) <= 1
                counts["gene_FDR_values_checked"] += 1
            ranked = read_dicts(folder / f"DE_{microbe}_ranked.tsv")
            assert [r["gene"] for r in ranked] == [r["gene"] for r in result]
            assert [int(r["rank"]) for r in ranked] == list(range(1, len(result) + 1))
        assert (folder / "matched_samples.tsv").read_bytes() == (original / "matched_samples.tsv").read_bytes()
        counts["unchanged_matched_sample_files"] += 1
    repaired = read_dicts(output / "GSE104836/gene_annotations.tsv")
    for gene_id, symbol in (("55016", "MARCH1"), ("64757", "MARC1"), ("51257", "MARCH2"), ("54996", "MARC2")):
        row = next(r for r in repaired if r["NCBI_gene_id"] == gene_id)
        assert row["gene_symbol"] == symbol
        counts["separately_recovered_March_genes"] += 1
    for row in read_dicts(output / "audit/effect_and_FDR_changes.tsv"):
        if row["original_gene"] not in ("1-Mar", "2-Mar"):
            assert close(row["old_log2FC"], row["new_log2FC"])
            assert close(row["old_p"], row["new_p"])
            counts["unaffected_gene_effects_and_p_checked"] += 1
    audit = read_dicts(output / "audit/mapping_audit.tsv")
    for study in ("GSE95132", "GSE50760"):
        for label in ("1-Mar", "2-Mar") if study == "GSE95132" else ("01-Mar", "02-Mar"):
            rows = [r for r in audit if r["study"] == study and r["source_gene"] == label]
            assert rows and all(r["included"] == "False" for r in rows)
            counts["unresolvable_date_labels_excluded"] += 1
    for row in read_dicts(output / "audit/input_manifest.tsv"):
        assert hashlib.sha256((root / row["path"]).read_bytes()).hexdigest() == row["sha256"]
        counts["unchanged_source_input_hashes"] += 1
    result = {"status": "passed", "checks": dict(counts)}
    (output / "audit/validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--outdir", type=Path, default=HERE)
    args = parser.parse_args()
    validate(args.root.resolve(), args.outdir.resolve())
