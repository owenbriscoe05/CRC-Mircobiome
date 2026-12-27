"""Check the generated results independently against the saved source outputs."""

import argparse
import collections
import hashlib
import json
import math
from pathlib import Path

from compare import HERE, STUDIES, MICROBES, read_dicts


def close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12)


def validate(root, output):
    checks = collections.Counter()
    baseline = {(r["study"], r["microbe"]): r for r in read_dicts(output / "exact_names/comparison_summary.tsv")}
    for original in read_dicts(root / "high_low_results/TCGA_comparison_summary.tsv"):
        new = baseline[original["study"], original["microbe"]]
        assert new["status"] == original["status"]
        checks["baseline_statuses"] += 1
        if original["status"] != "ok":
            assert new["shared_genes"] == "NA"
            continue
        for field in ("shared_genes", "effect_Pearson_r", "nonzero_effect_genes", "same_direction_fraction",
                      "TCGA_FDR_genes_covered", "TCGA_FDR_genes_same_direction"):
            assert close(new[field], original[field]), (original["study"], original["microbe"], field)
            checks["baseline_metrics_reproduced"] += 1
    signatures = read_dicts(output / "signature_tests.tsv")
    for original in read_dicts(root / "high_low_results/Faecalibacterium_signature_comparison.tsv"):
        new = next(r for r in signatures if r["experiment"] == "exact_names" and r["study"] == original["study"]
                   and r["microbe"] == "Faecalibacterium")
        for field in ("TCGA_FDR_genes_scored", "high_minus_low_score", "two_sided_exact_permutation_p", "partitions"):
            assert close(new[field], original[field]), (original["study"], field)
            checks["baseline_signature_metrics_reproduced"] += 1
    for experiment in ("exact_names", "source_ids"):
        pairs = read_dicts(output / experiment / "all_shared_gene_effects.tsv")
        pair_groups = collections.defaultdict(list)
        seen = set()
        for pair in pairs:
            identity = (pair["study"], pair["microbe"], pair["comparison_id"])
            assert identity not in seen, identity
            seen.add(identity)
            pair_groups[identity[:2]].append(pair)
            product = float(pair["TCGA_log2FC"]) * float(pair["GEO_log2FC"])
            assert (pair["same_direction"] == "True") == (product > 0)
            assert (pair["either_effect_zero"] == "True") == (product == 0)
            for field in ("TCGA_p", "GEO_p", "TCGA_FDR", "GEO_FDR"):
                assert 0 <= float(pair[field]) <= 1
            checks["gene_pairs_checked"] += 1
        for row in read_dicts(output / experiment / "comparison_summary.tsv"):
            group = pair_groups[row["study"], row["microbe"]]
            if row["status"] != "ok":
                assert not group
                continue
            assert len(group) == int(row["shared_genes"])
            nonzero = [r for r in group if r["either_effect_zero"] == "False"]
            assert close(row["same_direction_fraction"], sum(r["same_direction"] == "True" for r in nonzero) / len(nonzero))
            checks["summary_join_and_direction_checks"] += 1
    # Reconstructing identities must preserve noncolliding source effects and
    # p-values; the genome-wide BH family can change when source rows split.
    for study in ("GSE104836", "GSE137327"):
        for microbe in MICROBES:
            path = output / "source_ids/GEO_DE" / study / f"DE_{microbe}_high_vs_low.tsv"
            if not path.exists():
                continue
            original = {r["gene"]: r for r in read_dicts(root / "high_low_results" / study / path.name)}
            for row in read_dicts(path):
                source = row["source_gene"]
                if source in original and source not in ("1-Mar", "2-Mar"):
                    assert close(row["log2FC_high_minus_low"], original[source]["log2FC_high_minus_low"]), (study, source)
                    assert close(row["p"], original[source]["p"]), (study, source)
                    checks["unaffected_gene_effects_and_p_preserved"] += 1
    date_rows = {r["date_label"]: r for r in read_dicts(output / "identifiers/date_label_audit.tsv")}
    assert date_rows["1-Mar"]["unique_mapping"] == "False"
    assert date_rows["2-Mar"]["unique_mapping"] == "False"
    checks["ambiguous_date_labels_flagged"] = 2
    for record in read_dicts(output / "input_manifest.tsv"):
        assert hashlib.sha256((root / record["path"]).read_bytes()).hexdigest() == record["sha256"]
        checks["unchanged_input_hashes"] += 1
    result = {"status": "passed", "checks": dict(checks)}
    (output / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--outdir", type=Path, default=HERE / "results")
    args = parser.parse_args()
    validate(args.root.resolve(), args.outdir.resolve())
