"""Build GEO-only high/low results with auditable source-ID repair.

From the project root: python3 -B high_low_results_renamed/rebuild.py
This writes only inside --outdir; inputs and the previous results are preserved.
"""

import argparse
import collections
import datetime
import hashlib
import json
from pathlib import Path
import platform
import shutil

from identifier_utils import (DATE, SourceAnnotations, bh, load_expression,
                              mapped_items, read_dicts, read_rows,
                              rebuild_expression, recompute_de, write_table)

HERE = Path(__file__).resolve().parent
STUDIES = ("GSE95132", "GSE104836", "GSE50760", "GSE137327")
MICROBES = ("Fusobacterium", "Bacteroides", "Faecalibacterium")
DE_HEADER = ["gene", "log2FC_high_minus_low", "mean_high", "mean_low", "p", "FDR"]
ANNOTATION_HEADER = ["gene", "gene_symbol", "NCBI_gene_id", "source_symbols", "original_gene_labels", "identifier_basis"]


def snapshot(root):
    paths = set()
    for study in STUDIES:
        paths.update((root / "high_low_data" / study).glob("*.gz"))
        paths.add(root / "high_low_data" / study / "samples.tsv")
        paths.update((root / "high_low_results" / study).glob("*.tsv"))
    return [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size,
             "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(paths)]


def preferred_symbols(crosswalk):
    preferred = collections.defaultdict(set)
    for source, symbol, gene_id in crosswalk.evidence:
        if "GSE137327/" in source and not DATE.fullmatch(symbol):
            preferred[gene_id].add(symbol)
    return preferred


def annotations(study, expression, original_labels, crosswalk, preferred):
    result = {}
    for gene in expression:
        gene_id = gene.removeprefix("ENTREZ:") if gene.startswith("ENTREZ:") else ""
        symbols = sorted(crosswalk.id_symbols.get(gene_id, set())) if gene_id else [gene.removeprefix("LITERAL:")]
        best = preferred.get(gene_id, set()) if gene_id else set()
        symbol = next(iter(best)) if len(best) == 1 else symbols[0] if len(symbols) == 1 else ""
        if not gene_id:
            basis = "exact_name_only"
        elif study in ("GSE104836", "GSE137327"):
            basis = "source_row_ID_or_local_symbol_crosswalk"
        elif any(DATE.fullmatch(label) for label in original_labels[gene].split("|")):
            basis = "experimental_unique_date_crosswalk_from_GSE104836"
        else:
            basis = "unique_local_source_symbol_or_numeric_ID"
        result[gene] = dict(zip(ANNOTATION_HEADER, [gene, symbol, gene_id, "|".join(symbols), original_labels[gene], basis]))
    return result


def annotation_values(annotation):
    return [annotation[field] for field in ANNOTATION_HEADER[1:]]


def rebuild(root, output):
    if root == output or output == root / "high_low_results":
        raise ValueError("Use a separate output folder to preserve original inputs")
    output.mkdir(parents=True, exist_ok=True)
    manifest = snapshot(root)
    write_table(output / "audit/input_manifest.tsv", ["path", "bytes", "sha256"],
                ([r["path"], r["bytes"], r["sha256"]] for r in manifest))
    crosswalk = SourceAnnotations(root)
    preferred = preferred_symbols(crosswalk)
    write_table(output / "audit/local_source_crosswalk.tsv", ["source_file", "source_label", "NCBI_gene_id"], sorted(crosswalk.evidence))
    write_table(output / "audit/date_label_crosswalk.tsv", ["date_label", "candidate_NCBI_gene_ids", "source_symbols", "unique_mapping"],
                ([label, "|".join(sorted(ids)), "|".join(sorted(set().union(*(crosswalk.id_symbols[i] for i in ids)))), len(ids) == 1]
                 for label, ids in sorted(crosswalk.date_ids.items())))
    all_summaries, audit_summaries, audit_records, effect_changes = [], [], [], []
    for study in STUDIES:
        original = root / "high_low_results" / study
        folder = output / study
        folder.mkdir(parents=True, exist_ok=True)
        statuses = {r["microbe"]: r for r in read_dicts(original / "summary.tsv")}
        samples, old_expression = load_expression(original / "expression_log2_per_million.tsv")
        local_audit = []
        if study in ("GSE104836", "GSE137327"):
            expression, labels = rebuild_expression(root, study, samples, crosswalk, local_audit)
        else:
            expression = mapped_items(old_expression, study + "/expression", crosswalk, local_audit)
            labels = {record["comparison_id"]: record["source_gene"] for record in local_audit if record["included"]}
        for record in local_audit:
            if record["included"] and record["comparison_id"] not in expression:
                record.update(included=False, method="not_measured_in_all_matched_samples")
        # Compact repeated per-specimen annotations while preserving evidence.
        compact = {}
        for record in local_audit:
            key = (record["source_gene"], record["comparison_id"], record["method"], record["candidate_ids"], record["included"])
            entry = compact.setdefault(key, {"study": study, **record, "evidence_sources": set()})
            entry["evidence_sources"].add(record["source"])
        for entry in compact.values():
            entry["evidence_sources"] = "|".join(sorted(entry["evidence_sources"]))
            entry.pop("source")
            audit_records.append(entry)
        gene_annotations = annotations(study, expression, labels, crosswalk, preferred)
        genes = sorted(expression)
        write_table(folder / "gene_annotations.tsv", ANNOTATION_HEADER,
                    ([gene_annotations[g][field] for field in ANNOTATION_HEADER] for g in genes))
        write_table(folder / "expression_log2_per_million.tsv", ["gene"] + samples,
                    ([g] + expression[g] for g in genes))
        shutil.copyfile(original / "matched_samples.tsv", folder / "matched_samples.tsv")
        results, summaries = {}, []
        for microbe in MICROBES:
            name = f"{microbe}_groups.tsv"
            shutil.copyfile(original / name, folder / name)
            group_rows = read_dicts(folder / name)
            groups = {r["sample"]: r["group"] for r in group_rows}
            if set(groups) != set(samples):
                raise ValueError(f"Group/expression sample mismatch: {study}/{microbe}")
            status = statuses[microbe]
            result = {}
            if status["status"] == "ok":
                result = recompute_de(expression, samples, groups, labels)
                results[microbe] = result
                ordered = sorted(result, key=lambda g: (result[g]["p"], g))
                write_table(folder / f"DE_{microbe}_high_vs_low.tsv", DE_HEADER + ANNOTATION_HEADER[1:],
                            ([g] + [result[g][k] for k in ("effect", "mean_high", "mean_low", "p", "FDR")]
                             + annotation_values(gene_annotations[g]) for g in ordered))
                write_table(folder / f"DE_{microbe}_ranked.tsv", ["rank", "gene", "log2FC_high_minus_low", "p", "FDR"] + ANNOTATION_HEADER[1:],
                            ([i, g, result[g]["effect"], result[g]["p"], result[g]["FDR"]]
                             + annotation_values(gene_annotations[g]) for i, g in enumerate(ordered, 1)))
                previous = {r["gene"]: r for r in read_dicts(original / f"DE_{microbe}_high_vs_low.tsv")}
                for gene in ordered:
                    row = result[gene]
                    old_label = labels[gene]
                    if old_label in previous:
                        before = previous[old_label]
                        effect_changes.append([study, microbe, gene, old_label, float(before["log2FC_high_minus_low"]),
                                               row["effect"], row["effect"] - float(before["log2FC_high_minus_low"]),
                                               float(before["p"]), row["p"], float(before["FDR"]), row["FDR"]])
            else:
                for suffix in ("high_vs_low", "ranked"):
                    (folder / f"DE_{microbe}_{suffix}.tsv").unlink(missing_ok=True)
            summaries.append([study, microbe, len(samples), int(status["n_per_group"]), len(result),
                              sum(r["FDR"] < 0.05 for r in result.values()), status["status"]])
            print(study, microbe, status["status"], "genes", len(result), flush=True)
        header = ["study", "microbe", "matched_tumors", "n_per_group", "genes", "FDR_lt_0.05", "status"]
        write_table(folder / "summary.tsv", header, summaries)
        all_summaries.extend(summaries)
        combined = []
        for gene in genes:
            count = sum(m in results and results[m][gene]["p"] < 0.01 for m in MICROBES)
            if count:
                combined.append([gene, count] + [value for m in MICROBES for value in
                                ([results[m][gene][k] for k in ("effect", "p", "FDR")] if m in results else ["", "", ""])]
                                + annotation_values(gene_annotations[gene]))
        combined.sort(key=lambda r: (-r[1], r[0]))
        write_table(folder / "DE_3microbes_combined.tsv", ["gene", "number_of_microbes_p_lt_0.01"] +
                    [f"{m}_{field}" for m in MICROBES for field in ("log2FC", "p", "FDR")] + ANNOTATION_HEADER[1:], combined)
        retained_labels = {label for gene in expression for label in labels[gene].split("|")}
        removed_original_labels = set(old_expression) - retained_labels
        unshared_raw_labels = {r["source_gene"] for r in local_audit if r["method"] == "not_measured_in_all_matched_samples"}
        audit_summaries.append([study, len(old_expression), len(expression),
                                sum(g.startswith("ENTREZ:") for g in expression),
                                sum(g.startswith("LITERAL:") for g in expression),
                                len(removed_original_labels), len(unshared_raw_labels),
                                sum(DATE.fullmatch(g) is not None for g in old_expression),
                                sum(any(DATE.fullmatch(label) for label in labels[g].split("|")) for g in expression)])
    write_table(output / "summary_all_studies.tsv", header, all_summaries)
    write_table(output / "audit/identifier_summary.tsv", ["study", "original_expression_rows", "cleaned_expression_rows", "NCBI_ID_rows",
                "exact_name_only_rows", "original_labels_removed_from_results", "raw_labels_not_shared_across_specimens",
                "original_distinct_date_labels", "retained_rows_from_date_labels"], audit_summaries)
    write_table(output / "audit/mapping_audit.tsv", ["study", "source_gene", "comparison_id", "method", "candidate_ids", "included", "evidence_sources"],
                ([r[k] for k in ("study", "source_gene", "comparison_id", "method", "candidate_ids", "included", "evidence_sources")] for r in audit_records))
    write_table(output / "audit/effect_and_FDR_changes.tsv", ["study", "microbe", "gene", "original_gene", "old_log2FC", "new_log2FC", "log2FC_change",
                "old_p", "new_p", "old_FDR", "new_FDR"], effect_changes)
    for record in manifest:
        if hashlib.sha256((root / record["path"]).read_bytes()).hexdigest() != record["sha256"]:
            raise RuntimeError("Input changed: " + record["path"])
    metadata = {"generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "python": platform.python_version(),
                "gene_identifier": "NCBI Gene ID when supported; explicit exact-name fallback otherwise",
                "symbol_reference": "cached GEO annotations; historical names, not current HGNC",
                "selection_criterion": "identifier evidence and uniqueness, never agreement with TCGA",
                "normalization": "original log2(1 + per-million expression); all original rows remain in denominator",
                "inference": "Mann-Whitney normal approximation with ties/continuity; BH across all retained genes per comparison",
                "GSE95132_difference_from_comparison_experiment": "BH recomputed over the retained cleaned gene set",
                "original_groups_preserved": True, "TCGA_inputs_required": False, "source_inputs_checked_unchanged": len(manifest),
                "code_sha256": {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                                for name in ("rebuild.py", "identifier_utils.py", "validate.py", "test_rebuild.py")}}
    (output / "audit/run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return audit_summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--outdir", type=Path, default=HERE)
    args = parser.parse_args()
    rebuild(args.root.resolve(), args.outdir.resolve())
    print("Saved GEO-only results to", args.outdir.resolve())


if __name__ == "__main__":
    main()
