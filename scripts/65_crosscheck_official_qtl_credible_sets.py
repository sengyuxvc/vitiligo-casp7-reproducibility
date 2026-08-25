#!/usr/bin/env python3
import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path


def parse_args():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=project)
    return parser.parse_args()


def read_tsv(path, opener=open):
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def numeric(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def load_official_gene_rows(path, wanted_genes):
    found = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["gene_id"] in wanted_genes:
                found[row["gene_id"]].append(row)
    return found


def main():
    args = parse_args()
    root = args.project_root.resolve()
    summary_path = root / "results/genetic_anchor/susie_qtl_sensitivity/susie_analysis_summary.tsv"
    analyses = read_tsv(summary_path)
    plan = read_tsv(root / "config/vitiligo_replicated_gene_susie_plan.tsv")
    plan_by_id = {row["analysis_id"]: row for row in plan}
    panel = read_tsv(root / "config/vitiligo_qtl_coloc_panel.tsv")
    panel_by_dataset = {row["dataset_id"]: row for row in panel}
    requests = read_tsv(root / "config/vitiligo_primary_qtl_region_requests.tsv")
    requests += read_tsv(root / "config/vitiligo_triggered_replication_qtl_requests.tsv")
    request_by_id = {row["request_id"]: row for row in requests}
    annotations = read_tsv(root / "config/vitiligo_primary_coloc_candidate_gene_annotation.tsv")
    annotation_by_gene = {row["gene_id"]: row for row in annotations}

    wanted_by_dataset = defaultdict(set)
    for row in analyses:
        dataset_id = request_by_id[row["request_id"]]["dataset_id"]
        wanted_by_dataset[dataset_id].add(row["gene_id"])
    official = {}
    for dataset_id, genes in wanted_by_dataset.items():
        path = root / f"results/genetic_anchor/official_qtl_credible_sets/raw/{dataset_id}.credible_sets.tsv.gz"
        if not path.exists():
            raise FileNotFoundError(path)
        official[dataset_id] = load_official_gene_rows(path, genes)

    crosschecks = []
    for row in analyses:
        plan_row = plan_by_id[row["analysis_id"]]
        dataset_id = request_by_id[row["request_id"]]["dataset_id"]
        gene_rows = official[dataset_id].get(row["gene_id"], [])
        official_rsids = {item["rsid"].lower() for item in gene_rows if item["rsid"]}
        official_cs_ids = sorted({item["cs_id"] for item in gene_rows})
        official_max_pip = max((numeric(item["pip"]) for item in gene_rows), default=float("nan"))
        coloc_summary = Path(root / f"{row['output_prefix']}.summary.tsv")
        signal_rows = read_tsv(coloc_summary) if coloc_summary.exists() else []
        shared = [
            item for item in signal_rows
            if numeric(item.get("p12")) == 1e-5 and numeric(item.get("PP.H4.abf")) >= 0.8
        ]
        shared_hits = sorted({item["hit2"].lower() for item in shared if item.get("hit2")})
        matching_hits = sorted(set(shared_hits).intersection(official_rsids))
        if row["susie_status"] != "PASS_SHARED_SIGNAL":
            status = "NOT_ELIGIBLE_NO_VALID_SHARED_SIGNAL"
        elif not gene_rows:
            status = "FAIL_GENE_ABSENT_FROM_OFFICIAL_QTL_CS"
        elif not shared_hits:
            status = "FAIL_NO_SHARED_QTL_REPRESENTATIVE"
        elif set(shared_hits).issubset(official_rsids):
            status = "PASS_OFFICIAL_QTL_CS_CONCORDANT"
        else:
            status = "FAIL_SHARED_QTL_HIT_ABSENT_FROM_OFFICIAL_CS"
        crosschecks.append({
            **row,
            "dataset_id": dataset_id,
            "panel_id": panel_by_dataset[dataset_id]["panel_id"],
            "official_gene_credible_sets": len(official_cs_ids),
            "official_gene_credible_set_variants": len(gene_rows),
            "official_max_pip": "NA" if not math.isfinite(official_max_pip) else f"{official_max_pip:.12g}",
            "shared_qtl_hits": ";".join(shared_hits),
            "shared_hits_in_official_cs": ";".join(matching_hits),
            "official_qtl_cs_crosscheck": status,
        })

    output_dir = root / "results/genetic_anchor/official_qtl_credible_sets"
    write_tsv(output_dir / "analysis_crosscheck.tsv", crosschecks, list(crosschecks[0]))

    by_gene = defaultdict(list)
    for row in crosschecks:
        by_gene[row["gene_id"]].append(row)
    gene_rows = []
    for gene_id, rows in sorted(by_gene.items(), key=lambda item: item[1][0]["region_id"]):
        primary_pass = [
            row for row in rows
            if row["source_role"] == "primary"
            and row["official_qtl_cs_crosscheck"] == "PASS_OFFICIAL_QTL_CS_CONCORDANT"
        ]
        replication_pass = [
            row for row in rows
            if row["source_role"] == "replication"
            and row["official_qtl_cs_crosscheck"] == "PASS_OFFICIAL_QTL_CS_CONCORDANT"
        ]
        annotation = annotation_by_gene.get(gene_id, {})
        symbol = rows[0]["gene_symbol"]
        direction = rows[0]["expected_risk_expression_direction"]
        lock = (
            bool(primary_pass)
            and symbol not in {"", "NA", "novel transcript"}
            and direction in {"up", "down"}
            and annotation.get("annotation_status") == "resolved"
        )
        gene_rows.append({
            "region_id": rows[0]["region_id"],
            "gene_id": gene_id,
            "gene_symbol": symbol,
            "risk_expression_direction": direction,
            "primary_official_cs_concordant_analyses": len(primary_pass),
            "replication_official_cs_concordant_analyses": len(replication_pass),
            "primary_supporting_analysis_ids": ";".join(row["analysis_id"] for row in primary_pass),
            "replication_supporting_analysis_ids": ";".join(row["analysis_id"] for row in replication_pass),
            "gene_biotype": annotation.get("biotype", "NA"),
            "annotation_status": annotation.get("annotation_status", "NA"),
            "provisional_tier": "T1_locked" if lock else "T1_not_locked",
            "score_eligible": "yes" if lock else "no",
            "lock_basis": "primary_SuSiE_H4_ge_0.8_and_official_QTL_CS_hit_concordance" if lock else "official_QTL_CS_crosscheck_failed",
        })
    write_tsv(output_dir / "tier1_freeze_candidates.tsv", gene_rows, list(gene_rows[0]))
    locked = [row for row in gene_rows if row["provisional_tier"] == "T1_locked"]
    gate = "GO" if len(locked) >= 3 else "HOLD"
    gate_rows = [
        {"metric": "candidate_genes", "value": len(gene_rows), "interpretation": "direction-resolved genes entering official QTL credible-set crosscheck"},
        {"metric": "t1_locked_genes", "value": len(locked), "interpretation": "non-MHC genes with primary SuSiE H4 >= 0.80 and official QTL credible-set concordance"},
        {"metric": "expression_gate", "value": gate, "interpretation": "GO requires at least 3 unique direction-resolved non-MHC T1_locked genes"},
    ]
    write_tsv(output_dir / "expression_unlock_gate.tsv", gate_rows, list(gate_rows[0]))
    print(f"SUMMARY\tanalyses={len(crosschecks)}\tgenes={len(gene_rows)}\tlocked={len(locked)}\tgate={gate}")


if __name__ == "__main__":
    main()
