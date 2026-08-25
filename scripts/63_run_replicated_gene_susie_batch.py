#!/usr/bin/env python3
import argparse
import csv
import os
import shlex
import subprocess
import math
from datetime import datetime, timezone
from pathlib import Path


def parse_args():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=project)
    parser.add_argument(
        "--rscript", type=Path,
        default=project.parents[1] / ".envs/lava-r/bin/Rscript",
    )
    parser.add_argument(
        "--reference-prefix", type=Path,
        default=project.parents[1] / "lava-ukb-v1.1/reference/lava-ukb-v1.1",
    )
    parser.add_argument("--retry-failed", action="store_true")
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def long_qc(path):
    if not path.exists():
        return {}
    return {row["metric"]: row["value"] for row in read_tsv(path)}


def numeric(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


class Events:
    fields = [
        "timestamp_utc", "analysis_id", "status", "return_code",
        "elapsed_seconds", "command", "log_file", "message",
    ]

    def __init__(self, path):
        self.path = path
        self.rows = read_tsv(path) if path.exists() else []

    def latest(self, analysis_id):
        rows = [row for row in self.rows if row["analysis_id"] == analysis_id]
        return rows[-1]["status"] if rows else None

    def add(self, row):
        self.rows.append(row)
        write_tsv(self.path, self.rows, self.fields)


def run(command, root, log_path, events, analysis_id):
    started = datetime.now(timezone.utc)
    environment = os.environ.copy()
    result = subprocess.run(
        command, cwd=root, env=environment, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    output = result.stdout or ""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(output, encoding="utf-8")
    lines = [line.strip() for line in output.splitlines() if line.strip()]
    events.add({
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "analysis_id": analysis_id,
        "status": "PASS" if result.returncode == 0 else "FAIL",
        "return_code": result.returncode,
        "elapsed_seconds": f"{(datetime.now(timezone.utc) - started).total_seconds():.3f}",
        "command": shlex.join(str(item) for item in command),
        "log_file": str(log_path.relative_to(root)),
        "message": "" if result.returncode == 0 else (lines[-1][:500] if lines else "no output"),
    })
    return result.returncode == 0


def aggregate(root, plan):
    analysis_rows = []
    for item in plan:
        prefix = root / item["output_prefix"]
        result = long_qc(Path(str(prefix) + ".result_qc.tsv"))
        ld = long_qc(Path(str(prefix) + ".ld_qc.tsv"))
        consistency_path = Path(str(prefix) + ".ld_consistency.tsv")
        consistency = read_tsv(consistency_path) if consistency_path.exists() else []
        consistency_by_pheno = {row["phenotype"]: row for row in consistency}
        if not result:
            continue
        max_h4 = numeric(result["maximum_PP.H4_p12_1e-5"])
        max_h4_conservative = numeric(result["maximum_PP.H4_p12_1e-6"])
        max_correction = numeric(ld["maximum_absolute_psd_correction"])
        gwas_s = abs(numeric(consistency_by_pheno["vitiligo"]["estimate_s_analysis_matrix"]))
        qtl_s = abs(numeric(consistency_by_pheno["qtl"]["estimate_s_analysis_matrix"]))
        converged = result["gwas_susie_converged"] == "TRUE" and result["qtl_susie_converged"] == "TRUE"
        ld_ok = (
            all(math.isfinite(value) for value in (max_correction, gwas_s, qtl_s))
            and max_correction <= 0.05
            and max(gwas_s, qtl_s) <= 0.1
        )
        if not converged:
            status = "FAIL_SUSIE_NOT_CONVERGED"
        elif not ld_ok:
            status = "WARN_EXTERNAL_LD_INCONSISTENT"
        elif math.isfinite(max_h4) and max_h4 >= 0.8:
            status = "PASS_SHARED_SIGNAL"
        else:
            status = "FAIL_NO_SHARED_SIGNAL"
        analysis_rows.append({
            **item,
            "n_ld_aligned_variants": ld["ld_aligned_variants"],
            "minimum_eigenvalue_raw": ld["minimum_eigenvalue_raw"],
            "maximum_absolute_psd_correction": ld["maximum_absolute_psd_correction"],
            "gwas_estimate_s": f"{gwas_s:.12g}",
            "qtl_estimate_s": f"{qtl_s:.12g}",
            "gwas_credible_sets": result["gwas_credible_sets"],
            "qtl_credible_sets": result["qtl_credible_sets"],
            "maximum_PP.H4_p12_1e-5": result["maximum_PP.H4_p12_1e-5"],
            "maximum_PP.H4_p12_1e-6": result["maximum_PP.H4_p12_1e-6"],
            "susie_status": status,
        })

    output_root = root / "results/genetic_anchor/susie_qtl_sensitivity"
    if analysis_rows:
        write_tsv(
            output_root / "susie_analysis_summary.tsv",
            analysis_rows, list(analysis_rows[0]),
        )

    gene_rows = []
    keys = sorted({(row["region_id"], row["gene_id"]) for row in analysis_rows})
    for region_id, gene_id in keys:
        rows = [
            row for row in analysis_rows
            if row["region_id"] == region_id and row["gene_id"] == gene_id
        ]
        primary = [row for row in rows if row["source_role"] == "primary"]
        replication = [row for row in rows if row["source_role"] == "replication"]
        primary_pass = [row for row in primary if row["susie_status"] == "PASS_SHARED_SIGNAL"]
        replication_pass = [row for row in replication if row["susie_status"] == "PASS_SHARED_SIGNAL"]
        if primary_pass and replication_pass:
            gate = "PASS_PRIMARY_AND_REPLICATION_MULTISIGNAL"
        elif not primary_pass:
            gate = "FAIL_NO_PRIMARY_MULTISIGNAL_SUPPORT"
        else:
            gate = "FAIL_NO_REPLICATION_MULTISIGNAL_SUPPORT"
        gene_rows.append({
            "region_id": region_id,
            "gene_id": gene_id,
            "gene_symbol": rows[0]["gene_symbol"],
            "expected_risk_expression_direction": rows[0]["expected_risk_expression_direction"],
            "primary_analyses": len(primary),
            "primary_shared_signal_pass": len(primary_pass),
            "replication_analyses": len(replication),
            "replication_shared_signal_pass": len(replication_pass),
            "conservative_p12_1e-6_pass": sum(
                numeric(row["maximum_PP.H4_p12_1e-6"]) >= 0.8 for row in rows
            ),
            "supporting_analysis_ids": ";".join(row["analysis_id"] for row in rows if row["susie_status"] == "PASS_SHARED_SIGNAL"),
            "susie_gene_gate": gate,
            "tier1_status": "PENDING_official_QTL_credible_set_crosscheck",
        })
    if gene_rows:
        write_tsv(
            output_root / "susie_gene_gate_summary.tsv",
            gene_rows, list(gene_rows[0]),
        )
    return analysis_rows, gene_rows


def main():
    args = parse_args()
    root = args.project_root.resolve()
    plan = read_tsv(root / "config/vitiligo_replicated_gene_susie_plan.tsv")
    output_root = root / "results/genetic_anchor/susie_qtl_sensitivity"
    (output_root / "logs").mkdir(parents=True, exist_ok=True)
    events = Events(output_root / "batch_events.tsv")

    for item in plan:
        prefix = root / item["output_prefix"]
        result_qc = Path(str(prefix) + ".result_qc.tsv")
        if long_qc(result_qc).get("status", "").startswith("PASS_"):
            continue
        if events.latest(item["analysis_id"]) == "FAIL" and not args.retry_failed:
            continue
        command = [
            args.rscript,
            root / "scripts/61_run_vitiligo_qtl_susie_coloc.R",
            root / item["harmonized_input"], item["gene_id"],
            args.reference_prefix, prefix,
        ]
        run(
            command, root, output_root / f"logs/{item['analysis_id']}.log",
            events, item["analysis_id"],
        )
        aggregate(root, plan)

    analysis_rows, gene_rows = aggregate(root, plan)
    print(
        f"SUMMARY\tplanned={len(plan)}\tcompleted={len(analysis_rows)}"
        f"\tanalysis_pass={sum(row['susie_status'] == 'PASS_SHARED_SIGNAL' for row in analysis_rows)}"
        f"\tgene_gate_pass={sum(row['susie_gene_gate'].startswith('PASS_') for row in gene_rows)}"
    )


if __name__ == "__main__":
    main()
