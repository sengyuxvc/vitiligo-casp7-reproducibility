#!/usr/bin/env python3
import argparse
import csv
import os
import shlex
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def parse_args():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=project)
    parser.add_argument(
        "--rscript",
        type=Path,
        default=project.parents[1] / ".envs/lava-r/bin/Rscript",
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


def read_qc(path):
    if not path.exists():
        return {}
    return {row["metric"]: row["value"] for row in read_tsv(path)}


def coloc_valid(path):
    if not path.exists() or path.stat().st_size == 0:
        return False
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames is not None and "PP.H4" in reader.fieldnames and next(reader, None) is not None


class EventLog:
    fields = [
        "timestamp_utc", "stage", "unit_id", "status", "return_code",
        "elapsed_seconds", "command", "log_file", "message",
    ]

    def __init__(self, path):
        self.path = path
        self.rows = read_tsv(path) if path.exists() else []

    def latest(self, stage, unit_id):
        rows = [row for row in self.rows if row["stage"] == stage and row["unit_id"] == unit_id]
        return rows[-1]["status"] if rows else None

    def add(self, **row):
        self.rows.append(row)
        write_tsv(self.path, self.rows, self.fields)


def run(command, root, log_path, events, stage, unit_id):
    started = datetime.now(timezone.utc)
    environment = os.environ.copy()
    environment["PYTHONPYCACHEPREFIX"] = "/private/tmp/vitiligo_replication_qtl_pycache"
    result = subprocess.run(
        command, cwd=root, env=environment, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    output = result.stdout or ""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(output, encoding="utf-8")
    elapsed = (datetime.now(timezone.utc) - started).total_seconds()
    lines = [line.strip() for line in output.splitlines() if line.strip()]
    events.add(
        timestamp_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        stage=stage,
        unit_id=unit_id,
        status="PASS" if result.returncode == 0 else "FAIL",
        return_code=result.returncode,
        elapsed_seconds=f"{elapsed:.3f}",
        command=shlex.join(str(item) for item in command),
        log_file=str(log_path.relative_to(root)),
        message="" if result.returncode == 0 else (lines[-1][:500] if lines else "no output"),
    )
    return result.returncode == 0


def aggregate(root, requests, candidates):
    batch = root / "results/genetic_anchor/replication_qtl_batch"
    request_map = {row["request_id"]: row for row in requests}
    primary_map = {
        (row["region_id"], row["gene_id"]): row for row in candidates
    }
    all_rows = []
    qc_rows = []
    qc_metrics = set()
    by_test = {}

    for request_id, request in request_map.items():
        summary = batch / f"coloc/{request_id}.summary.tsv"
        if summary.exists():
            for row in read_tsv(summary):
                enriched = {
                    "panel_id": request["panel_id"],
                    "study_label": request["study_label"],
                    "tissue_or_cell": request["tissue_or_cell"],
                    "trigger_type": request["trigger_type"],
                    **row,
                }
                all_rows.append(enriched)
                by_test[(request_id, row["gene_id"], float(row["p12"]))] = enriched
        qc = read_qc(batch / f"harmonized/{request_id}.qc.tsv")
        if qc:
            qc_metrics.update(metric for metric in qc if metric != "request_id")
            qc_rows.append({"request_id": request_id, **qc})

    if qc_rows:
        fields = ["request_id"] + sorted(qc_metrics)
        write_tsv(
            batch / "replication_harmonization_qc_wide.tsv",
            [{field: row.get(field, "") for field in fields} for row in qc_rows],
            fields,
        )
    if all_rows:
        write_tsv(batch / "replication_coloc_abf_all.tsv", all_rows, list(all_rows[0]))

    replication = []
    for request in requests:
        for gene_id in request["trigger_gene_ids"].split(";"):
            primary = primary_map.get((request["qtl_region_id"], gene_id), {})
            main = by_test.get((request["request_id"], gene_id, 1e-5))
            conservative = by_test.get((request["request_id"], gene_id, 1e-6))
            if main is None:
                status = "GENE_NOT_TESTED_OR_LT100"
                h3 = h4 = direction = concordant = ""
                conservative_h4 = ""
                n_variants = ""
            elif main["PP.H4"] == "NA":
                status = "DATA_INSUFFICIENT_LT100"
                h3, h4 = main["PP.H3"], main["PP.H4"]
                direction = main["risk_expression_direction"]
                concordant = ""
                conservative_h4 = conservative["PP.H4"] if conservative else ""
                n_variants = main["n_shared_variants"]
            else:
                h3_value, h4_value = float(main["PP.H3"]), float(main["PP.H4"])
                direction = main["risk_expression_direction"]
                concordant = str(
                    direction != "unknown" and direction == primary.get("risk_expression_direction")
                ).lower()
                if h4_value >= 0.8 and concordant == "true":
                    status = "REPLICATED_H4_DIRECTION_CONCORDANT"
                elif h4_value >= 0.8:
                    status = "H4_DIRECTION_UNKNOWN_OR_DISCORDANT"
                elif h3_value >= 0.8:
                    status = "NOT_REPLICATED_DISTINCT_SIGNALS_H3"
                else:
                    status = "NOT_REPLICATED_INDETERMINATE"
                h3, h4 = main["PP.H3"], main["PP.H4"]
                conservative_h4 = conservative["PP.H4"] if conservative else ""
                n_variants = main["n_shared_variants"]
            replication.append({
                "request_id": request["request_id"],
                "region_id": request["qtl_region_id"],
                "panel_id": request["panel_id"],
                "replication_study": request["study_label"],
                "replication_tissue": request["tissue_or_cell"],
                "gene_id": gene_id,
                "gene_symbol": primary.get("gene_symbol", ""),
                "primary_direction": primary.get("risk_expression_direction", ""),
                "replication_direction": direction,
                "direction_concordant": concordant,
                "n_shared_variants": n_variants,
                "PP.H3_p12_1e-5": h3,
                "PP.H4_p12_1e-5": h4,
                "PP.H4_p12_1e-6": conservative_h4,
                "replication_status": status,
            })
    if replication:
        write_tsv(
            batch / "trigger_gene_replication_summary.tsv",
            replication,
            list(replication[0]),
        )
    return replication


def main():
    args = parse_args()
    root = args.project_root.resolve()
    scripts = root / "scripts"
    requests_path = root / "config/vitiligo_triggered_replication_qtl_requests.tsv"
    candidates_path = root / "results/genetic_anchor/primary_qtl_batch/coloc_abf_candidate_gene_summary.tsv"
    requests = read_tsv(requests_path)
    candidates = read_tsv(candidates_path)
    batch = root / "results/genetic_anchor/replication_qtl_batch"
    for directory in ("harmonized", "coloc", "logs"):
        (batch / directory).mkdir(parents=True, exist_ok=True)
    events = EventLog(batch / "batch_events.tsv")

    for request in requests:
        request_id = request["request_id"]
        region_id = request["qtl_region_id"]
        gwas = root / f"results/genetic_anchor/primary_qtl_batch/gwas/{region_id}.mapped.tsv.gz"
        gwas_qc = root / f"results/genetic_anchor/primary_qtl_batch/gwas/{region_id}.qc.tsv"
        if read_qc(gwas_qc).get("status") != "PASS_region_liftover_pending_qtl_harmonization":
            raise SystemExit(f"Primary GWAS liftover QC is not PASS for {region_id}")

        output = batch / f"harmonized/{request_id}.tsv.gz"
        rejected = batch / f"harmonized/{request_id}.rejected.tsv.gz"
        qc_path = batch / f"harmonized/{request_id}.qc.tsv"
        harmonized = read_qc(qc_path).get("status") == "PASS_full_region_harmonization"
        if not harmonized:
            if events.latest("harmonize", request_id) == "FAIL" and not args.retry_failed:
                continue
            command = [
                sys.executable, scripts / "55_harmonize_vitiligo_gwas_eqtl_region.py",
                "--gwas", gwas, "--requests", requests_path,
                "--request-id", request_id, "--output", output,
                "--rejected", rejected, "--qc", qc_path,
            ]
            harmonized = run(
                command, root, batch / f"logs/harmonize_{request_id}.log",
                events, "harmonize", request_id,
            ) and read_qc(qc_path).get("status") == "PASS_full_region_harmonization"
        if not harmonized:
            continue

        qc = read_qc(qc_path)
        technical_errors = sum(int(qc.get(metric, 0)) for metric in (
            "qtl_malformed_rows", "qtl_coordinate_mismatch_rows",
            "qtl_variant_id_mismatch_rows",
        ))
        mismatch = float(qc.get("allele_mismatch_fraction", 0))
        if technical_errors or mismatch > 0.05:
            events.add(
                timestamp_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                stage="technical_gate", unit_id=request_id, status="FAIL_QC",
                return_code="", elapsed_seconds="0", command="",
                log_file=str(qc_path.relative_to(root)),
                message=f"technical_errors={technical_errors}; mismatch={mismatch}",
            )
            continue

        summary = batch / f"coloc/{request_id}.summary.tsv"
        posteriors = batch / f"coloc/{request_id}.snp_posteriors.tsv.gz"
        session = batch / f"coloc/{request_id}.sessionInfo.txt"
        if not coloc_valid(summary):
            if events.latest("coloc", request_id) == "FAIL" and not args.retry_failed:
                continue
            command = [
                args.rscript, scripts / "56_run_vitiligo_qtl_coloc_abf.R",
                output, summary, posteriors, session,
            ]
            run(
                command, root, batch / f"logs/coloc_{request_id}.log",
                events, "coloc", request_id,
            )
        aggregate(root, requests, candidates)

    replication = aggregate(root, requests, candidates)
    completed = sum(
        coloc_valid(batch / f"coloc/{request['request_id']}.summary.tsv")
        for request in requests
    )
    replicated = sum(row["replication_status"] == "REPLICATED_H4_DIRECTION_CONCORDANT" for row in replication)
    print(
        f"SUMMARY\trequests={len(requests)}\tcompleted={completed}"
        f"\ttrigger_gene_tests={len(replication)}\treplicated={replicated}"
    )


if __name__ == "__main__":
    main()
