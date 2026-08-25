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
    parser = argparse.ArgumentParser(
        description="Run resumable vitiligo GWAS-primary QTL harmonization and coloc batch."
    )
    parser.add_argument("--project-root", type=Path, default=project)
    parser.add_argument(
        "--chain",
        type=Path,
        default=project.parents[1] / "reference/liftover/hg19ToHg38.over.chain.gz",
    )
    parser.add_argument(
        "--rscript",
        type=Path,
        default=project.parents[1] / ".envs/lava-r/bin/Rscript",
    )
    parser.add_argument("--request-id")
    parser.add_argument("--region-id")
    parser.add_argument("--max-requests", type=int)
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
    rows = read_tsv(path)
    return {row["metric"]: row["value"] for row in rows}


def qc_passes(path, expected_status):
    qc = read_qc(path)
    return qc.get("status") == expected_status


def coloc_output_valid(path):
    if not path.exists() or path.stat().st_size == 0:
        return False
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames is not None and "PP.H4" in reader.fieldnames and next(reader, None) is not None


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class BatchLog:
    fields = [
        "timestamp_utc", "stage", "unit_id", "status", "return_code",
        "elapsed_seconds", "command", "log_file", "message",
    ]

    def __init__(self, path):
        self.path = path
        self.rows = read_tsv(path) if path.exists() else []

    def latest_status(self, stage, unit_id):
        matches = [
            row for row in self.rows
            if row["stage"] == stage and row["unit_id"] == unit_id
        ]
        return matches[-1]["status"] if matches else None

    def add(self, **row):
        self.rows.append(row)
        write_tsv(self.path, self.rows, self.fields)


def run_command(command, cwd, log_path, batch_log, stage, unit_id):
    started = datetime.now(timezone.utc)
    environment = os.environ.copy()
    environment["PYTHONPYCACHEPREFIX"] = "/private/tmp/vitiligo_primary_qtl_pycache"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        command,
        cwd=cwd,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    output = result.stdout or ""
    log_path.write_text(output, encoding="utf-8")
    elapsed = (datetime.now(timezone.utc) - started).total_seconds()
    status = "PASS" if result.returncode == 0 else "FAIL"
    message = ""
    if result.returncode != 0:
        lines = [line.strip() for line in output.splitlines() if line.strip()]
        message = lines[-1][:500] if lines else "command failed without output"
    batch_log.add(
        timestamp_utc=utc_now(),
        stage=stage,
        unit_id=unit_id,
        status=status,
        return_code=result.returncode,
        elapsed_seconds=f"{elapsed:.3f}",
        command=shlex.join(str(item) for item in command),
        log_file=str(log_path.relative_to(cwd)),
        message=message,
    )
    return result.returncode == 0


def aggregate_outputs(root, requests):
    request_by_id = {row["request_id"]: row for row in requests}
    batch_root = root / "results/genetic_anchor/primary_qtl_batch"
    coloc_rows = []
    qc_rows = []
    qc_metrics = set()

    for request_id, request in request_by_id.items():
        summary = batch_root / f"coloc/{request_id}.summary.tsv"
        if summary.exists():
            for row in read_tsv(summary):
                row = {
                    "panel_id": request["panel_id"],
                    "study_label": request["study_label"],
                    "tissue_or_cell": request["tissue_or_cell"],
                    "qtl_metadata_sample_size": request["sample_size"],
                    **row,
                }
                coloc_rows.append(row)
        qc = read_qc(batch_root / f"harmonized/{request_id}.qc.tsv")
        if qc:
            qc_metrics.update(metric for metric in qc if metric != "request_id")
            qc_rows.append({"request_id": request_id, **qc})

    if qc_rows:
        fields = ["request_id"] + sorted(qc_metrics)
        write_tsv(
            batch_root / "primary_harmonization_qc_wide.tsv",
            [{field: row.get(field, "") for field in fields} for row in qc_rows],
            fields,
        )
    if not coloc_rows:
        return

    coloc_fields = list(coloc_rows[0])
    write_tsv(batch_root / "primary_coloc_abf_all.tsv", coloc_rows, coloc_fields)
    candidates = []
    for row in coloc_rows:
        try:
            is_primary = float(row["p12"]) == 1e-5
            supported = float(row["PP.H4"]) >= 0.8
        except (ValueError, TypeError):
            continue
        if is_primary and supported and row["risk_expression_direction"] != "unknown":
            candidates.append(row)
    write_tsv(
        batch_root / "coloc_abf_screening_candidates.tsv",
        candidates,
        coloc_fields,
    )


def main():
    args = parse_args()
    root = args.project_root.resolve()
    scripts = root / "scripts"
    requests_path = root / "config/vitiligo_primary_qtl_region_requests.tsv"
    requests = read_tsv(requests_path)
    if args.request_id:
        requests = [row for row in requests if row["request_id"] == args.request_id]
    if args.region_id:
        requests = [row for row in requests if row["qtl_region_id"] == args.region_id]
    if args.max_requests is not None:
        if args.max_requests <= 0:
            raise SystemExit("--max-requests must be positive")
        requests = requests[:args.max_requests]
    if not requests:
        raise SystemExit("No primary QTL requests matched the filters")

    batch_root = root / "results/genetic_anchor/primary_qtl_batch"
    for directory in ("gwas", "harmonized", "coloc", "logs"):
        (batch_root / directory).mkdir(parents=True, exist_ok=True)
    batch_log = BatchLog(batch_root / "batch_events.tsv")
    failed_regions = set()

    region_ids = list(dict.fromkeys(row["qtl_region_id"] for row in requests))
    for region_id in region_ids:
        mapped = batch_root / f"gwas/{region_id}.mapped.tsv.gz"
        rejected = batch_root / f"gwas/{region_id}.rejected.tsv.gz"
        qc_path = batch_root / f"gwas/{region_id}.qc.tsv"
        if qc_passes(qc_path, "PASS_region_liftover_pending_qtl_harmonization"):
            continue
        if batch_log.latest_status("liftover", region_id) == "FAIL" and not args.retry_failed:
            failed_regions.add(region_id)
            continue
        command = [
            sys.executable, scripts / "54_liftover_vitiligo_gwas_region.py",
            "--gwas", root / "data/processed/GCST004785.standardized.tsv.gz",
            "--leads", root / "config/vitiligo_gwas_ld_leads_grch38.tsv",
            "--regions", root / "config/vitiligo_qtl_regions_grch38.tsv",
            "--region-id", region_id,
            "--chain", args.chain,
            "--mapped", mapped,
            "--rejected", rejected,
            "--qc", qc_path,
        ]
        passed = run_command(
            command, root, batch_root / f"logs/liftover_{region_id}.log",
            batch_log, "liftover", region_id,
        )
        if not passed or not qc_passes(qc_path, "PASS_region_liftover_pending_qtl_harmonization"):
            failed_regions.add(region_id)

    for request in requests:
        request_id = request["request_id"]
        region_id = request["qtl_region_id"]
        if region_id in failed_regions:
            batch_log.add(
                timestamp_utc=utc_now(), stage="harmonize", unit_id=request_id,
                status="SKIP_REGION_FAILED", return_code="", elapsed_seconds="0",
                command="", log_file="", message=region_id,
            )
            continue

        mapped = batch_root / f"gwas/{region_id}.mapped.tsv.gz"
        output = batch_root / f"harmonized/{request_id}.tsv.gz"
        rejected = batch_root / f"harmonized/{request_id}.rejected.tsv.gz"
        qc_path = batch_root / f"harmonized/{request_id}.qc.tsv"
        harmonized_pass = qc_passes(qc_path, "PASS_full_region_harmonization")
        if not harmonized_pass:
            if batch_log.latest_status("harmonize", request_id) == "FAIL" and not args.retry_failed:
                continue
            command = [
                sys.executable, scripts / "55_harmonize_vitiligo_gwas_eqtl_region.py",
                "--gwas", mapped,
                "--requests", requests_path,
                "--request-id", request_id,
                "--output", output,
                "--rejected", rejected,
                "--qc", qc_path,
            ]
            harmonized_pass = run_command(
                command, root, batch_root / f"logs/harmonize_{request_id}.log",
                batch_log, "harmonize", request_id,
            ) and qc_passes(qc_path, "PASS_full_region_harmonization")
        if not harmonized_pass:
            continue

        qc = read_qc(qc_path)
        technical_errors = sum(
            int(qc.get(metric, 0))
            for metric in (
                "qtl_malformed_rows", "qtl_coordinate_mismatch_rows",
                "qtl_variant_id_mismatch_rows",
            )
        )
        mismatch_fraction = float(qc.get("allele_mismatch_fraction", 0))
        unique_variants = int(qc.get("harmonized_unique_variants", 0))
        if technical_errors > 0 or mismatch_fraction > 0.05:
            batch_log.add(
                timestamp_utc=utc_now(), stage="technical_gate", unit_id=request_id,
                status="FAIL_QC", return_code="", elapsed_seconds="0", command="",
                log_file=str(qc_path.relative_to(root)),
                message=f"technical_errors={technical_errors}; mismatch_fraction={mismatch_fraction:.6g}",
            )
            continue
        if unique_variants < 100:
            batch_log.add(
                timestamp_utc=utc_now(), stage="coloc", unit_id=request_id,
                status="SKIP_LT100_SHARED_VARIANTS", return_code="", elapsed_seconds="0",
                command="", log_file=str(qc_path.relative_to(root)),
                message=f"harmonized_unique_variants={unique_variants}",
            )
            continue

        summary = batch_root / f"coloc/{request_id}.summary.tsv"
        posteriors = batch_root / f"coloc/{request_id}.snp_posteriors.tsv.gz"
        session = batch_root / f"coloc/{request_id}.sessionInfo.txt"
        if coloc_output_valid(summary):
            continue
        if batch_log.latest_status("coloc", request_id) == "FAIL" and not args.retry_failed:
            continue
        command = [
            args.rscript, scripts / "56_run_vitiligo_qtl_coloc_abf.R",
            output, summary, posteriors, session,
        ]
        run_command(
            command, root, batch_root / f"logs/coloc_{request_id}.log",
            batch_log, "coloc", request_id,
        )
        aggregate_outputs(root, requests)

    aggregate_outputs(root, requests)
    completed = sum(
        coloc_output_valid(batch_root / f"coloc/{row['request_id']}.summary.tsv")
        for row in requests
    )
    print(
        f"SUMMARY\trequests={len(requests)}\tcoloc_completed={completed}"
        f"\tfailed_regions={len(failed_regions)}\tbatch_root={batch_root}"
    )


if __name__ == "__main__":
    main()
