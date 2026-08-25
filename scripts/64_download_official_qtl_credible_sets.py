#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import shutil
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


def parse_args():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=project)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def validate_gzip(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    required = {"molecular_trait_id", "gene_id", "cs_id", "variant", "rsid", "pip"}
    missing = sorted(required.difference(header))
    if missing:
        raise RuntimeError(f"{path.name}: missing columns {','.join(missing)}")
    return header


def main():
    args = parse_args()
    root = args.project_root.resolve()
    plan = read_tsv(root / "config/vitiligo_replicated_gene_susie_plan.tsv")
    panel = read_tsv(root / "config/vitiligo_qtl_coloc_panel.tsv")
    panel_by_dataset = {row["dataset_id"]: row for row in panel}
    requests = read_tsv(root / "config/vitiligo_primary_qtl_region_requests.tsv")
    requests += read_tsv(root / "config/vitiligo_triggered_replication_qtl_requests.tsv")
    request_by_id = {row["request_id"]: row for row in requests}
    dataset_ids = sorted({request_by_id[row["request_id"]]["dataset_id"] for row in plan})
    output_dir = root / "results/genetic_anchor/official_qtl_credible_sets/raw"
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    for dataset_id in dataset_ids:
        metadata = panel_by_dataset[dataset_id]
        url = metadata["credible_set_url"]
        suffix = ".parquet" if url.endswith(".parquet") else ".tsv.gz"
        destination = output_dir / f"{dataset_id}.credible_sets{suffix}"
        status = "REUSED"
        if args.force or not destination.exists():
            temporary = destination.with_suffix(destination.suffix + ".part")
            request = urllib.request.Request(url, headers={"User-Agent": "vitiligo-qtl-audit/1.0"})
            with urllib.request.urlopen(request, timeout=120) as response, temporary.open("wb") as target:
                shutil.copyfileobj(response, target, length=1024 * 1024)
            temporary.replace(destination)
            status = "DOWNLOADED"
        if destination.suffix == ".gz":
            columns = validate_gzip(destination)
        else:
            columns = []
        manifest.append({
            "dataset_id": dataset_id,
            "panel_id": metadata["panel_id"],
            "study_label": metadata["study_label"],
            "tissue_or_cell": metadata["tissue_or_cell"],
            "source_url": url,
            "local_file": str(destination.relative_to(root)),
            "bytes": destination.stat().st_size,
            "sha256": sha256(destination),
            "schema_column_count": len(columns),
            "download_status": status,
            "verified_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        })
        print(f"{dataset_id}\t{status}\t{destination.stat().st_size}", flush=True)
    write_tsv(
        root / "results/genetic_anchor/official_qtl_credible_sets/download_manifest.tsv",
        manifest,
        list(manifest[0]),
    )
    print(f"SUMMARY\tdatasets={len(manifest)}\tbytes={sum(int(row['bytes']) for row in manifest)}")


if __name__ == "__main__":
    main()
