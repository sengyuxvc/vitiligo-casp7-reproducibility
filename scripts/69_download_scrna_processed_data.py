#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import tarfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


GSE298871_SAMPLES = {
    "GSM9025366": "486_LS",
    "GSM9025367": "486_NL",
    "GSM9025374": "DER114_LS",
    "GSM9025375": "DER114_NL",
    "GSM9025376": "DER115_LS",
    "GSM9025377": "DER115_NL",
    "GSM9025378": "DER119_LS",
    "GSM9025379": "DER119_NL",
    "GSM9025380": "DER120_LS",
    "GSM9025381": "DER120_NL",
}
GSE203262_PATIENTS = ("PtA", "PtC", "PtD", "PtE", "PtF", "PtG")


def parse_args():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=root)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--chunk-mib", type=int, default=1)
    parser.add_argument("--dataset", choices=("all", "GSE298871", "GSE203262"), default="all")
    return parser.parse_args()


def targets(root, dataset):
    rows = []
    if dataset in {"all", "GSE298871"}:
        base = root / "data/raw/geo/GSE298871/paired_matrices"
        for gsm, label in GSE298871_SAMPLES.items():
            for kind, extension in (("barcodes", "tsv.gz"), ("features", "tsv.gz"), ("matrix", "mtx.gz")):
                name = f"{gsm}_{label}_{kind}.{extension}"
                rows.append({
                    "dataset": "GSE298871",
                    "unit": label,
                    "file_type": kind,
                    "url": f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:7]}nnn/{gsm}/suppl/{name}",
                    "path": base / name,
                })
    if dataset in {"all", "GSE203262"}:
        base = root / "data/raw/geo/GSE203262/processed_archives"
        for patient in GSE203262_PATIENTS:
            name = f"GSE203262_{patient}_processed.tar.gz"
            rows.append({
                "dataset": "GSE203262",
                "unit": patient,
                "file_type": "processed_archive",
                "url": f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203262/suppl/{name}",
                "path": base / name,
            })
    return rows


def remote_size(url):
    request = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "vitiligo-scrna-audit/1.0"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return int(response.headers["Content-Length"])


def download_chunk(url, part_path, start, stop, retries=8):
    expected = stop - start + 1
    if part_path.exists() and part_path.stat().st_size == expected:
        return "REUSED"
    for attempt in range(1, retries + 1):
        temporary = part_path.with_suffix(part_path.suffix + ".tmp")
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "Range": f"bytes={start}-{stop}",
                    "User-Agent": "vitiligo-scrna-audit/1.0",
                },
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                if response.status != 206:
                    raise RuntimeError(f"Expected HTTP 206, received {response.status}")
                content_range = response.headers.get("Content-Range", "")
                if not content_range.startswith(f"bytes {start}-{stop}/"):
                    raise RuntimeError(f"Unexpected Content-Range: {content_range}")
                with temporary.open("wb") as handle:
                    shutil.copyfileobj(response, handle, length=1024 * 1024)
            if temporary.stat().st_size != expected:
                raise RuntimeError(f"Short block: {temporary.stat().st_size} != {expected}")
            temporary.replace(part_path)
            return "DOWNLOADED"
        except Exception:
            if temporary.exists():
                temporary.unlink()
            if attempt == retries:
                raise
            time.sleep(min(2 ** attempt, 30))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate(path, logical_name=None):
    name = logical_name or path.name
    if name.endswith((".tsv.gz", ".mtx.gz")):
        with gzip.open(path, "rb") as handle:
            while handle.read(1024 * 1024):
                pass
        return "PASS_gzip_crc"
    if name.endswith(".tar.gz"):
        with tarfile.open(path, "r:gz") as archive:
            members = archive.getmembers()
            if not members:
                raise RuntimeError(f"Empty tar archive: {path}")
        return f"PASS_tar_gzip_members_{len(members)}"
    raise RuntimeError(f"No validator for {path}")


def download_file(item, workers, chunk_size):
    destination = item["path"]
    destination.parent.mkdir(parents=True, exist_ok=True)
    size = remote_size(item["url"])
    if destination.exists() and destination.stat().st_size == size:
        validation = validate(destination)
        return size, "REUSED", validation
    chunks_dir = destination.parent / f".{destination.name}.chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    chunks = []
    for index, start in enumerate(range(0, size, chunk_size)):
        stop = min(start + chunk_size - 1, size - 1)
        chunks.append((index, start, stop, chunks_dir / f"{index:06d}.part"))
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(download_chunk, item["url"], part_path, start, stop): index
            for index, start, stop, part_path in chunks
        }
        for future in as_completed(futures):
            future.result()
    temporary = destination.with_suffix(destination.suffix + ".assembling")
    with temporary.open("wb") as output:
        for _, start, stop, part_path in chunks:
            expected = stop - start + 1
            if part_path.stat().st_size != expected:
                raise RuntimeError(f"Invalid retained block: {part_path}")
            with part_path.open("rb") as source:
                shutil.copyfileobj(source, output, length=1024 * 1024)
    if temporary.stat().st_size != size:
        raise RuntimeError(f"Assembled size mismatch: {temporary.stat().st_size} != {size}")
    validation = validate(temporary, destination.name)
    temporary.replace(destination)
    shutil.rmtree(chunks_dir)
    return size, "DOWNLOADED", validation


def write_manifest(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def main():
    args = parse_args()
    if not 1 <= args.workers <= 12:
        raise ValueError("workers must be between 1 and 12")
    root = args.project_root.resolve()
    manifest = []
    all_targets = targets(root, args.dataset)
    for index, item in enumerate(all_targets, 1):
        started = time.time()
        size, status, validation = download_file(item, args.workers, args.chunk_mib * 1024 * 1024)
        row = {
            "dataset": item["dataset"],
            "unit": item["unit"],
            "file_type": item["file_type"],
            "source_url": item["url"],
            "local_file": str(item["path"].relative_to(root)),
            "bytes": size,
            "sha256": sha256(item["path"]),
            "validation": validation,
            "download_status": status,
            "elapsed_seconds": f"{time.time() - started:.3f}",
        }
        manifest.append(row)
        print(f"PROGRESS\t{index}/{len(all_targets)}\t{item['path'].name}\t{status}\t{size}", flush=True)
        write_manifest(root / f"data/metadata/{args.dataset}_processed_download_manifest.tsv", manifest)
    print(f"SUMMARY\tfiles={len(manifest)}\tbytes={sum(row['bytes'] for row in manifest)}")


if __name__ == "__main__":
    main()
