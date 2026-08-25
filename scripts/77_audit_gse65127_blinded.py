#!/usr/bin/env python3
"""Blinded technical audit and metadata/probe freeze for GSE65127.

This script deliberately does not parse or report expression values.
"""

import argparse
import csv
import gzip
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path


TARGETS = ("CASP7", "ASIP", "RERE-AS1", "RNASET2", "SESN3")
EXPECTED_STATES = {"lesional", "nonlesional", "perilesional"}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sample_rows(matrix_path):
    wanted = {"!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"}
    fields = {}
    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            key = line.split("\t", 1)[0]
            if key not in wanted:
                continue
            fields[key] = next(csv.reader([line], delimiter="\t"))[1:]
    if set(fields) != wanted:
        raise ValueError(f"Missing sample fields: {sorted(wanted - set(fields))}")

    rows = []
    sample_vectors = (
        fields["!Sample_geo_accession"],
        fields["!Sample_title"],
        fields["!Sample_platform_id"],
    )
    if len({len(values) for values in sample_vectors}) != 1:
        raise ValueError("Sample metadata vectors differ in length")
    for gsm, title, platform in zip(*sample_vectors):
        token = re.search(r"\[(\d+)_S(\d+)_(NST|LST|NLST|PLST)\]", title)
        if not token:
            raise ValueError(f"Unrecognized title: {title}")
        source_id, subject_number, code = token.groups()
        state = {
            "NST": "healthy_control",
            "LST": "lesional",
            "NLST": "nonlesional",
            "PLST": "perilesional",
        }[code]
        subject_id = f"HV-{subject_number}" if code == "NST" else f"VIT-{subject_number}"
        rows.append(
            {
                "gsm_accession": gsm,
                "sample_title": title,
                "source_id": source_id,
                "subject_id": subject_id,
                "state_code": code,
                "lesion_state": state,
                "platform": platform,
                "analysis_inclusion": "yes" if code != "NST" else "sensitivity_only",
                "exclusion_reason": "",
            }
        )
    return rows


def annotation_rows(annotation_path):
    rows = []
    with gzip.open(annotation_path, "rt", encoding="utf-8", errors="replace") as handle:
        header = None
        in_table = False
        for line in handle:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parsed = next(csv.reader([line], delimiter="\t"))
            if header is None:
                header = parsed
                required = {"ID", "Gene title", "Gene symbol", "Gene ID"}
                if not required <= set(header):
                    raise ValueError(f"GPL570 annotation columns missing: {sorted(required - set(header))}")
                continue
            record = dict(zip(header, parsed))
            symbols = [value.strip() for value in record.get("Gene symbol", "").split("///")]
            for target in TARGETS:
                if target in symbols:
                    rows.append(
                        {
                            "gene": target,
                            "probe_id": record["ID"],
                            "gene_title": record.get("Gene title", ""),
                            "gene_symbol_raw": record.get("Gene symbol", ""),
                            "entrez_gene_raw": record.get("Gene ID", ""),
                            "refseq_transcript_id": record.get("RefSeq Transcript ID", ""),
                            "mapping_status": "official_GPL570_exact_symbol",
                            "aggregation_rule": "single_probe" if target == "CASP7" else "samplewise_median_all_exact_symbol_probes",
                        }
                    )
    return rows


def write_tsv(path, rows, fieldnames=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    project_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=project_root)
    args = parser.parse_args()
    raw_dir = args.project_root / "data" / "raw" / "geo" / "GSE65127"
    out_dir = args.project_root / "results" / "gse65127"
    matrix_path = raw_dir / "GSE65127_series_matrix.txt.gz"
    annotation_path = raw_dir / "GPL570.annot.gz"
    for path in (matrix_path, annotation_path):
        if not path.exists():
            raise FileNotFoundError(path)

    samples = sample_rows(matrix_path)
    probes = annotation_rows(annotation_path)
    counts = Counter(row["lesion_state"] for row in samples)
    patient_states = defaultdict(set)
    patient_source_ids = defaultdict(set)
    for row in samples:
        if row["analysis_inclusion"] == "yes":
            patient_states[row["subject_id"]].add(row["lesion_state"])
            patient_source_ids[row["subject_id"]].add(row["source_id"])

    assertions = [
        ("total_samples", len(samples) == 40, len(samples), "40"),
        ("platform_GPL570_only", {row["platform"] for row in samples} == {"GPL570"}, ";".join(sorted({row["platform"] for row in samples})), "GPL570"),
        ("state_counts", counts == Counter({"healthy_control": 10, "lesional": 10, "nonlesional": 10, "perilesional": 10}), ";".join(f"{k}={v}" for k, v in sorted(counts.items())), "10_each"),
        ("ten_patient_subjects", len(patient_states) == 10, len(patient_states), "10"),
        ("complete_patient_triplets", all(states == EXPECTED_STATES for states in patient_states.values()), sum(states == EXPECTED_STATES for states in patient_states.values()), "10"),
        ("source_id_constant_within_patient", all(len(ids) == 1 for ids in patient_source_ids.values()), sum(len(ids) == 1 for ids in patient_source_ids.values()), "10"),
        ("CASP7_single_exact_probe", sum(row["gene"] == "CASP7" for row in probes) == 1, sum(row["gene"] == "CASP7" for row in probes), "1"),
    ]
    assertion_rows = [
        {"check": name, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}
        for name, passed, observed, expected in assertions
    ]
    if not all(passed for _, passed, _, _ in assertions):
        write_tsv(out_dir / "GSE65127_blinded_audit_assertions.tsv", assertion_rows)
        raise RuntimeError("GSE65127 blinded audit failed; expression remains locked")

    mapped = {row["gene"] for row in probes}
    for target in TARGETS:
        if target not in mapped:
            probes.append(
                {
                    "gene": target,
                    "probe_id": "NA",
                    "gene_title": "",
                    "gene_symbol_raw": "",
                    "entrez_gene_raw": "",
                    "refseq_transcript_id": "",
                    "mapping_status": "not_measurable_no_exact_symbol_in_official_GPL570_annotation",
                    "aggregation_rule": "not_analyzed",
                }
            )

    manifest = []
    for path, source in (
        (matrix_path, "NCBI_GEO_series_matrix"),
        (annotation_path, "NCBI_GEO_GPL570_annotation"),
        (raw_dir / "filelist.txt", "NCBI_GEO_supplement_filelist"),
    ):
        if path.exists():
            manifest.append(
                {
                    "file": path.name,
                    "source": source,
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )

    write_tsv(out_dir / "GSE65127_frozen_sample_metadata.tsv", samples)
    write_tsv(out_dir / "GSE65127_frozen_probe_mapping.tsv", sorted(probes, key=lambda row: (TARGETS.index(row["gene"]), row["probe_id"])))
    write_tsv(out_dir / "GSE65127_blinded_audit_assertions.tsv", assertion_rows)
    write_tsv(out_dir / "GSE65127_download_manifest.tsv", manifest)
    (out_dir / "GSE65127_EXPRESSION_UNLOCKED.txt").write_text(
        "PASS: metadata, pairing, platform, and probe mapping were frozen before expression analysis.\n",
        encoding="ascii",
    )
    print("GSE65127 blinded technical audit: PASS")
    print(f"Samples: {len(samples)}; complete patient triplets: {len(patient_states)}")
    print("CASP7 frozen probe: 207181_s_at")
    print("Expression analysis may now be unlocked.")


if __name__ == "__main__":
    main()
