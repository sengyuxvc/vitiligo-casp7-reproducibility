#!/usr/bin/env python3
"""Blinded metadata and probe audit for GSE75819; no effects are computed."""

import csv
import gzip
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path


TARGETS = ("CASP7", "ASIP", "RERE-AS1", "RNASET2", "SESN3")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def matrix_metadata(path):
    keys = {"!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_platform_id"}
    fields = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            key = line.split("\t", 1)[0]
            if key in keys:
                fields[key] = next(csv.reader([line], delimiter="\t"))[1:]
    if set(fields) != keys:
        raise ValueError(f"Missing metadata fields: {sorted(keys - set(fields))}")
    rows = []
    for title, gsm, source, platform in zip(
        fields["!Sample_title"], fields["!Sample_geo_accession"],
        fields["!Sample_source_name_ch1"], fields["!Sample_platform_id"]
    ):
        match = re.fullmatch(r"VD(\d+)([NV])", title)
        if not match:
            raise ValueError(f"Unexpected sample title: {title}")
        number, code = match.groups()
        rows.append({
            "gsm_accession": gsm,
            "sample_id": title,
            "subject_id": f"VD{number}",
            "state_code": code,
            "lesion_state": "nonlesional" if code == "N" else "lesional",
            "source_name": source,
            "platform": platform,
            "analysis_inclusion": "yes",
            "exclusion_reason": "",
        })
    return rows


def raw_header_and_probes(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for _ in range(5):
            next(handle)
        reader = csv.DictReader(handle, delimiter="\t")
        signal_columns = [name for name in reader.fieldnames if name.endswith(".AVG_Signal")]
        probes = []
        for row in reader:
            gene = row["TargetID"].strip()
            if gene in TARGETS:
                probes.append({
                    "gene": gene,
                    "probe_id": row["PROBE_ID"],
                    "illumina_probe_number": row["ProbeID"],
                    "mapping_status": "official_non_normalized_matrix_exact_symbol",
                    "aggregation_rule": "samplewise_median_all_exact_symbol_probes" if gene == "CASP7" else "single_probe",
                })
    return signal_columns, probes


def write_tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    root = Path(__file__).resolve().parents[1]
    raw = root / "data" / "raw" / "geo" / "GSE75819"
    out = root / "results" / "gse75819"
    series = raw / "GSE75819_series_matrix.txt.gz"
    nonnorm = raw / "GSE75819_non-normalized.txt.gz"
    archive = raw / "GSE75819_RAW.tar"
    samples = matrix_metadata(series)
    signal_columns, probes = raw_header_and_probes(nonnorm)

    states = defaultdict(set)
    for row in samples:
        states[row["subject_id"]].add(row["lesion_state"])
    probe_counts = Counter(row["gene"] for row in probes)
    expected_probe_counts = {"CASP7": 3, "ASIP": 1, "RNASET2": 1, "SESN3": 1}
    expected_signal_ids = {row["sample_id"] for row in samples}
    observed_signal_ids = {re.sub(r"\.AVG_Signal$", "", name) for name in signal_columns}

    checks = [
        ("thirty_samples", len(samples) == 30, len(samples), 30),
        ("GPL6884_only", {row["platform"] for row in samples} == {"GPL6884"}, ";".join(sorted({row["platform"] for row in samples})), "GPL6884"),
        ("fifteen_subjects", len(states) == 15, len(states), 15),
        ("complete_pairs", all(value == {"lesional", "nonlesional"} for value in states.values()), sum(value == {"lesional", "nonlesional"} for value in states.values()), 15),
        ("signal_columns_match_metadata", observed_signal_ids == expected_signal_ids, len(observed_signal_ids), 30),
        ("target_probe_counts", all(probe_counts[gene] == count for gene, count in expected_probe_counts.items()), ";".join(f"{g}={probe_counts[g]}" for g in expected_probe_counts), "CASP7=3;ASIP=1;RNASET2=1;SESN3=1"),
        ("RERE_AS1_not_measurable", probe_counts["RERE-AS1"] == 0, probe_counts["RERE-AS1"], 0),
    ]
    assertions = [{"check": name, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected} for name, passed, observed, expected in checks]
    write_tsv(out / "GSE75819_blinded_audit_assertions.tsv", assertions)
    if not all(item[1] for item in checks):
        raise RuntimeError("GSE75819 blinded audit failed; expression remains locked")

    probes.append({"gene": "RERE-AS1", "probe_id": "NA", "illumina_probe_number": "NA", "mapping_status": "not_measurable_no_exact_symbol", "aggregation_rule": "not_analyzed"})
    manifest = []
    for path, source in ((series, "NCBI_GEO_series_matrix"), (nonnorm, "NCBI_GEO_non_normalized_matrix"), (archive, "NCBI_GEO_platform_BGX_archive"), (raw / "filelist.txt", "NCBI_GEO_filelist")):
        manifest.append({"file": path.name, "source": source, "bytes": path.stat().st_size, "sha256": sha256(path)})
    write_tsv(out / "GSE75819_frozen_sample_metadata.tsv", samples)
    write_tsv(out / "GSE75819_frozen_probe_mapping.tsv", sorted(probes, key=lambda row: (TARGETS.index(row["gene"]), row["probe_id"])))
    write_tsv(out / "GSE75819_download_manifest.tsv", manifest)
    (out / "GSE75819_preprocessing_freeze.tsv").write_text(
        "parameter\tfrozen_value\n"
        "input\tGSE75819_non-normalized.txt.gz_AVG_Signal\n"
        "negative_signal_handling\tpmax_signal_1\n"
        "transformation\tlog2\n"
        "between_array_normalization\tquantile_all_30_samples\n"
        "primary_gene_aggregation\tsamplewise_median_all_3_exact_CASP7_probes\n"
        "primary_contrast\tlesional_minus_nonlesional_within_patient\n"
        "primary_test\tpaired_t_with_95CI_plus_exhaustive_sign_flip\n"
        "scale_robust_sensitivity\twithin_sample_percentile_rank_then_paired_difference\n"
        "sample_exclusions\tnone\n",
        encoding="ascii",
    )
    (out / "GSE75819_EXPRESSION_UNLOCKED.txt").write_text("PASS: metadata, probes, and preprocessing were frozen before effect analysis.\n", encoding="ascii")
    print("GSE75819 blinded audit: PASS")
    print("30 samples; 15 complete pairs; no exclusions")
    print("CASP7 exact probes: 3; frozen aggregation: samplewise median")


if __name__ == "__main__":
    main()
