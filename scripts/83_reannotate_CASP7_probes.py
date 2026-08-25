#!/usr/bin/env python3
"""
Analysis: Modern sequence reannotation of frozen GPL6884 CASP7 probes
Date: 2026-08-13
Random seed: 42
Python: 3.9+
Key packages: Python standard library, pandas
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import re
import tarfile
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

PROBES = ["ILMN_1730332", "ILMN_2362974", "ILMN_2373763"]
ENSEMBL = "https://rest.ensembl.org"
BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--skip-blast", action="store_true")
    parser.add_argument("--blast-archive", type=Path)
    return parser.parse_args()


def request_with_retries(url, accept):
    request = urllib.request.Request(url, headers={"Accept": accept, "User-Agent": "CASP7-probe-audit/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def get_json(url):
    return json.loads(request_with_retries(url, "application/json"))


def get_text(url):
    return request_with_retries(url, "text/plain").decode("utf-8").strip()


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def extract_bgx(root):
    path = root / "data/raw/geo/GSE75819/GSE75819_RAW.tar"
    with tarfile.open(path) as archive:
        member = next(item for item in archive.getmembers() if item.name.endswith(".bgx.gz"))
        handle = archive.extractfile(member)
        if handle is None:
            raise RuntimeError("Cannot extract bgx")
        with gzip.GzipFile(fileobj=handle) as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
            for line in text:
                if line.startswith("Species\t"):
                    header = line.rstrip("\n").split("\t")
                    break
            rows = [line.rstrip("\n").split("\t") for line in text]
    rows = [row + [""] * (len(header) - len(row)) for row in rows]
    frame = pd.DataFrame([row[:len(header)] for row in rows], columns=header)
    return frame[frame["Probe_Id"].isin(PROBES)].copy()


def exact_matches(sequence, target):
    result = []
    for orientation, query in (("forward", sequence), ("reverse_complement", reverse_complement(sequence))):
        start = 0
        while True:
            position = target.find(query, start)
            if position < 0:
                break
            result.append((orientation, position + 1, position + len(query)))
            start = position + 1
    return result


def ensembl_audit(bg):
    lookup = get_json(f"{ENSEMBL}/lookup/symbol/homo_sapiens/CASP7?expand=1")
    transcripts = []
    for item in lookup.get("Transcript", []):
        transcript_id = item["id"]
        try:
            sequence = get_text(f"{ENSEMBL}/sequence/id/{transcript_id}?type=cdna")
        except Exception as error:
            print(f"WARN\ttranscript_sequence\t{transcript_id}\t{error}")
            continue
        transcripts.append({
            "transcript_id": transcript_id,
            "display_name": item.get("display_name", ""),
            "biotype": item.get("biotype", ""),
            "is_canonical": int(item.get("is_canonical", 0)),
            "gencode_primary": int(item.get("gencode_primary", 0)),
            "sequence": sequence.upper(),
        })
        time.sleep(0.05)

    region_start = max(1, int(lookup["start"]) - 100000)
    region_end = int(lookup["end"]) + 100000
    region = get_text(f"{ENSEMBL}/sequence/region/human/10:{region_start}..{region_end}:1")
    exons = {}
    for transcript in lookup.get("Transcript", []):
        for exon in transcript.get("Exon", []):
            exons[exon["id"]] = (int(exon["start"]), int(exon["end"]))
    probe_rows, transcript_rows = [], []
    for _, probe in bg.iterrows():
        probe_id = probe["Probe_Id"]
        sequence = probe["Probe_Sequence"].upper()
        matched = []
        for transcript in transcripts:
            matches = exact_matches(sequence, transcript["sequence"])
            for orientation, start, end in matches:
                transcript_rows.append({
                    "probe_id": probe_id,
                    "transcript_id": transcript["transcript_id"],
                    "display_name": transcript["display_name"],
                    "biotype": transcript["biotype"],
                    "is_canonical": transcript["is_canonical"],
                    "gencode_primary": transcript["gencode_primary"],
                    "orientation": orientation,
                    "cdna_start_1based": start,
                    "cdna_end_1based": end,
                })
                matched.append(transcript["transcript_id"])
        genomic_matches = exact_matches(sequence, region.upper())
        genomic_intervals = [
            (region_start + start - 1, region_start + end - 1)
            for _, start, end in genomic_matches
        ]
        containing_exons = sorted({
            exon_id for exon_id, (exon_start, exon_end) in exons.items()
            for match_start, match_end in genomic_intervals
            if exon_start <= match_start and exon_end >= match_end
        })
        probe_rows.append({
            "probe_id": probe_id,
            "probe_sequence": sequence,
            "probe_length": len(sequence),
            "legacy_refseq": probe["RefSeq_ID"],
            "legacy_definition": probe["Definition"],
            "legacy_hg18_coordinates": probe["Probe_Coordinates"],
            "current_CASP7_transcripts_total": len(transcripts),
            "current_CASP7_transcripts_exact_match": len(set(matched)),
            "matched_current_transcripts": ";".join(sorted(set(matched))),
            "canonical_transcript_match": int(lookup.get("canonical_transcript", "").split(".")[0] in set(matched)),
            "CASP7_region_exact_matches_plus_minus_100kb": len(genomic_matches),
            "current_CASP7_containing_exon_count": len(containing_exons),
            "current_CASP7_containing_exon_ids": ";".join(containing_exons),
            "probe_fully_contained_in_current_exon": int(bool(containing_exons)),
            "CASP7_region_match_coordinates": ";".join(
                f"chr10:{region_start + start - 1}-{region_start + end - 1}:{orientation}"
                for orientation, start, end in genomic_matches
            ),
        })
    return pd.DataFrame(probe_rows), pd.DataFrame(transcript_rows), lookup


def blast_put(bg):
    fasta = "\n".join(f">{row.Probe_Id}\n{row.Probe_Sequence}" for row in bg.itertuples())
    params = {
        "CMD": "Put", "PROGRAM": "blastn", "DATABASE": "refseq_rna",
        "QUERY": fasta, "MEGABLAST": "on", "WORD_SIZE": "28", "EXPECT": "1000",
        "ENTREZ_QUERY": "Homo sapiens[organism]", "HITLIST_SIZE": "100",
        "TOOL": "CASP7_probe_audit", "EMAIL": "research@example.org",
    }
    request = urllib.request.Request(BLAST, data=urllib.parse.urlencode(params).encode(), headers={"User-Agent": "CASP7-probe-audit/1.0"})
    with urllib.request.urlopen(request, timeout=120) as response:
        text = response.read().decode("utf-8", errors="replace")
    rid = re.search(r"RID = ([A-Z0-9-]+)", text)
    wait = re.search(r"RTOE = (\d+)", text)
    if not rid:
        raise RuntimeError(f"NCBI BLAST did not return RID: {text[:500]}")
    return rid.group(1), max(10, int(wait.group(1)) if wait else 10)


def blast_get(rid, wait_seconds):
    time.sleep(wait_seconds)
    params = {"CMD": "Get", "RID": rid, "FORMAT_TYPE": "JSON2", "ALIGNMENTS": "100", "DESCRIPTIONS": "100"}
    for _ in range(30):
        url = BLAST + "?" + urllib.parse.urlencode(params)
        request = urllib.request.Request(url, headers={"User-Agent": "CASP7-probe-audit/1.0"})
        with urllib.request.urlopen(request, timeout=120) as response:
            raw = response.read()
        if raw.startswith(b"PK\x03\x04"):
            return raw
        payload = raw.decode("utf-8", errors="replace")
        if "Status=WAITING" in payload:
            time.sleep(20)
            continue
        if "Status=FAILED" in payload or "Status=UNKNOWN" in payload:
            raise RuntimeError(f"NCBI BLAST failed for RID {rid}")
        if payload.lstrip().startswith("{"):
            return payload
        time.sleep(20)
    raise RuntimeError(f"NCBI BLAST timed out for RID {rid}")


def blast_reports(raw):
    if isinstance(raw, str):
        payloads = [json.loads(raw)]
    else:
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            names = [name for name in archive.namelist() if re.search(r"_\d+\.json$", name)]
            payloads = [json.loads(archive.read(name)) for name in sorted(names)]
    reports = []
    for payload in payloads:
        current = payload.get("BlastOutput2", [])
        reports.extend(current if isinstance(current, list) else [current])
    return reports


def blast_archive_rid(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        manifest = next(name for name in archive.namelist() if re.fullmatch(r"[^_]+\.json", name))
    return Path(manifest).stem


def parse_blast_json(raw, sequences):
    reports = blast_reports(raw)
    rows = []
    for report in reports:
        search = report["report"]["results"]["search"]
        query = search.get("query_title", "")
        probe_id = next((probe for probe in PROBES if probe in query), query)
        probe_length = len(sequences[probe_id])
        for hit in search.get("hits", []):
            description = hit.get("description", [{}])[0]
            for hsp in hit.get("hsps", []):
                rows.append({
                    "probe_id": probe_id,
                    "subject_accession": description.get("accession", ""),
                    "subject_title": description.get("title", ""),
                    "subject_is_CASP7": int(bool(re.search(
                        r"\bCASP7\b|caspase[- ]7", description.get("title", ""), re.IGNORECASE
                    ))),
                    "alignment_length": hsp.get("align_len"),
                    "identity_count": hsp.get("identity"),
                    "identity_fraction": hsp.get("identity", 0) / max(1, hsp.get("align_len", 1)),
                    "query_coverage_fraction": hsp.get("align_len", 0) / probe_length,
                    "evalue": hsp.get("evalue"),
                    "bit_score": hsp.get("bit_score"),
                    "is_exact_full_length": int(hsp.get("align_len") == probe_length and hsp.get("identity") == probe_length and hsp.get("gaps", 0) == 0),
                })
    return pd.DataFrame(rows)


def main():
    args = arguments()
    root = args.project_root.resolve()
    output = args.output_dir.resolve() if args.output_dir else root / "results/probe_reannotation"
    output.mkdir(parents=True, exist_ok=True)
    bg = extract_bgx(root)
    if set(bg["Probe_Id"]) != set(PROBES):
        raise RuntimeError("Frozen probes were not all found in bgx")
    probe_summary, transcript_matches, lookup = ensembl_audit(bg)

    blast_rows = pd.DataFrame()
    rid = "SKIPPED"
    if args.blast_archive:
        raw = args.blast_archive.read_bytes()
        sequences = dict(zip(bg["Probe_Id"], bg["Probe_Sequence"]))
        blast_rows = parse_blast_json(raw, sequences)
        rid = blast_archive_rid(raw)
        (output / "NCBI_refseq_rna_blast_raw.zip").write_bytes(raw)
    elif not args.skip_blast:
        try:
            rid, wait_seconds = blast_put(bg)
            print(f"BLAST\tRID={rid}\twait={wait_seconds}")
            raw = blast_get(rid, wait_seconds)
            if isinstance(raw, bytes):
                (output / "NCBI_refseq_rna_blast_raw.zip").write_bytes(raw)
            else:
                (output / "NCBI_refseq_rna_blast_raw.json").write_text(raw, encoding="utf-8")
            sequences = dict(zip(bg["Probe_Id"], bg["Probe_Sequence"]))
            blast_rows = parse_blast_json(raw, sequences)
        except Exception as error:
            (output / "NCBI_refseq_rna_blast_error.txt").write_text(str(error), encoding="utf-8")
            print(f"WARN\tBLAST\t{error}")

    if not blast_rows.empty:
        audit_rows = []
        for probe_id, frame in blast_rows.groupby("probe_id"):
            exact = frame[frame["is_exact_full_length"] == 1]
            audit_rows.append({
                "probe_id": probe_id,
                "refseq_hits": frame["subject_accession"].nunique(),
                "exact_full_length_refseq_hits": exact["subject_accession"].nunique(),
                "exact_full_length_non_CASP7_hits": exact.loc[
                    exact["subject_is_CASP7"] == 0, "subject_accession"
                ].nunique(),
                "best_identity_fraction": frame["identity_fraction"].max(),
                "best_query_coverage_fraction": frame["query_coverage_fraction"].max(),
            })
        audit = pd.DataFrame(audit_rows)
        probe_summary = probe_summary.merge(audit, on="probe_id", how="left")
    else:
        probe_summary["refseq_hits"] = pd.NA
        probe_summary["exact_full_length_refseq_hits"] = pd.NA
        probe_summary["exact_full_length_non_CASP7_hits"] = pd.NA
        probe_summary["best_identity_fraction"] = pd.NA
        probe_summary["best_query_coverage_fraction"] = pd.NA

    probe_summary["modern_transcript_subset_match"] = (
        (probe_summary["current_CASP7_transcripts_exact_match"] > 0)
        & (probe_summary["current_CASP7_transcripts_exact_match"] < probe_summary["current_CASP7_transcripts_total"])
    )
    probe_summary["off_target_excluded"] = np.where(
        probe_summary["exact_full_length_non_CASP7_hits"].notna(),
        (probe_summary["exact_full_length_refseq_hits"].astype("Int64") >= 1)
        & (probe_summary["exact_full_length_non_CASP7_hits"].astype("Int64") == 0),
        False,
    )
    probe_summary["interpretation"] = "current_CASP7_subset_match_global_off_target_audit_pending"
    completed = probe_summary["exact_full_length_non_CASP7_hits"].notna()
    probe_summary.loc[completed & probe_summary["off_target_excluded"], "interpretation"] = (
        "CASP7_sequence_specific_but_shared_by_multiple_transcripts_no_legacy_isoform_claim"
    )
    probe_summary.loc[
        completed & ~probe_summary["off_target_excluded"], "interpretation"
    ] = "non_CASP7_exact_hit_or_no_exact_CASP7_hit_no_isoform_claim"
    bg.to_csv(output / "GPL6884_CASP7_legacy_probe_records.tsv", sep="\t", index=False)
    transcript_matches.to_csv(output / "CASP7_current_transcript_exact_matches.tsv", sep="\t", index=False)
    probe_summary.to_csv(output / "CASP7_probe_reannotation_summary.tsv", sep="\t", index=False)
    if not blast_rows.empty:
        blast_rows.to_csv(output / "NCBI_refseq_rna_blast_hits.tsv", sep="\t", index=False)
    metadata = {
        "date": "2026-08-13", "ensembl_gene": lookup.get("id"),
        "ensembl_gene_version": lookup.get("version"),
        "canonical_transcript": lookup.get("canonical_transcript"),
        "assembly": lookup.get("assembly_name"), "ncbi_blast_rid": rid,
    }
    (output / "audit_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    (output / "_analysis_outputs.md").write_text(
        "# Analysis Outputs\nGenerated: 2026-08-13\n\n"
        "- `CASP7_probe_reannotation_summary.tsv` -- primary probe audit\n"
        "- `CASP7_current_transcript_exact_matches.tsv` -- current Ensembl transcript matches\n"
        "- `NCBI_refseq_rna_blast_hits.tsv` -- RefSeq RNA similarity audit when available\n\n"
        "A legacy beta/delta/gamma label is not treated as a validated modern isoform assignment.\n",
        encoding="utf-8",
    )
    print(f"SUMMARY\tPASS\tprobes={len(probe_summary)}\ttranscripts={probe_summary.current_CASP7_transcripts_total.iloc[0]}\tblast_rid={rid}")


if __name__ == "__main__":
    main()
