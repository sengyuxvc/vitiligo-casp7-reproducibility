#!/usr/bin/env python3
"""Verify the structure and portability of the public release."""
from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path


REQUIRED = (
    "README.md",
    "LICENSE",
    "CITATION.cff",
    "Makefile",
    "MANIFEST.sha256",
    "environment/requirements.txt",
    "scripts/97_plot_JID_v0.9_figures.py",
    "scripts/build_manifest.py",
    "scripts/100_QA_JID_v0.9_figures.py",
    "scripts/101_build_JID_v0.9_supplementary_genetic_audit.py",
    "results/genetic_anchor/official_qtl_credible_sets/analysis_crosscheck.tsv",
    "results/expression/GSE311770/locked_score/sample_level_locked_scores.tsv",
    "results/expression/scrna_donor_pseudobulk/fixed_effect_meta_validation.tsv",
    "results/expression/CASP7_celltype_localization/primary_keratinocyte_meta.tsv",
    "results/gse65127/GSE65127_locked_target_expression.tsv",
    "results/gse75819/GSE75819_locked_target_expression.tsv",
    "supplementary/JID_Supplementary_Data_S1_genetic_audit_v0.9.tsv",
)

TEXT_SUFFIXES = {".cff", ".csv", ".json", ".md", ".py", ".R", ".sh", ".tsv", ".txt", ".yml", ".yaml"}
PORTABILITY_PATTERNS = {
    "macOS user path": re.compile("/" + r"Users/[^/\s]+/"),
    "external-volume path": re.compile("/" + r"Volumes/[^/\s]+/"),
    "Windows user path": re.compile(r"[A-Za-z]:\\\\Users\\\\[^\\\s]+\\\\"),
    "credential assignment": re.compile(r"(?i)(api[_-]?key|access[_-]?token|secret)\s*[:=]\s*['\"][^'\"]+"),
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?", default=Path.cwd())
    args = parser.parse_args()
    root = args.root.resolve()

    missing = [item for item in REQUIRED if not (root / item).is_file()]
    if missing:
        raise SystemExit(f"Missing required files: {missing}")

    hits: list[str] = []
    for path in root.rglob("*"):
        if not path.is_file() or path.suffix not in TEXT_SUFFIXES:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for label, pattern in PORTABILITY_PATTERNS.items():
            if pattern.search(text):
                hits.append(f"{path.relative_to(root)}: {label}")
    if hits:
        raise SystemExit("Release portability scan failed:\n" + "\n".join(hits))

    manifest_failures: list[str] = []
    for line in (root / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        path = root / relative
        if not path.is_file():
            manifest_failures.append(f"missing: {relative}")
            continue
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            manifest_failures.append(f"hash mismatch: {relative}")
    if manifest_failures:
        raise SystemExit("Manifest verification failed:\n" + "\n".join(manifest_failures))

    print(f"PASS: {len(REQUIRED)} required files present; portability and manifest checks clean")


if __name__ == "__main__":
    main()
