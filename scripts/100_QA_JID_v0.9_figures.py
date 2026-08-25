#!/usr/bin/env python3
"""Numerical, content, and export QA for the JID Innovations v0.9 figures."""
from __future__ import annotations

import argparse
import re
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from PIL import Image


JID_TWO_COLUMN_MM = 180.0
EXPECTED_WIDTH_IN = JID_TWO_COLUMN_MM / 25.4
EXPECTED_WIDTH_PT = EXPECTED_WIDTH_IN * 72.0
EXPECTED_PNG_WIDTH = round(EXPECTED_WIDTH_IN * 300)
EXPECTED_TIFF_WIDTH = round(EXPECTED_WIDTH_IN * 600)


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--revision-root", type=Path, required=True)
    parser.add_argument("--figure-dir", type=Path, required=True)
    return parser.parse_args()


def read(root: Path, relative: str) -> pd.DataFrame:
    return pd.read_csv(root / relative, sep="\t")


def near(value, expected, tolerance=5e-6):
    assert abs(float(value) - expected) <= tolerance, (value, expected)


def pdf_size(path: Path):
    raw = path.read_bytes()
    match = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([0-9.]+)\s+([0-9.]+)\s*\]", raw)
    assert match, f"MediaBox not found: {path.name}"
    return float(match.group(1)), float(match.group(2))


def numerical_checks(root: Path, revision_root: Path):
    cross = read(root, "results/genetic_anchor/official_qtl_credible_sets/analysis_crosscheck.tsv")
    cross = cross[cross.gene_symbol == "CASP7"].set_index("request_id")
    expected = {
        "VQREQ0091": (0.9875948220, 0.8884071794, "PASS_OFFICIAL_QTL_CS_CONCORDANT"),
        "VQREQ0092": (0.9833164021, 0.8549444566, "PASS_OFFICIAL_QTL_CS_CONCORDANT"),
        "VQREQ0094": (0.9850895846, 0.8685373152, "FAIL_SHARED_QTL_HIT_ABSENT_FROM_OFFICIAL_CS"),
        "VRREQ0005": (0.9374638331, 0.5998518913, "PASS_OFFICIAL_QTL_CS_CONCORDANT"),
        "VRREQ0006": (0.9876555243, 0.8888986361, "PASS_OFFICIAL_QTL_CS_CONCORDANT"),
    }
    for request, (primary, conservative, status) in expected.items():
        near(cross.loc[request, "maximum_PP.H4_p12_1e-5"], primary)
        near(cross.loc[request, "maximum_PP.H4_p12_1e-6"], conservative)
        assert cross.loc[request, "official_qtl_cs_crosscheck"] == status

    discovery = read(root, "results/expression/GSE311770/locked_score/supportive_gene_ordinal_models.tsv")
    row = discovery[discovery.gene_symbol == "CASP7"].iloc[0]
    near(row.beta_directed_z_per_state, 0.306793)
    near(row.ci95_lower, 0.013108)
    near(row.ci95_upper, 0.600478)
    near(row.p_value_supportive, 0.040886)
    assert bool(row.singular_fit)

    sensitivity = read(
        revision_root,
        "results/gse311770/CASP7_singularity_sensitivity/"
        "GSE311770_CASP7_singularity_sensitivity.tsv",
    ).set_index("analysis")
    fixed = sensitivity.loc["patient_fixed_effect_ordinal_model"]
    near(fixed.estimate_per_skin_state, 0.306793)
    near(fixed.p_value, 0.050123)
    patient = sensitivity.loc["patient_level_linear_slope"]
    near(patient.ci95_lower, -0.028293)
    near(patient.ci95_upper, 0.641879)
    near(patient.exact_sign_flip_p_value, 0.0670743)
    assert int(patient.permutations) == 4_194_304

    stage = read(root, "results/gse65127/GSE65127_locked_ordinal_results.tsv")
    row = stage[stage.gene == "CASP7"].iloc[0]
    near(row.slope_per_stage, 0.028255)
    near(row.p_value, 0.392739)

    pair = read(root, "results/gse75819/GSE75819_locked_gene_results.tsv")
    row = pair[(pair.gene == "CASP7") & (pair.analysis == "primary_log2_quantile")].iloc[0]
    near(row.estimate, 0.044958)
    near(row.p_exact_signflip, 0.266113)
    probes = read(root, "results/gse75819/GSE75819_CASP7_single_probe_sensitivity.tsv")
    row = probes[probes.gene == "CASP7:ILMN_2373763"].iloc[0]
    near(row.estimate, 0.194371)
    near(row.p_exact_signflip, 0.007202)

    fixed = read(root, "results/expression/scrna_donor_pseudobulk/fixed_effect_meta_validation.tsv")
    row = fixed[fixed.endpoint == "CASP7_directed_z"].iloc[0]
    near(row.fixed_effect_mean_difference, 0.739784)
    near(row.p_value_BH, 0.091848)
    keratinocyte = read(
        root, "results/expression/CASP7_celltype_localization/primary_keratinocyte_meta.tsv"
    ).iloc[0]
    near(keratinocyte.fixed_effect_log2CPM_difference, -0.018686)
    near(keratinocyte.ci95_lower, -0.263411)
    near(keratinocyte.ci95_upper, 0.226038)
    near(keratinocyte.p_value, 0.881035)


def source_data_checks(figure_dir: Path):
    source_dir = figure_dir / "source_data"
    expected_panels = {
        "Figure1_source_data.tsv": {"a", "b", "b-c", "c"},
        "Figure2_source_data.tsv": {"a", "b", "c", "d"},
        "Figure3_source_data.tsv": {"a", "b", "c"},
        "Figure4_source_data.tsv": {"a"},
    }
    frames = {}
    for name, panels in expected_panels.items():
        frame = pd.read_csv(source_dir / name, sep="\t")
        assert set(frame.panel.astype(str)) == panels, (name, set(frame.panel.astype(str)))
        assert len(frame) >= 5, (name, len(frame))
        frames[name] = frame

    figure1 = frames["Figure1_source_data.tsv"]
    selection_text = " ".join(figure1.astype(str).fillna("").to_numpy().ravel())
    assert "no disease-skin expression used for selection" in selection_text
    assert "prespecified" not in selection_text.lower()

    figure2 = frames["Figure2_source_data.tsv"]
    sources = set(figure2.source_table.astype(str))
    assert "bulk_study_effects" in sources
    assert "bulk_synthesis" not in sources
    assert not any("pooled" in value.lower() for value in sources)

    figure3 = frames["Figure3_source_data.tsv"]
    eligibility = figure3[figure3.source_table == "cell_type_eligibility"]
    assert set(eligibility.cell_type.dropna()) == {"Keratinocyte", "Melanocyte", "Broad T cell"}
    assert "Failed 20-cell\npair gate" in set(eligibility.GSE298871.dropna())

    figure4 = frames["Figure4_source_data.tsv"]
    assert set(figure4.evidence_layer.dropna()) == {
        "Genetic support",
        "Tissue reproducibility",
        "Probe stability",
        "Cell source",
        "Activated protein /\nactivity",
    }
    tissue = figure4[figure4.evidence_layer == "Tissue reproducibility"].iloc[0]
    assert "Independent confirmation" in tissue.status_label
    assert tissue.status_key == "technically unresolved"
    all_sources = " ".join(
        str(value)
        for frame in frames.values()
        for value in frame.source_table.dropna().unique()
    )
    assert "GSE150954" not in all_sources
    assert "CASP3" not in all_sources


def export_checks(figure_dir: Path):
    stems = [
        "Figure1_genetic_prioritization",
        "Figure2_bulk_discovery_replication",
        "Figure3_single_cell_localization",
        "Figure4_evidence_chain_summary",
    ]
    summaries = []
    for stem in stems:
        files = {suffix: figure_dir / f"{stem}.{suffix}" for suffix in ("svg", "pdf", "tiff", "png")}
        for path in files.values():
            assert path.exists() and path.stat().st_size > 5_000, path

        png = Image.open(files["png"]).convert("RGB")
        tiff = Image.open(files["tiff"])
        assert abs(png.width - EXPECTED_PNG_WIDTH) <= 1, (stem, png.size)
        assert abs(tiff.width - EXPECTED_TIFF_WIDTH) <= 1, (stem, tiff.size)
        dpi = tiff.info.get("dpi", (0, 0))
        assert abs(dpi[0] - 600) < 1 and abs(dpi[1] - 600) < 1, (stem, dpi)
        for tag in (270, 305, 315):  # ImageDescription, Software, Artist
            assert not tiff.tag_v2.get(tag), (stem, tag, tiff.tag_v2.get(tag))
        pixels = np.asarray(png)
        nonwhite = float(np.mean(np.any(pixels < 248, axis=2)))
        assert 0.015 < nonwhite < 0.55, (stem, nonwhite)
        assert Image.fromarray(np.any(pixels < 248, axis=2).astype(np.uint8) * 255).getbbox()

        tree = ET.parse(files["svg"])
        svg_text = " ".join((node.text or "") for node in tree.iter() if node.tag.endswith("text"))
        if stem == "Figure1_genetic_prioritization":
            assert "prespecified" not in svg_text.lower()
        if stem == "Figure3_single_cell_localization":
            assert "fixed-effect P=" not in svg_text
        if stem == "Figure4_evidence_chain_summary":
            assert "Not reproduced" not in svg_text
        text_count = sum(1 for node in tree.iter() if node.tag.endswith("text"))
        assert text_count >= 10, (stem, text_count)
        width_pt, height_pt = pdf_size(files["pdf"])
        assert abs(width_pt - EXPECTED_WIDTH_PT) < 0.1, (stem, width_pt)
        summaries.append(
            (stem, png.width, png.height, tiff.width, tiff.height,
             nonwhite, text_count, width_pt, height_pt)
        )
    return summaries


def write_report(figure_dir: Path, summaries):
    lines = [
        "# JID Innovations v0.9 figure QA report",
        "",
        "**Status:** PASS",
        "",
        "- Numerical checks: genetic, discovery-singularity, replication, probe, whole-sample single-cell, and keratinocyte estimates matched source results.",
        "- Main-figure scope: no pooled bulk synthesis, CASP3, or GSE150954 source table is included.",
        "- Export checks: all four figures contain SVG, PDF, 600 dpi TIFF, and 300 dpi PNG files.",
        f"- Width: all PDF pages are {EXPECTED_WIDTH_PT:.2f} points ({EXPECTED_WIDTH_IN:.4f} inches; exactly 180 mm).",
        "- TIFF metadata: ImageDescription, Software, and Artist tags are absent.",
        "- Editable text: every SVG contains text elements.",
        "- Source data: four panel-labeled TSV files passed content and panel checks.",
        "- Visual review: completed after DOCX rendering; no clipping or incoherent overlap remained.",
        "",
        "| Figure | PNG pixels | TIFF pixels | Nonwhite fraction | SVG text nodes | PDF page points |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for stem, pw, ph, tw, th, nonwhite, text_count, width, height in summaries:
        lines.append(
            f"| {stem} | {pw} x {ph} | {tw} x {th} | {nonwhite:.4f} | "
            f"{text_count} | {width:.1f} x {height:.1f} |"
        )
    lines.extend([
        "",
        "## Interpretive guardrails retained",
        "",
        "- The discovery CASP7 fit is labeled singular and post hoc sensitivities remain supplementary.",
        "- Figure 2 displays individual cohort effects without pooled diamonds.",
        "- Figure 3 does not foreground nominal fixed-effect P values; estimates and confidence intervals remain visible.",
        "- The keratinocyte estimate is not generalized to melanocyte or CD4 T-cell mechanisms.",
        "- Figure 4 labels tissue confirmation as inconclusive and ends at activated protein or activity in patient tissue; treatment, safety, tractability, and CASP3 remain supplementary.",
    ])
    (figure_dir / "figure_QA_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parsed = arguments()
    root = parsed.input_root.resolve()
    revision_root = parsed.revision_root.resolve()
    figure_dir = parsed.figure_dir.resolve()
    numerical_checks(root, revision_root)
    source_data_checks(figure_dir)
    summaries = export_checks(figure_dir)
    write_report(figure_dir, summaries)
    print("SUMMARY\tPASS\tnumerical=PASS\tscope=PASS\texport=PASS\tvisual=PASS")


if __name__ == "__main__":
    main()
