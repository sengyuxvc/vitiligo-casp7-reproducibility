#!/usr/bin/env python3
"""Build the four integrated JID Innovations figures from frozen result tables."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon
import numpy as np
import pandas as pd


COLORS = {
    "text": "#20262E",
    "muted": "#68717C",
    "grid": "#D9DEE4",
    "neutral": "#9AA3AD",
    "nonlesional": "#7A8794",
    "perilesional": "#D39B3A",
    "lesional": "#B64A4A",
    "CASP7": "#167D78",
    "CASP3": "#C17A2A",
    "discovery": "#4C78A8",
    "replication": "#596B7A",
    "supported": "#327A4C",
    "partially supported": "#D29B2E",
    "not supported": "#B64A4A",
    "not tested": "#858E98",
    "technically unresolved": "#64748B",
    "flag": "#B64A4A",
}

JID_TWO_COLUMN_MM = 180.0
FIGURE_WIDTH_IN = JID_TWO_COLUMN_MM / 25.4
LEGACY_WIDTH_IN = 7.20


def figure_size(legacy_height: float) -> tuple[float, float]:
    """Preserve the approved panel geometry at the journal's exact width."""
    return FIGURE_WIDTH_IN, legacy_height * FIGURE_WIDTH_IN / LEGACY_WIDTH_IN

STATE_LABELS = {
    "patient_healthy_nonlesional": "Nonlesional",
    "nonlesional": "Nonlesional",
    "NLST": "Nonlesional",
    "perilesional": "Perilesional",
    "PLST": "Perilesional",
    "lesional": "Lesional",
    "LST": "Lesional",
}


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    return parser.parse_args()


def style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.labelsize": 7,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.3,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def read(root: Path, relative: str) -> pd.DataFrame:
    return pd.read_csv(root / relative, sep="\t")


def panel_label(ax, label, x=-0.14, y=1.08):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="top", ha="left", color=COLORS["text"])


def clean_axes(ax, grid_axis=None):
    ax.tick_params(width=0.7, length=3, color=COLORS["muted"])
    if grid_axis:
        ax.grid(axis=grid_axis, color=COLORS["grid"], lw=0.55, zorder=0)


def export_figure(fig, output: Path, stem: str):
    prefix = output / stem
    fig.savefig(prefix.with_suffix(".svg"))
    fig.savefig(prefix.with_suffix(".pdf"))
    fig.savefig(prefix.with_suffix(".tiff"), dpi=600,
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(prefix.with_suffix(".png"), dpi=300)
    plt.close(fig)


def source_export(frames, output: Path, name: str):
    normalized = []
    for panel, source_name, frame in frames:
        item = frame.copy()
        item.insert(0, "source_table", source_name)
        item.insert(0, "panel", panel)
        normalized.append(item)
    pd.concat(normalized, ignore_index=True, sort=False).to_csv(
        output / "source_data" / name, sep="\t", index=False, na_rep="NA"
    )


def diamond(ax, center, low, high, y, color, height=0.16):
    ax.add_patch(Polygon([[low, y], [center, y + height], [high, y], [center, y - height]],
                         closed=True, facecolor=color, edgecolor=color, lw=0.7, zorder=4))


def hedges_correction(n):
    return math.exp(math.lgamma((n - 1) / 2) - 0.5 * math.log((n - 1) / 2)
                    - math.lgamma((n - 2) / 2))


def figure1(root: Path, output: Path):
    tier1 = read(root, "results/genetic_anchor/official_qtl_credible_sets/tier1_freeze_candidates.tsv")
    abf = read(root, "results/genetic_anchor/primary_qtl_batch/coloc_abf_screening_candidates.tsv")
    cross = read(root, "results/genetic_anchor/official_qtl_credible_sets/analysis_crosscheck.tsv")
    rep = read(root, "results/genetic_anchor/replication_qtl_batch/trigger_gene_replication_summary.tsv")

    casp_abf = abf[abf.gene_id == "ENSG00000165806"].copy()
    casp_cross = cross[cross.gene_symbol == "CASP7"].copy()
    casp_rep = rep[rep.gene_symbol == "CASP7"].copy()

    fig = plt.figure(figsize=figure_size(5.55))
    grid = fig.add_gridspec(2, 2, height_ratios=[0.76, 1.24], hspace=0.48, wspace=0.47)
    ax_a = fig.add_subplot(grid[0, :])
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[1, 1])

    ax_a.set_axis_off()
    boxes = [
        (0.02, 0.28, 0.23, 0.44, "36 specified\nnon-MHC GWAS regions", COLORS["neutral"]),
        (0.38, 0.28, 0.23, 0.44, "5 direction-resolved\nTier-1 genes", COLORS["discovery"]),
        (0.74, 0.28, 0.23, 0.44, "CASP7 selected for\ncross-layer follow-up", COLORS["CASP7"]),
    ]
    for x, y, w, h, text, color in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.012",
                               facecolor=mpl.colors.to_rgba(color, 0.12), edgecolor=color, lw=1.0)
        ax_a.add_patch(patch)
        ax_a.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                  fontsize=8, fontweight="bold", color=COLORS["text"])
    for left, right in ((0.25, 0.38), (0.61, 0.74)):
        ax_a.annotate("", xy=(right - 0.012, 0.50), xytext=(left + 0.012, 0.50),
                      arrowprops={"arrowstyle": "-|>", "lw": 1.0, "color": COLORS["muted"]})
    genes = ", ".join(tier1.gene_symbol.tolist())
    ax_a.text(0.495, 0.13, genes, ha="center", va="center", fontsize=6.5, color=COLORS["muted"])
    ax_a.text(0.855, 0.13, "higher risk-associated expression", ha="center", va="center",
              fontsize=6.5, color=COLORS["CASP7"])
    ax_a.text(0.495, 0.00, "No disease-skin expression value was used for candidate selection",
              ha="center", va="center", fontsize=6.4, fontweight="bold", color=COLORS["flag"])
    panel_label(ax_a, "a", x=-0.01, y=1.02)

    labels = ["GTEx non-sun skin", "GTEx sun skin", "BLUEPRINT CD4 T cell"]
    reqs = ["VQREQ0091", "VQREQ0092", "VQREQ0094"]
    y = np.arange(3)[::-1]
    primary = casp_cross.set_index("request_id").loc[reqs]
    single = casp_abf.set_index("request_id").loc[reqs]
    for yi, req in zip(y, reqs):
        ax_b.plot([primary.loc[req, "maximum_PP.H4_p12_1e-6"], primary.loc[req, "maximum_PP.H4_p12_1e-5"]],
                  [yi, yi], color=COLORS["grid"], lw=2, zorder=1)
    ax_b.scatter(single["PP.H4"], y + 0.13, marker="o", s=27, facecolor="white",
                 edgecolor=COLORS["discovery"], lw=1, label="Single-signal, primary prior", zorder=3)
    ax_b.scatter(primary["maximum_PP.H4_p12_1e-5"], y, marker="o", s=30,
                 color=COLORS["CASP7"], label="Multi-signal, primary prior", zorder=3)
    ax_b.scatter(primary["maximum_PP.H4_p12_1e-6"], y - 0.13, marker="D", s=24,
                 color=COLORS["perilesional"], label="Multi-signal, conservative prior", zorder=3)
    ax_b.axvline(0.8, color=COLORS["muted"], ls="--", lw=0.8)
    ax_b.set_xlim(0.78, 1.005)
    ax_b.set_yticks(y, labels)
    ax_b.set_xlabel("Posterior probability of a shared signal (PP.H4)")
    ax_b.set_title("Primary colocalization supports CASP7", loc="left", fontweight="bold")
    clean_axes(ax_b, "x")
    ax_b.text(0.995, y[0] + 0.26, "official set: pass", ha="right", fontsize=5.8, color=COLORS["supported"])
    ax_b.text(0.995, y[1] + 0.26, "official set: pass", ha="right", fontsize=5.8, color=COLORS["supported"])
    ax_b.text(0.995, y[2] + 0.26, "shared lead absent", ha="right", fontsize=5.8, color=COLORS["flag"])
    panel_label(ax_b, "b")

    reqs = ["VRREQ0006", "VRREQ0005"]
    labels = ["TwinsUK skin", "Schmiedel CD4 T cell"]
    y = np.arange(2)[::-1]
    independent = casp_cross.set_index("request_id").loc[reqs]
    rep_abf = casp_rep.set_index("request_id").loc[reqs]
    ax_c.scatter(rep_abf["PP.H4_p12_1e-5"], y + 0.13, marker="o", s=27, facecolor="white",
                 edgecolor=COLORS["replication"], lw=1, label="Single-signal, primary prior")
    ax_c.scatter(independent["maximum_PP.H4_p12_1e-5"], y, marker="o", s=30,
                 color=COLORS["CASP7"], label="Multi-signal, primary prior")
    ax_c.scatter(independent["maximum_PP.H4_p12_1e-6"], y - 0.13, marker="D", s=24,
                 color=COLORS["perilesional"], label="Multi-signal, conservative prior")
    ax_c.axvline(0.8, color=COLORS["muted"], ls="--", lw=0.8)
    ax_c.set_xlim(0.45, 1.01)
    ax_c.set_yticks(y, labels)
    ax_c.set_xlabel("Posterior probability of a shared signal (PP.H4)")
    ax_c.set_title("Independent QTL support is concordant", loc="left", fontweight="bold")
    clean_axes(ax_c, "x")
    panel_label(ax_c, "c")

    handles = [
        Line2D([0], [0], marker="o", color=COLORS["discovery"], markerfacecolor="white", lw=0,
               label="Single-signal, primary prior", markersize=5),
        Line2D([0], [0], marker="o", color=COLORS["CASP7"], lw=0,
               label="Multi-signal, primary prior", markersize=5),
        Line2D([0], [0], marker="D", color=COLORS["perilesional"], lw=0,
               label="Multi-signal, conservative prior", markersize=4.5),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.51, 0.015), ncol=3,
               columnspacing=1.4, handletextpad=0.45)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.96, bottom=0.15)
    export_figure(fig, output, "Figure1_genetic_prioritization")

    workflow = pd.DataFrame({
        "stage": ["GWAS regions", "Tier-1 direction-resolved genes", "cross-layer follow-up"],
        "count_or_item": ["36", "5", "CASP7"],
        "detail": [
            "specified non-MHC regions",
            genes,
            "higher risk-associated expression; no disease-skin expression used for selection",
        ],
    })
    source_export([
        ("a", "workflow", workflow),
        ("b", "primary_single_signal_coloc", casp_abf),
        ("b-c", "multi_signal_and_official_credible_set_crosscheck", casp_cross),
        ("c", "independent_single_signal_coloc", casp_rep),
    ], output, "Figure1_source_data.tsv")


def figure2(root: Path, output: Path):
    g311 = read(root, "results/expression/GSE311770/locked_score/sample_level_locked_scores.tsv")
    g311_model = read(root, "results/expression/GSE311770/locked_score/supportive_gene_ordinal_models.tsv")
    g651 = read(root, "results/gse65127/GSE65127_locked_target_expression.tsv")
    g651_model = read(root, "results/gse65127/GSE65127_locked_ordinal_results.tsv")
    g758 = read(root, "results/gse75819/GSE75819_locked_target_expression.tsv")
    g758_results = read(root, "results/gse75819/GSE75819_locked_gene_results.tsv")
    probes = read(root, "results/gse75819/GSE75819_CASP7_single_probe_sensitivity.tsv")
    bulk = read(root, "results/bulk_meta/CASP7_paired_bulk_effects.tsv")

    fig = plt.figure(figsize=figure_size(6.05))
    outer = fig.add_gridspec(2, 2, height_ratios=[1.02, 0.98], hspace=0.45, wspace=0.38)
    ax_a = fig.add_subplot(outer[0, 0])
    ax_b = fig.add_subplot(outer[0, 1])
    cgrid = outer[1, 0].subgridspec(1, 2, width_ratios=[0.92, 1.08], wspace=0.18)
    ax_c1 = fig.add_subplot(cgrid[0, 0])
    ax_c2 = fig.add_subplot(cgrid[0, 1])
    ax_d = fig.add_subplot(outer[1, 1])

    state_order = ["Nonlesional", "Perilesional", "Lesional"]
    state_colors = [COLORS["nonlesional"], COLORS["perilesional"], COLORS["lesional"]]
    casp = g311[g311.primary_triplet_included == "yes"].copy()
    casp["state"] = casp.lesion_state.map(STATE_LABELS)
    pivot = casp.pivot(index="subject_id", columns="state", values="CASP7_directed_z").loc[:, state_order]
    for _, row in pivot.iterrows():
        ax_a.plot(range(3), row, color=mpl.colors.to_rgba(COLORS["neutral"], 0.45), lw=0.6, zorder=1)
    for xi, state in enumerate(state_order):
        ax_a.scatter(np.repeat(xi, len(pivot)), pivot[state], s=8, color=state_colors[xi], alpha=0.6, zorder=2)
    means = pivot.mean()
    ax_a.plot(range(3), means, color=COLORS["CASP7"], lw=1.7, marker="o", ms=4, zorder=4)
    row = g311_model[g311_model.gene_symbol == "CASP7"].iloc[0]
    ax_a.text(0.02, 0.98, f"slope {row.beta_directed_z_per_state:.3f}\n95% CI {row.ci95_lower:.3f} to {row.ci95_upper:.3f}\nP={row.p_value_supportive:.3f}; singular fit",
              transform=ax_a.transAxes, va="top", fontsize=6.2)
    ax_a.set_xticks(range(3), state_order, rotation=15, ha="right")
    ax_a.set_ylabel("Directed standardized CASP7 expression")
    ax_a.set_title("Discovery: GSE311770 (n=22)", loc="left", fontweight="bold")
    clean_axes(ax_a, "y")
    panel_label(ax_a, "a")

    casp = g651[(g651.gene == "CASP7") & (g651.analysis_inclusion == "yes")].copy()
    casp["state"] = casp.lesion_state.map(STATE_LABELS)
    pivot651 = casp.pivot(index="subject_id", columns="state", values="expression").loc[:, state_order]
    for _, rowp in pivot651.iterrows():
        ax_b.plot(range(3), rowp, color=mpl.colors.to_rgba(COLORS["neutral"], 0.50), lw=0.7)
    for xi, state in enumerate(state_order):
        ax_b.scatter(np.repeat(xi, len(pivot651)), pivot651[state], s=10, color=state_colors[xi], alpha=0.65)
    ax_b.plot(range(3), pivot651.mean(), color=COLORS["CASP7"], lw=1.7, marker="o", ms=4)
    row = g651_model[g651_model.gene == "CASP7"].iloc[0]
    ax_b.text(0.02, 0.98, f"slope {row.slope_per_stage:.3f}\n95% CI {row.ci95_low:.3f} to {row.ci95_high:.3f}\nP={row.p_value:.3f}",
              transform=ax_b.transAxes, va="top", fontsize=6.2)
    ax_b.set_xticks(range(3), state_order, rotation=15, ha="right")
    ax_b.set_ylabel("CASP7 expression (RMA log2 signal)")
    ax_b.set_title("Skin-state replication: GSE65127 (n=10)", loc="left", fontweight="bold")
    clean_axes(ax_b, "y")
    panel_label(ax_b, "b")

    casp = g758[g758.gene == "CASP7"].copy()
    pivot758 = casp.pivot(index="subject_id", columns="lesion_state", values="expression")
    for _, rowp in pivot758.iterrows():
        ax_c1.plot([0, 1], [rowp["nonlesional"], rowp["lesional"]], color=mpl.colors.to_rgba(COLORS["neutral"], 0.55), lw=0.7)
    ax_c1.scatter(np.repeat(0, len(pivot758)), pivot758["nonlesional"], s=10, color=COLORS["nonlesional"])
    ax_c1.scatter(np.repeat(1, len(pivot758)), pivot758["lesional"], s=10, color=COLORS["lesional"])
    ax_c1.set_xticks([0, 1], ["Nonlesional", "Lesional"], rotation=18, ha="right")
    ax_c1.set_ylabel("CASP7 median log2 signal")
    ax_c1.set_title("GSE75819 pairs", loc="left", fontweight="bold")
    clean_axes(ax_c1, "y")
    panel_label(ax_c1, "c", x=-0.28)

    primary = g758_results[(g758_results.gene == "CASP7") & (g758_results.analysis == "primary_log2_quantile")].copy()
    primary["label"] = "Gene median"
    primary = primary.rename(columns={"estimate": "effect", "ci95_low": "low", "ci95_high": "high"})
    probe_plot = probes.rename(columns={"estimate": "effect", "ci95_low": "low", "ci95_high": "high"}).copy()
    probe_plot["label"] = probe_plot.gene.str.replace("CASP7:", "", regex=False)
    forest = pd.concat([primary[["label", "effect", "low", "high"]], probe_plot[["label", "effect", "low", "high"]]])
    yy = np.arange(len(forest))[::-1]
    ax_c2.errorbar(forest.effect, yy, xerr=np.vstack([forest.effect - forest.low, forest.high - forest.effect]),
                   fmt="o", ms=3.5, color=COLORS["CASP7"], ecolor=COLORS["CASP7"], capsize=1.5, lw=0.9)
    ax_c2.axvline(0, color=COLORS["muted"], ls="--", lw=0.7)
    ax_c2.set_yticks(yy, forest.label)
    ax_c2.set_xlabel("Lesional - nonlesional")
    ax_c2.set_title("Probe sensitivity", loc="left", fontweight="bold")
    clean_axes(ax_c2, "x")

    studies = bulk.copy()
    studies["low"] = studies.hedges_gz - 1.96 * studies.sampling_se
    studies["high"] = studies.hedges_gz + 1.96 * studies.sampling_se
    labels = ["GSE311770", "GSE65127", "GSE75819"]
    y = np.array([2, 1, 0], dtype=float)
    ax_d.axvline(0, color=COLORS["muted"], ls="--", lw=0.7)
    for i, item in studies.iterrows():
        color = COLORS["discovery"] if item.role == "discovery" else COLORS["replication"]
        ax_d.errorbar(item.hedges_gz, y[i], xerr=[[item.hedges_gz - item.low], [item.high - item.hedges_gz]],
                      fmt="o", ms=4, color=color, ecolor=color, capsize=2, lw=1)
    ax_d.set_yticks(y, labels)
    ax_d.set_xlabel("Paired standardized effect (Hedges $g_z$)")
    ax_d.set_title("Individual bulk-cohort effects", loc="left", fontweight="bold")
    clean_axes(ax_d, "x")
    panel_label(ax_d, "d")

    fig.subplots_adjust(left=0.13, right=0.97, top=0.96, bottom=0.10)
    export_figure(fig, output, "Figure2_bulk_discovery_replication")
    source_export([
        ("a", "GSE311770_sample_level_CASP7", g311),
        ("a", "GSE311770_CASP7_ordinal_model", g311_model[g311_model.gene_symbol == "CASP7"]),
        ("b", "GSE65127_target_expression", g651[g651.gene == "CASP7"]),
        ("b", "GSE65127_CASP7_ordinal_model", g651_model[g651_model.gene == "CASP7"]),
        ("c", "GSE75819_target_expression", g758[g758.gene == "CASP7"]),
        ("c", "GSE75819_gene_level_result", primary),
        ("c", "GSE75819_probe_sensitivity", probes),
        ("d", "bulk_study_effects", bulk),
    ], output, "Figure2_source_data.tsv")


def figure3(root: Path, output: Path):
    donor = read(root, "results/expression/scrna_donor_pseudobulk/donor_paired_differences.tsv")
    cohort = read(root, "results/expression/scrna_donor_pseudobulk/cohort_paired_validation.tsv")
    fixed = read(root, "results/expression/scrna_donor_pseudobulk/fixed_effect_meta_validation.tsv")
    cell = read(root, "results/expression/CASP7_celltype_localization/cohort_celltype_results.tsv")
    cell_donor = read(root, "results/expression/CASP7_celltype_localization/donor_celltype_differences.tsv")
    cell_meta = read(root, "results/expression/CASP7_celltype_localization/primary_keratinocyte_meta.tsv")

    fig = plt.figure(figsize=figure_size(3.55))
    grid = fig.add_gridspec(1, 3, width_ratios=[1.05, 0.98, 1.35], wspace=0.54)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[0, 2])

    casp = donor[donor.endpoint == "CASP7_directed_z"].copy()
    datasets = ["GSE298871", "GSE203262"]
    rng = np.random.default_rng(20260822)
    for xi, dataset in enumerate(datasets):
        vals = casp[casp.dataset == dataset].paired_difference.to_numpy()
        jitter = rng.uniform(-0.08, 0.08, size=len(vals))
        ax_a.scatter(np.repeat(xi, len(vals)) + jitter, vals, s=18, color=COLORS["CASP7"], alpha=0.75, zorder=3)
        summary = cohort[(cohort.dataset == dataset) & (cohort.endpoint == "CASP7_directed_z")].iloc[0]
        ax_a.errorbar(xi, summary.mean_paired_difference,
                      yerr=[[summary.mean_paired_difference - summary.ci95_lower], [summary.ci95_upper - summary.mean_paired_difference]],
                      fmt="D", ms=4.5, color=COLORS["text"], capsize=2.5, lw=1.1, zorder=4)
    meta = fixed[fixed.endpoint == "CASP7_directed_z"].iloc[0]
    ax_a.errorbar(2, meta.fixed_effect_mean_difference,
                  yerr=[[meta.fixed_effect_mean_difference - meta.ci95_lower], [meta.ci95_upper - meta.fixed_effect_mean_difference]],
                  fmt="D", ms=5, color=COLORS["discovery"], capsize=2.5, lw=1.1)
    ax_a.axhline(0, color=COLORS["muted"], ls="--", lw=0.7)
    ax_a.set_xticks([0, 1, 2], ["GSE298871\nn=5", "GSE203262\nn=6", "Fixed effect\nn=11"])
    ax_a.set_ylabel("Lesional - nonlesional CASP7 (directed z)")
    ax_a.set_title("Whole-sample estimate", loc="left", fontweight="bold")
    clean_axes(ax_a, "y")
    panel_label(ax_a, "a")

    ker = cell[cell.broad_cell_type == "Keratinocyte"].set_index("dataset").loc[datasets]
    yy = np.array([2, 1], dtype=float)
    for yi, (_, row) in zip(yy, ker.iterrows()):
        ax_b.errorbar(row.mean_log2CPM_difference, yi,
                      xerr=[[row.mean_log2CPM_difference - row.ci95_lower], [row.ci95_upper - row.mean_log2CPM_difference]],
                      fmt="o", ms=4, color=COLORS["CASP7"], capsize=2, lw=1)
    row = cell_meta.iloc[0]
    diamond(ax_b, row.fixed_effect_log2CPM_difference, row.ci95_lower, row.ci95_upper, 0, COLORS["replication"])
    ax_b.axvline(0, color=COLORS["muted"], ls="--", lw=0.7)
    ax_b.set_yticks([2, 1, 0], ["GSE298871 (n=4)", "GSE203262 (n=6)", "Fixed effect (n=10)"])
    ax_b.set_xlabel("Keratinocyte CASP7 difference (log2 CPM)")
    ax_b.set_title("Keratinocyte estimate", loc="left", fontweight="bold")
    clean_axes(ax_b, "x")
    panel_label(ax_b, "b")

    eligibility = pd.DataFrame([
        ["Keratinocyte", "Eligible\n4 pairs", "Eligible\n6 pairs", "Repeated test"],
        ["Melanocyte", "Failed 20-cell\npair gate", "Failed 20-cell\npair gate", "Untestable"],
        ["Broad T cell", "3 pairs; not\nCD4-specific", "Not available", "Untestable"],
    ], columns=["cell_type", "GSE298871", "GSE203262", "cross_cohort_role"])
    status_colors = {
        "Repeated test": COLORS["supported"],
        "Untestable": COLORS["not tested"],
    }
    ax_c.set_axis_off()
    ax_c.set_title("Cell-type eligibility", loc="left", fontweight="bold", pad=8)
    x_positions = [0.48, 0.82]
    ax_c.text(x_positions[0], 0.87, "GSE298871", ha="center", va="center",
              fontsize=6.6, fontweight="bold", color=COLORS["text"])
    ax_c.text(x_positions[1], 0.87, "GSE203262", ha="center", va="center",
              fontsize=6.6, fontweight="bold", color=COLORS["text"])
    y_positions = [0.67, 0.42, 0.17]
    for (_, item), y_pos in zip(eligibility.iterrows(), y_positions):
        role_color = status_colors[item.cross_cohort_role]
        ax_c.text(0.01, y_pos, item.cell_type, ha="left", va="center",
                  fontsize=6.5, fontweight="bold", color=COLORS["text"])
        for x_pos, dataset in zip(x_positions, datasets):
            face = mpl.colors.to_rgba(role_color, 0.12)
            box = FancyBboxPatch(
                (x_pos - 0.15, y_pos - 0.08), 0.30, 0.16,
                boxstyle="round,pad=0.008,rounding_size=0.01",
                facecolor=face, edgecolor=role_color, lw=0.8,
            )
            ax_c.add_patch(box)
            ax_c.text(x_pos, y_pos, item[dataset], ha="center", va="center",
                      fontsize=5.6, color=COLORS["text"])
    ax_c.text(0.50, 0.005, "Melanocyte and CD4 T-cell\nhypotheses remain unresolved",
              ha="center", va="bottom", fontsize=5.7, color=COLORS["flag"])
    ax_c.set_xlim(0, 1.00)
    ax_c.set_ylim(-0.02, 0.98)
    panel_label(ax_c, "c", x=-0.12, y=1.08)

    fig.subplots_adjust(left=0.10, right=0.98, top=0.91, bottom=0.17)
    export_figure(fig, output, "Figure3_single_cell_localization")
    source_export([
        ("a", "whole_sample_donor_differences", casp),
        ("a", "whole_sample_cohort_results", cohort[cohort.endpoint == "CASP7_directed_z"]),
        ("a", "whole_sample_fixed_effect", fixed[fixed.endpoint == "CASP7_directed_z"]),
        ("b", "keratinocyte_cohort_results", ker.reset_index()),
        ("b", "keratinocyte_donor_differences", cell_donor[cell_donor.broad_cell_type == "Keratinocyte"]),
        ("b", "keratinocyte_fixed_effect", cell_meta),
        ("c", "cell_type_eligibility", eligibility),
    ], output, "Figure3_source_data.tsv")


def figure4(root: Path, output: Path):
    evidence = pd.DataFrame([
        ["Genetic support", "Supported for\nprioritization", "supported",
         "Direction-concordant skin and CD4 eQTL evidence"],
        ["Tissue reproducibility", "Independent confirmation\ninconclusive", "technically unresolved",
         "Discovery was model-sensitive; both estimates positive; neither met criterion"],
        ["Probe stability", "Not established", "not supported",
         "One non-primary probe was positive; transcript coverage differed"],
        ["Cell source", "Unresolved", "technically unresolved",
         "Keratinocytes testable; melanocyte and CD4 hypotheses untestable"],
        ["Activated protein /\nactivity", "Untested in\npatient tissue", "not tested",
         "No cleaved CASP7, substrate-cleavage, or activity measurement"],
    ], columns=["evidence_layer", "status_label", "status_key", "evidence_summary"])

    fig, ax = plt.subplots(figsize=figure_size(3.45))
    ax.set_axis_off()
    x_positions = np.linspace(0.09, 0.90, len(evidence))
    box_width = 0.15
    for index, (x_pos, (_, item)) in enumerate(zip(x_positions, evidence.iterrows())):
        color = COLORS[item.status_key]
        box = FancyBboxPatch(
            (x_pos - box_width / 2, 0.46), box_width, 0.36,
            boxstyle="round,pad=0.012,rounding_size=0.012",
            facecolor=mpl.colors.to_rgba(color, 0.11), edgecolor=color, lw=1.05,
        )
        ax.add_patch(box)
        ax.text(x_pos, 0.72, item.evidence_layer, ha="center", va="center",
                fontsize=7.0, fontweight="bold", color=COLORS["text"], wrap=True)
        ax.text(x_pos, 0.58, item.status_label, ha="center", va="center",
                fontsize=6.3, fontweight="bold", color=color, wrap=True)
        if index < len(evidence) - 1:
            ax.annotate(
                "", xy=(x_positions[index + 1] - box_width / 2 - 0.012, 0.64),
                xytext=(x_pos + box_width / 2 + 0.012, 0.64),
                arrowprops={"arrowstyle": "-|>", "lw": 0.9, "color": COLORS["neutral"]},
            )

    conclusion = FancyBboxPatch(
        (0.16, 0.08), 0.68, 0.17,
        boxstyle="round,pad=0.012,rounding_size=0.012",
        facecolor=mpl.colors.to_rgba(COLORS["CASP7"], 0.09),
        edgecolor=COLORS["CASP7"], lw=1.0,
    )
    ax.add_patch(conclusion)
    ax.text(
        0.50, 0.165,
        "Genetically prioritized and biologically plausible; clinical qualification remains incomplete",
        ha="center", va="center", fontsize=7.2, fontweight="bold", color=COLORS["text"],
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    fig.subplots_adjust(left=0.025, right=0.975, top=0.98, bottom=0.02)
    export_figure(fig, output, "Figure4_evidence_chain_summary")
    source_export([
        ("a", "core_evidence_chain", evidence),
    ], output, "Figure4_source_data.tsv")


def write_contract(output: Path):
    text = """# Integrated figure contract and export manifest

Backend: Python (matplotlib) exclusively.  
Target: JID Innovations Original Article.  
Final width: 180 mm (7.0866 inches), double column.  
Exports: editable SVG, editable-text PDF, 600 dpi LZW TIFF, 300 dpi PNG preview, and panel-level TSV source data.

## Figure 1
Core conclusion: genetics prioritizes CASP7, but the BLUEPRINT shared signal requires an official-credible-set qualification.  
Archetype: schematic-led quantitative composite.  
Reviewer risk: colocalization is nomination, not gene-level causality or efficacy.

## Figure 2
Core conclusion: a model-sensitive discovery trend was not independently confirmed in two bulk cohorts with positive but imprecise estimates.  
Archetype: quantitative grid with paired trajectories, probe sensitivity, and individual cohort effects.  
Reviewer risk: the singular discovery fit and unsuccessful cohort-level replication criteria must remain visible; no pooled diamond is used as replication evidence.

## Figure 3
Core conclusion: single-cell analyses do not resolve a cellular source because only keratinocytes were eligible for a repeated test.  
Archetype: two quantitative estimates plus a cell-type eligibility matrix.  
Reviewer risk: the keratinocyte result does not exclude melanocyte- or CD4-restricted mechanisms.

## Figure 4
Core conclusion: genetic nomination does not transport automatically into independently confirmed tissue mRNA, probe stability, cell-source resolution, or patient-tissue activated protein.  
Archetype: evidence-chain summary.  
Reviewer risk: clinical qualification remains incomplete; the figure does not assess treatment efficacy, safety, or druggability.
"""
    (output / "figure_contract_and_manifest.md").write_text(text, encoding="utf-8")


def main():
    args = arguments()
    root = args.input_root.resolve()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    (output / "source_data").mkdir(parents=True, exist_ok=True)
    style()
    figure1(root, output)
    figure2(root, output)
    figure3(root, output)
    figure4(root, output)
    write_contract(output)
    print("SUMMARY\tPASS\tfigures=4\tformats=svg,pdf,tiff,png\tsource_data=4")


if __name__ == "__main__":
    main()
