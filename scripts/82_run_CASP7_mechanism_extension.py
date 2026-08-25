#!/usr/bin/env python3
"""
Analysis: CASP7 pathway context, cell-composition decomposition, and melanocyte depletion
Date: 2026-08-13
Random seed: 42
Python: 3.9+
Key packages: numpy, pandas, scipy, matplotlib
"""
from __future__ import annotations

import argparse
import gc
import gzip
import itertools
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar

np.random.seed(42)
RNG = np.random.default_rng(42)

CASP7_ID = "ENSG00000165806"
CASP7 = "CASP7"
MIN_GENES = 5
BOOTSTRAPS = 10000
MELANOCYTE_MARKERS = [
    "PMEL", "MLANA", "TYR", "DCT", "MITF", "TYRP1",
    "SOX10", "RAB27A", "OCA2", "S100B",
]


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--config-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--phase", choices=("all", "modules", "composition"), default="all")
    return parser.parse_args()


def read_msigdb(path: Path) -> set[str]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if len(payload) != 1:
        raise RuntimeError(f"Expected one gene set in {path}")
    return set(next(iter(payload.values()))["geneSymbols"])


def bh(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    ranked = values[order] * len(values) / np.arange(1, len(values) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(ranked)
    result[order] = np.minimum(ranked, 1.0)
    return result


def exact_sign_flip(values):
    values = np.asarray(values, dtype=float)
    observed = abs(values.mean())
    total = 1 << len(values)
    extreme = 0
    bit_positions = np.arange(len(values), dtype=np.uint64)
    for start in range(0, total, 65536):
        masks = np.arange(start, min(start + 65536, total), dtype=np.uint64)[:, None]
        signs = np.where(((masks >> bit_positions) & 1) == 1, 1.0, -1.0)
        means = np.abs(np.sum(signs * values, axis=1) / len(values))
        extreme += int(np.count_nonzero(means >= observed - 1e-12))
    return extreme / total


def hedges_gz(values):
    values = np.asarray(values, dtype=float)
    n = len(values)
    correction = math.exp(
        math.lgamma((n - 1) / 2)
        - 0.5 * math.log((n - 1) / 2)
        - math.lgamma((n - 2) / 2)
    )
    return correction * values.mean() / values.std(ddof=1)


def paired_summary(dataset, module, values, genes_detected, genes_frozen):
    values = np.asarray(values, dtype=float)
    if not np.isfinite(values).all():
        raise RuntimeError(f"{dataset}/{module}: paired values contain non-finite entries")
    n = len(values)
    mean = values.mean()
    se = values.std(ddof=1) / math.sqrt(n)
    ci = mean + stats.t.ppf([0.025, 0.975], n - 1) * se
    test = stats.ttest_1samp(values, 0)
    return {
        "dataset": dataset,
        "module": module,
        "n_pairs": n,
        "genes_detected": genes_detected,
        "genes_frozen": genes_frozen,
        "coverage_fraction": genes_detected / genes_frozen,
        "mean_paired_difference": mean,
        "standard_error": se,
        "ci95_lower": ci[0],
        "ci95_upper": ci[1],
        "paired_t_statistic": test.statistic,
        "paired_t_p_value": test.pvalue,
        "exact_sign_flip_p_value": exact_sign_flip(values),
        "positive_donors": int((values > 0).sum()),
        "negative_donors": int((values < 0).sum()),
        "hedges_gz": hedges_gz(values),
    }


def parse_series_matrix(path: Path):
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        reading = False
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                reading = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if reading:
                rows.append(line)
    from io import StringIO
    return pd.read_csv(StringIO("".join(rows)), sep="\t", index_col=0)


def parse_gpl570(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("ID\t"):
                header = line.rstrip("\n").split("\t")
                break
        records = []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            records.append(fields[:len(header)])
    return pd.DataFrame(records, columns=header)


def aggregate_probes(expression, mapping):
    rows = []
    for gene, group in mapping.groupby("gene_symbol"):
        probes = [probe for probe in group["probe_id"] if probe in expression.index]
        if probes:
            rows.append(pd.Series(expression.loc[probes].median(axis=0), name=gene))
    return pd.DataFrame(rows)


def quantile_normalize(matrix):
    values = matrix.to_numpy(float)
    order = np.argsort(values, axis=0, kind="mergesort")
    sorted_values = np.take_along_axis(values, order, axis=0)
    rank_means = sorted_values.mean(axis=1)
    normalized = np.empty_like(values)
    for column in range(values.shape[1]):
        normalized[order[:, column], column] = rank_means
    return pd.DataFrame(normalized, index=matrix.index, columns=matrix.columns)


def load_gse311770(root):
    counts = pd.read_csv(
        root / "data/raw/geo/GSE311770/GSE311770_all_samples_rsem_gene_counts.tsv.gz",
        sep="\t", index_col=0,
    )
    mapping = pd.read_csv(root / "results/expression/GSE311770/qc/sample_mapping.tsv", sep="\t")
    mapping = mapping[mapping["primary_triplet_included"] == "yes"].copy()
    factors = pd.read_csv(
        root / "results/expression/GSE311770/locked_score/TMM_normalization_factors.tsv", sep="\t"
    ).set_index("library_name")
    samples = mapping["library_name"].tolist()
    effective = factors.loc[samples, "effective_library_size"]
    logexpr = np.log2(counts[samples].div(effective, axis=1) * 1e6 + 2)
    logexpr.index = logexpr.index.str.split(".").str[0]
    gene_map = read_gene_map(root, "GSE298871")
    logexpr["gene_symbol"] = [gene_map.get(index, index) for index in logexpr.index]
    logexpr = logexpr.groupby("gene_symbol").mean()
    metadata = mapping.rename(columns={"library_name": "sample_id", "sampling_set_id": "donor_id"})
    metadata["lesion_state"] = metadata["lesion_state"].replace({"patient_healthy_nonlesional": "nonlesional"})
    return logexpr, metadata[["sample_id", "donor_id", "lesion_state"]]


def load_gse65127(root):
    expression = parse_series_matrix(root / "data/raw/geo/GSE65127/GSE65127_series_matrix.txt.gz")
    annotation = parse_gpl570(root / "data/raw/geo/GSE65127/GPL570.annot.gz")
    mapping = annotation[["ID", "Gene symbol"]].rename(columns={"ID": "probe_id", "Gene symbol": "gene_symbol"})
    mapping = mapping[mapping["gene_symbol"].str.match(r"^[A-Za-z0-9.-]+$", na=False)]
    metadata = pd.read_csv(root / "results/gse65127/GSE65127_frozen_sample_metadata.tsv", sep="\t")
    metadata = metadata[metadata["analysis_inclusion"] == "yes"].copy()
    expression = expression[metadata["gsm_accession"]]
    result = aggregate_probes(expression, mapping)
    return result, metadata.rename(columns={"gsm_accession": "sample_id"})[["sample_id", "subject_id", "lesion_state"]].rename(columns={"subject_id": "donor_id"})


def load_bgx(root):
    import tarfile
    archive_path = root / "data/raw/geo/GSE75819/GSE75819_RAW.tar"
    with tarfile.open(archive_path) as archive:
        member = next(x for x in archive.getmembers() if x.name.endswith(".bgx.gz"))
        raw = archive.extractfile(member)
        if raw is None:
            raise RuntimeError("Cannot read bgx archive member")
        with gzip.open(raw, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith("Species\t"):
                    header = line.rstrip("\n").split("\t")
                    break
            rows = [line.rstrip("\n").split("\t") for line in handle]
    rows = [row + [""] * (len(header) - len(row)) for row in rows]
    return pd.DataFrame([row[:len(header)] for row in rows], columns=header)


def load_gse75819(root):
    raw = pd.read_csv(
        root / "data/raw/geo/GSE75819/GSE75819_non-normalized.txt.gz",
        sep="\t", skiprows=5, low_memory=False,
    )
    # GEO appends three spreadsheet-error footer rows without probe identifiers.
    raw = raw[raw["PROBE_ID"].notna() & raw["PROBE_ID"].astype(str).str.strip().ne("")].copy()
    signal_cols = [name for name in raw if name.endswith(".AVG_Signal")]
    expression = raw.set_index("PROBE_ID")[signal_cols].apply(pd.to_numeric, errors="raise")
    expression.columns = [name.removesuffix(".AVG_Signal") for name in signal_cols]
    expression = quantile_normalize(np.log2(expression.clip(lower=1)))
    bgx = load_bgx(root)
    mapping = bgx[["Probe_Id", "Symbol"]].rename(columns={"Probe_Id": "probe_id", "Symbol": "gene_symbol"})
    mapping = mapping[mapping["gene_symbol"].str.match(r"^[A-Za-z0-9.-]+$", na=False)]
    metadata = pd.read_csv(root / "results/gse75819/GSE75819_frozen_sample_metadata.tsv", sep="\t")
    metadata = metadata[metadata["analysis_inclusion"] == "yes"].copy()
    result = aggregate_probes(expression[metadata["sample_id"]], mapping)
    return result, metadata[["sample_id", "subject_id", "lesion_state"]].rename(columns={"subject_id": "donor_id"})


def read_gene_map(root, dataset):
    path = root / f"data/processed/scrna_pseudobulk/{dataset}_donor_state_counts.tsv.gz"
    frame = pd.read_csv(path, sep="\t", usecols=["gene_id", "gene_symbol"])
    return dict(zip(frame["gene_id"].str.split(".").str[0], frame["gene_symbol"]))


def load_scrna(root, dataset):
    path = root / f"data/processed/scrna_pseudobulk/{dataset}_donor_state_counts.tsv.gz"
    counts = pd.read_csv(path, sep="\t")
    metadata = pd.read_csv(root / f"data/processed/scrna_pseudobulk/{dataset}_donor_state_metadata.tsv", sep="\t")
    factors = pd.read_csv(root / "results/expression/scrna_donor_pseudobulk/TMM_normalization_factors.tsv", sep="\t")
    factors = factors[factors["dataset"] == dataset].set_index("sample_id")
    samples = metadata["sample_id"].tolist()
    expression = counts.set_index("gene_symbol")[samples]
    expression = expression.groupby(level=0).sum()
    logexpr = np.log2(expression.div(factors.loc[samples, "effective_library_size"], axis=1) * 1e6 + 2)
    return logexpr, metadata[["sample_id", "donor_id", "lesion_state"]]


def module_scores(expression, metadata, gene_sets):
    z = expression.sub(expression.mean(axis=1), axis=0).div(expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    rows, coverage = [], {}
    for name, frozen in gene_sets.items():
        genes = sorted(set(frozen) & set(z.index))
        if len(genes) < MIN_GENES:
            raise RuntimeError(f"{name} has only {len(genes)} measured genes")
        coverage[name] = (len(genes), len(frozen))
        values = z.loc[genes].mean(axis=0)
        frame = metadata.copy()
        frame["module"] = name
        frame["module_score"] = frame["sample_id"].map(values)
        rows.append(frame)
    return pd.concat(rows, ignore_index=True), coverage


def pair_scores(scores, coverage, dataset):
    donor_rows, summary_rows = [], []
    for module, frame in scores.groupby("module"):
        wide = frame.pivot(index="donor_id", columns="lesion_state", values="module_score")
        wide = wide.dropna(subset=["lesional", "nonlesional"])
        wide["paired_difference"] = wide["lesional"] - wide["nonlesional"]
        wide["dataset"] = dataset
        wide["module"] = module
        donor_rows.append(wide.reset_index())
        summary_rows.append(paired_summary(dataset, module, wide["paired_difference"], *coverage[module]))
    return pd.concat(donor_rows, ignore_index=True), summary_rows


def exact_spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    rho = stats.spearmanr(x, y).statistic
    if len(x) <= 9:
        permuted = [abs(stats.spearmanr(x, p).statistic) for p in itertools.permutations(y)]
        p = np.mean(np.asarray(permuted) >= abs(rho) - 1e-12)
    else:
        p = stats.spearmanr(x, y).pvalue
    return rho, p


def bootstrap_spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    values = []
    for _ in range(BOOTSTRAPS):
        index = RNG.integers(0, len(x), len(x))
        if np.unique(x[index]).size > 1 and np.unique(y[index]).size > 1:
            value = stats.spearmanr(x[index], y[index]).statistic
            if np.isfinite(value):
                values.append(value)
    return np.quantile(values, [0.025, 0.975]) if values else (np.nan, np.nan)


def composition_analysis(root, dataset):
    annotation = pd.read_csv(
        root / f"data/processed/scrna_broad_annotation_blinded/{dataset}_annotation_counts.tsv", sep="\t"
    )
    annotation = annotation[annotation["broad_cell_type"] != "Unassigned"].copy()
    totals = annotation.groupby(["sample_id", "donor_id", "lesion_state"])["qc_pass_cells"].sum().rename("assigned_cells")
    comp = annotation.join(totals, on=["sample_id", "donor_id", "lesion_state"])
    comp["cell_fraction"] = comp["qc_pass_cells"] / comp["assigned_cells"]
    meta = pd.read_csv(root / f"data/processed/scrna_celltype_pseudobulk/{dataset}_celltype_metadata.tsv", sep="\t")
    meta["rna_fraction"] = meta["library_size"] / meta.groupby(["donor_id", "lesion_state"])["library_size"].transform("sum")
    counts = pd.read_csv(
        root / f"data/processed/scrna_celltype_pseudobulk/{dataset}_celltype_counts.tsv.gz",
        sep="\t",
    )
    target = counts.loc[counts["gene_id"].str.split(".").str[0] == CASP7_ID]
    if len(target) != 1:
        raise RuntimeError(f"{dataset}: expected one CASP7 row in cell-type counts")
    target_counts = target.iloc[0, 2:].astype(float)
    reference = meta.copy()
    reference["CASP7_counts"] = reference["sample_id"].map(target_counts)
    reference["CASP7_counts_per_cell"] = reference["CASP7_counts"] / reference["n_cells"]
    reference["total_RNA_per_cell"] = reference["library_size"] / reference["n_cells"]
    reference["CASP7_CPM"] = reference["CASP7_counts"] / reference["library_size"] * 1e6
    reference = reference[reference["n_cells"] >= 20].copy()
    whole = pd.read_csv(root / "results/expression/scrna_donor_pseudobulk/sample_level_scores.tsv", sep="\t")
    whole = whole[whole["dataset"] == dataset][["donor_id", "lesion_state", "CASP7_logCPM"]]

    donors = sorted(whole["donor_id"].unique())
    predicted_rows = []
    for donor in donors:
        training = reference[reference["donor_id"] != donor]
        means = training.groupby("broad_cell_type").agg(
            CASP7_counts=("CASP7_counts", "sum"),
            library_size=("library_size", "sum"),
            n_cells=("n_cells", "sum"),
        )
        means["CASP7_counts_per_cell"] = means["CASP7_counts"] / means["n_cells"]
        means["total_RNA_per_cell"] = means["library_size"] / means["n_cells"]
        means["CASP7_CPM"] = means["CASP7_counts"] / means["library_size"] * 1e6
        for state in ("nonlesional", "lesional"):
            cell_weights = comp[(comp["donor_id"] == donor) & (comp["lesion_state"] == state)].set_index("broad_cell_type")["cell_fraction"]
            rna_weights = meta[(meta["donor_id"] == donor) & (meta["lesion_state"] == state)].set_index("broad_cell_type")["rna_fraction"]
            shared_cell = cell_weights.index.intersection(means.index)
            shared_rna = rna_weights.index.intersection(means.index)
            if len(shared_cell):
                cell_w = cell_weights.loc[shared_cell]
                normalized_cell_w = cell_w / cell_w.sum()
                numerator = np.sum(normalized_cell_w * means.loc[shared_cell, "CASP7_counts_per_cell"])
                denominator = np.sum(normalized_cell_w * means.loc[shared_cell, "total_RNA_per_cell"])
                pred_cell_cpm = float(numerator / denominator * 1e6)
                cov_cell = float(cell_w.sum())
            else:
                pred_cell_cpm, cov_cell = np.nan, 0.0
            if len(shared_rna):
                rna_w = rna_weights.loc[shared_rna]
                pred_rna_cpm = float(np.sum((rna_w / rna_w.sum()) * means.loc[shared_rna, "CASP7_CPM"]))
                cov_rna = float(rna_w.sum())
            else:
                pred_rna_cpm, cov_rna = np.nan, 0.0
            current_groups = reference[(reference["donor_id"] == donor) & (reference["lesion_state"] == state)]
            assigned_cpm = current_groups["CASP7_counts"].sum() / current_groups["library_size"].sum() * 1e6
            observed = whole[(whole["donor_id"] == donor) & (whole["lesion_state"] == state)]["CASP7_logCPM"].iloc[0]
            melanocyte_fraction = float(cell_weights.get("Melanocyte", 0))
            predicted_rows.append({
                "dataset": dataset, "donor_id": donor, "lesion_state": state,
                "observed_CASP7_logCPM": observed,
                "assigned_cell_CASP7_log2CPM": np.log2(assigned_cpm + 2),
                "predicted_cell_fraction": np.log2(pred_cell_cpm + 2), "cell_fraction_coverage": cov_cell,
                "predicted_rna_fraction": np.log2(pred_rna_cpm + 2), "rna_fraction_coverage": cov_rna,
                "melanocyte_cell_fraction": melanocyte_fraction,
            })
    predicted = pd.DataFrame(predicted_rows)
    differences = []
    for donor, frame in predicted.groupby("donor_id"):
        x = frame.set_index("lesion_state")
        differences.append({
            "dataset": dataset, "donor_id": donor,
            "observed_CASP7_difference": x.loc["lesional", "observed_CASP7_logCPM"] - x.loc["nonlesional", "observed_CASP7_logCPM"],
            "predicted_cell_fraction_difference": x.loc["lesional", "predicted_cell_fraction"] - x.loc["nonlesional", "predicted_cell_fraction"],
            "predicted_rna_fraction_difference": x.loc["lesional", "predicted_rna_fraction"] - x.loc["nonlesional", "predicted_rna_fraction"],
            "melanocyte_fraction_difference": x.loc["lesional", "melanocyte_cell_fraction"] - x.loc["nonlesional", "melanocyte_cell_fraction"],
        })
    return predicted, pd.DataFrame(differences)


def correlation_row(dataset, analysis, x, y):
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[mask], np.asarray(y)[mask]
    rho, p = exact_spearman(x, y)
    ci = bootstrap_spearman(x, y)
    return {
        "dataset": dataset, "analysis": analysis, "n_donors": len(x),
        "spearman_rho": rho, "ci95_lower": ci[0], "ci95_upper": ci[1],
        "exact_or_asymptotic_p_value": p,
    }


def composition_summaries(composition):
    rows = []
    for dataset, frame in composition.groupby("dataset"):
        observed = frame["observed_CASP7_difference"].to_numpy()
        rows.append(paired_summary(dataset, "observed_whole_sample", observed, 1, 1))
        for model, column in (
            ("cell_fraction", "predicted_cell_fraction_difference"),
            ("rna_fraction", "predicted_rna_fraction_difference"),
        ):
            predicted = frame[column].to_numpy()
            rows.append(paired_summary(dataset, f"predicted_{model}", predicted, 1, 1))
            rows.append(paired_summary(dataset, f"residual_after_{model}", observed - predicted, 1, 1))
    return pd.DataFrame(rows)


def reml_modified_hk(frame, module, synthesis):
    n = frame["n_pairs"].to_numpy(float)
    y = frame["hedges_gz"].to_numpy(float)
    correction = np.exp(
        np.vectorize(math.lgamma)((n - 1) / 2)
        - 0.5 * np.log((n - 1) / 2)
        - np.vectorize(math.lgamma)((n - 2) / 2)
    )
    dz = y / correction
    variance = correction ** 2 * (1 / n + dz ** 2 / (2 * (n - 1)))

    def objective(tau2):
        weights = 1 / (variance + tau2)
        estimate = np.sum(weights * y) / np.sum(weights)
        return 0.5 * (
            np.sum(np.log(variance + tau2))
            + np.log(np.sum(weights))
            + np.sum(weights * (y - estimate) ** 2)
        )

    upper = max(10.0, float(np.var(y, ddof=1) * 20))
    optimized = minimize_scalar(objective, bounds=(0, upper), method="bounded")
    tau2 = 0.0 if objective(0) <= optimized.fun + 1e-8 else float(optimized.x)
    weights = 1 / (variance + tau2)
    estimate = np.sum(weights * y) / np.sum(weights)
    q = np.sum(weights * (y - estimate) ** 2)
    k = len(y)
    hk_scale = max(1.0, q / (k - 1))
    se = math.sqrt(hk_scale / np.sum(weights))
    critical = stats.t.ppf(0.975, k - 1)
    fixed_weights = 1 / variance
    fixed_estimate = np.sum(fixed_weights * y) / np.sum(fixed_weights)
    q_fixed = np.sum(fixed_weights * (y - fixed_estimate) ** 2)
    i2 = max(0.0, (q_fixed - (k - 1)) / q_fixed) * 100 if q_fixed > 0 else 0.0
    return {
        "module": module, "synthesis": synthesis, "k": k,
        "n_pairs": int(n.sum()), "pooled_hedges_gz": estimate,
        "ci95_lower": estimate - critical * se, "ci95_upper": estimate + critical * se,
        "p_modified_hartung_knapp": 2 * stats.t.sf(abs(estimate / se), k - 1),
        "tau2_REML": tau2, "I2_percent": i2,
    }


def damage_module_synthesis(summary):
    rows = []
    for module in ("apoptosis", "oxidative_stress"):
        frame = summary[summary["module"] == module]
        rows.append(reml_modified_hk(frame, module, "all_five_cohorts"))
        rows.append(reml_modified_hk(
            frame[frame["dataset"].isin(["GSE311770", "GSE65127", "GSE75819"])],
            module, "sample_level_bulk_only",
        ))
    return pd.DataFrame(rows)


def load_existing_module_differences(output):
    matches = list(output.glob("donor_module_differences.tsv"))
    if len(matches) != 1:
        raise RuntimeError("Run --phase modules before --phase composition")
    return pd.read_csv(matches[0], sep="\t")


def plot_results(module_donors, composition_differences, output):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    modules = {"apoptosis": ("Apoptosis", "#0072B2", -0.13),
               "oxidative_stress": ("Oxidative stress", "#D55E00", 0.13)}
    datasets = ["GSE311770", "GSE65127", "GSE75819", "GSE298871", "GSE203262"]
    for module, (label, color, offset) in modules.items():
        for position, dataset in enumerate(datasets):
            values = module_donors[(module_donors.dataset == dataset) & (module_donors.module == module)]["paired_difference"]
            mean = values.mean()
            ci = mean + stats.t.ppf([.025, .975], len(values)-1) * values.std(ddof=1) / np.sqrt(len(values))
            axes[0].errorbar(position + offset, mean, yerr=[[mean-ci[0]], [ci[1]-mean]],
                             fmt="o", color=color, capsize=3, label=label if position == 0 else None)
    axes[0].axhline(0, color="#777777", linewidth=.8)
    axes[0].set_xticks(range(len(datasets)), datasets, rotation=30, ha="right", fontsize=8)
    axes[0].set_ylabel("Mean paired module-score difference")
    axes[0].set_title("Frozen damage modules")
    axes[0].legend(frameon=False, fontsize=8)

    colors = {"GSE298871": "#0072B2", "GSE203262": "#D55E00"}
    for dataset, frame in composition_differences.groupby("dataset"):
        axes[1].scatter(frame["melanocyte_fraction_difference"] * 100, frame["observed_CASP7_difference"], label=dataset, color=colors.get(dataset), s=38)
    axes[1].axhline(0, color="#777777", linewidth=.8)
    axes[1].axvline(0, color="#777777", linewidth=.8)
    axes[1].set_xlabel("Melanocyte fraction difference (percentage points)")
    axes[1].set_ylabel("Whole-sample CASP7 difference")
    axes[1].set_title("Donor-level depletion association")
    axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(output / "Figure_CASP7_mechanism_extension.pdf")
    fig.savefig(output / "Figure_CASP7_mechanism_extension.png", dpi=300)
    plt.close(fig)


def main():
    args = arguments()
    root = args.project_root.resolve()
    output = args.output_dir.resolve() if args.output_dir else root / "results/mechanism_extension"
    output.mkdir(parents=True, exist_ok=True)
    config = args.config_dir.resolve() if args.config_dir else root / "config"
    gene_sets = {
        "apoptosis": read_msigdb(config / "HALLMARK_APOPTOSIS.v2025.1.Hs.json") - {CASP7},
        "oxidative_stress": read_msigdb(config / "GOBP_RESPONSE_TO_OXIDATIVE_STRESS.v2025.1.Hs.json") - {CASP7},
        "melanocyte_differentiation": read_msigdb(config / "GOBP_MELANOCYTE_DIFFERENTIATION.v2025.1.Hs.json"),
        "melanocyte_marker_sensitivity": set(MELANOCYTE_MARKERS),
    }
    loaders = {
        "GSE311770": load_gse311770,
        "GSE65127": load_gse65127,
        "GSE75819": load_gse75819,
        "GSE298871": lambda r: load_scrna(r, "GSE298871"),
        "GSE203262": lambda r: load_scrna(r, "GSE203262"),
    }
    if args.phase in ("all", "modules"):
        all_sample_scores, all_donor_scores, summaries = [], [], []
        for dataset, loader in loaders.items():
            expression, metadata = loader(root)
            scores, coverage = module_scores(expression, metadata, gene_sets)
            donors, current = pair_scores(scores, coverage, dataset)
            all_sample_scores.append(scores.assign(dataset=dataset))
            all_donor_scores.append(donors)
            summaries.extend(current)
            print(f"MODULES\t{dataset}\tgenes={expression.shape[0]}\tpairs={donors.donor_id.nunique()}", flush=True)
            del expression, metadata, scores, donors
            gc.collect()
        sample_scores = pd.concat(all_sample_scores, ignore_index=True)
        donor_scores = pd.concat(all_donor_scores, ignore_index=True)
        summary = pd.DataFrame(summaries)
        summary["p_BH_damage_modules"] = np.nan
        for dataset in summary["dataset"].unique():
            mask = (summary.dataset == dataset) & summary.module.isin(["apoptosis", "oxidative_stress"])
            summary.loc[mask, "p_BH_damage_modules"] = bh(summary.loc[mask, "exact_sign_flip_p_value"])
        module_synthesis = damage_module_synthesis(summary)
        sample_scores.to_csv(output / "sample_module_scores.tsv", sep="\t", index=False)
        donor_scores.to_csv(output / "donor_module_differences.tsv", sep="\t", index=False)
        summary.to_csv(output / "cohort_module_results.tsv", sep="\t", index=False)
        module_synthesis.to_csv(output / "damage_module_REML_mHK_synthesis.tsv", sep="\t", index=False)
        if args.phase == "modules":
            print("SUMMARY\tPASS\tphase=modules\tmodules=4\tdatasets=5", flush=True)
            return
    else:
        donor_scores = load_existing_module_differences(output)

    predicted_frames, composition_frames = [], []
    for dataset in ("GSE298871", "GSE203262"):
        predicted, differences = composition_analysis(root, dataset)
        predicted_frames.append(predicted); composition_frames.append(differences)
    predicted = pd.concat(predicted_frames, ignore_index=True)
    composition = pd.concat(composition_frames, ignore_index=True)
    composition_summary = composition_summaries(composition)

    correlations = []
    for dataset, frame in composition.groupby("dataset"):
        correlations.append(correlation_row(dataset, "composition_cell_fraction", frame.predicted_cell_fraction_difference, frame.observed_CASP7_difference))
        correlations.append(correlation_row(dataset, "composition_rna_fraction", frame.predicted_rna_fraction_difference, frame.observed_CASP7_difference))
        correlations.append(correlation_row(dataset, "melanocyte_cell_fraction", frame.melanocyte_fraction_difference, frame.observed_CASP7_difference))
        module = donor_scores[(donor_scores.dataset == dataset) & (donor_scores.module == "melanocyte_differentiation")][["donor_id", "paired_difference"]]
        merged = frame.merge(module, on="donor_id")
        correlations.append(correlation_row(dataset, "melanocyte_module", merged.paired_difference, merged.observed_CASP7_difference))
    correlations = pd.DataFrame(correlations)
    for dataset in correlations.dataset.unique():
        for family in (["composition_cell_fraction", "composition_rna_fraction"], ["melanocyte_cell_fraction", "melanocyte_module"]):
            mask = (correlations.dataset == dataset) & correlations.analysis.isin(family)
            correlations.loc[mask, "p_BH_within_family"] = bh(correlations.loc[mask, "exact_or_asymptotic_p_value"])

    predicted.to_csv(output / "composition_counterfactual_predictions.tsv", sep="\t", index=False)
    composition.to_csv(output / "donor_composition_differences.tsv", sep="\t", index=False)
    composition_summary.to_csv(output / "composition_difference_summary.tsv", sep="\t", index=False)
    correlations.to_csv(output / "composition_and_depletion_correlations.tsv", sep="\t", index=False)
    plot_results(donor_scores, composition, output)
    manifest = f"""# Analysis Outputs
Generated: 2026-08-13
Study type: paired public transcriptomic mechanism extension

## Tables
- `cohort_module_results.tsv` -- frozen pathway module paired effects with 95% CIs
- `damage_module_REML_mHK_synthesis.tsv` -- standardized cross-cohort damage-module synthesis
- `donor_module_differences.tsv` -- donor-level module differences
- `composition_counterfactual_predictions.tsv` -- leave-one-donor-out composition predictions
- `composition_difference_summary.tsv` -- observed, composition-predicted, and residual paired differences
- `composition_and_depletion_correlations.tsv` -- descriptive donor-level correlations

## Figures
- `Figure_CASP7_mechanism_extension.pdf` / `.png` -- module and depletion summaries

## Boundaries
All composition and depletion associations are descriptive and do not estimate causal mediation.
"""
    (output / "_analysis_outputs.md").write_text(manifest, encoding="utf-8")
    print("SUMMARY\tPASS\tmodules=4\tdatasets=5\tscrna_donors=11")


if __name__ == "__main__":
    main()
