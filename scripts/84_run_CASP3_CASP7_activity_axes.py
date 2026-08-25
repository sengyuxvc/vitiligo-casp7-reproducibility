#!/usr/bin/env python3
"""Frozen CASP3-CASP7 comparison and clinical-activity module analysis."""
from __future__ import annotations

import argparse
import gc
import importlib.util
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SEED = 42
RNG = np.random.default_rng(SEED)
TARGETS = ("CASP3", "CASP7")
NARROW_CHEMOKINE = {"IFNG", "STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11"}
TRM = {"CD69", "ITGAE", "CXCR6", "ZNF683", "PRDM1", "RUNX3"}


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def load_base(project_root: Path):
    path = project_root / "scripts/82_run_CASP7_mechanism_extension.py"
    spec = importlib.util.spec_from_file_location("casp7_mechanism", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def read_msigdb(path: Path) -> set[str]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    return set(next(iter(payload.values()))["geneSymbols"])


def bh(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    adjusted = values[order] * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def exact_sign_flip(values):
    values = np.asarray(values, dtype=float)
    observed = abs(values.mean())
    bit_positions = np.arange(len(values), dtype=np.uint64)
    extreme = 0
    total = 1 << len(values)
    for start in range(0, total, 65536):
        masks = np.arange(start, min(start + 65536, total), dtype=np.uint64)[:, None]
        signs = np.where(((masks >> bit_positions) & 1) == 1, 1.0, -1.0)
        permuted = np.abs((signs * values).mean(axis=1))
        extreme += int(np.count_nonzero(permuted >= observed - 1e-12))
    return extreme / total


def paired_summary(dataset, analysis, values, coverage=None):
    values = np.asarray(values, dtype=float)
    n = len(values)
    mean = values.mean()
    sd = values.std(ddof=1)
    se = sd / math.sqrt(n)
    ci = mean + stats.t.ppf([0.025, 0.975], n - 1) * se
    row = {
        "dataset": dataset,
        "analysis": analysis,
        "n_pairs": n,
        "mean_paired_difference": mean,
        "standard_deviation": sd,
        "standard_error": se,
        "ci95_lower": ci[0],
        "ci95_upper": ci[1],
        "paired_t_p_value": stats.ttest_1samp(values, 0).pvalue,
        "exact_sign_flip_p_value": exact_sign_flip(values),
        "positive_donors": int((values > 0).sum()),
        "negative_donors": int((values < 0).sum()),
    }
    if coverage:
        row.update({"genes_detected": coverage[0], "genes_frozen": coverage[1]})
    return row


def paired_differences(expression, metadata, genes):
    sample_to_value = expression.loc[list(genes)].T
    frame = metadata.merge(sample_to_value, left_on="sample_id", right_index=True, how="inner")
    rows = []
    for donor, group in frame.groupby("donor_id"):
        by_state = group.set_index("lesion_state")
        if not {"lesional", "nonlesional"}.issubset(by_state.index):
            continue
        for gene in genes:
            rows.append({
                "donor_id": donor,
                "gene": gene,
                "lesional": float(by_state.loc["lesional", gene]),
                "nonlesional": float(by_state.loc["nonlesional", gene]),
                "paired_difference": float(by_state.loc["lesional", gene] - by_state.loc["nonlesional", gene]),
            })
    return pd.DataFrame(rows)


def permutation_spearman(x, y, permutations=100000):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rank_x = stats.rankdata(x)
    rank_y = stats.rankdata(y)
    rank_x = (rank_x - rank_x.mean()) / np.linalg.norm(rank_x - rank_x.mean())
    rank_y = (rank_y - rank_y.mean()) / np.linalg.norm(rank_y - rank_y.mean())
    observed = float(rank_x @ rank_y)
    if not np.isfinite(observed):
        return observed, np.nan, "undefined_constant_input", 0
    n = len(x)
    if n <= 9:
        iterator = itertools.permutations(rank_y)
        total = math.factorial(n)
        extreme = sum(abs(rank_x @ np.asarray(perm)) >= abs(observed) - 1e-12 for perm in iterator)
        return observed, extreme / total, "exhaustive", total
    extreme = 0
    for _ in range(permutations):
        extreme += abs(rank_x @ RNG.permutation(rank_y)) >= abs(observed) - 1e-12
    return observed, (extreme + 1) / (permutations + 1), "monte_carlo", permutations


def module_scores(expression, metadata, gene_sets):
    z = expression.sub(expression.mean(axis=1), axis=0)
    z = z.div(expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    donor_rows, summary_rows = [], []
    for name, frozen in gene_sets.items():
        measured = sorted(set(frozen) & set(z.index) - set(TARGETS))
        if len(measured) < 5:
            raise RuntimeError(f"{name}: fewer than five measured genes")
        scores = z.loc[measured].mean(axis=0)
        frame = metadata.copy()
        frame["score"] = frame["sample_id"].map(scores)
        wide = frame.pivot(index="donor_id", columns="lesion_state", values="score")
        wide = wide.dropna(subset=["lesional", "nonlesional"])
        diff = wide["lesional"] - wide["nonlesional"]
        for donor, value in diff.items():
            donor_rows.append({"donor_id": donor, "module": name, "paired_difference": value})
        summary_rows.append((name, diff, (len(measured), len(frozen))))
    return pd.DataFrame(donor_rows), summary_rows


def main():
    args = arguments()
    project_root = args.project_root.resolve()
    data_root = args.data_root.resolve()
    output = args.output_dir.resolve() if args.output_dir else project_root / "results/clinical_translation"
    output.mkdir(parents=True, exist_ok=True)
    base = load_base(project_root)
    config = project_root / "config"
    gene_sets = {
        "IFNG_response": read_msigdb(config / "HALLMARK_INTERFERON_GAMMA_RESPONSE.v2025.1.Hs.json") - set(TARGETS),
        "vitiligo_chemokine_axis": NARROW_CHEMOKINE,
        "TRM_axis": TRM,
        "general_oxidative_stress": read_msigdb(config / "GOBP_RESPONSE_TO_OXIDATIVE_STRESS.v2025.1.Hs.json") - set(TARGETS),
    }
    loaders = {
        "GSE311770": base.load_gse311770,
        "GSE65127": base.load_gse65127,
        "GSE75819": base.load_gse75819,
        "GSE298871": lambda root: base.load_scrna(root, "GSE298871"),
        "GSE203262": lambda root: base.load_scrna(root, "GSE203262"),
    }

    target_donors, target_summary, gene_correlations = [], [], []
    module_donors, module_summary, module_correlations = [], [], []
    for dataset, loader in loaders.items():
        expression, metadata = loader(data_root)
        missing = set(TARGETS) - set(expression.index)
        if missing:
            raise RuntimeError(f"{dataset}: missing targets {sorted(missing)}")

        donor_targets = paired_differences(expression, metadata, TARGETS)
        donor_targets.insert(0, "dataset", dataset)
        target_donors.append(donor_targets)
        for gene, group in donor_targets.groupby("gene"):
            target_summary.append(paired_summary(dataset, gene, group.paired_difference))
        wide_targets = donor_targets.pivot(index="donor_id", columns="gene", values="paired_difference").dropna()
        rho, p_value, method, permutations = permutation_spearman(wide_targets.CASP3, wide_targets.CASP7)
        gene_correlations.append({
            "dataset": dataset, "n_pairs": len(wide_targets), "spearman_rho": rho,
            "permutation_p_value": p_value, "permutation_method": method,
            "permutations": permutations,
        })

        donor_modules, summaries = module_scores(expression, metadata, gene_sets)
        donor_modules.insert(0, "dataset", dataset)
        module_donors.append(donor_modules)
        for name, values, coverage in summaries:
            module_summary.append(paired_summary(dataset, name, values, coverage))
        casp7 = donor_targets[donor_targets.gene == "CASP7"][["donor_id", "paired_difference"]].rename(columns={"paired_difference": "CASP7_difference"})
        for name, group in donor_modules.groupby("module"):
            merged = group.merge(casp7, on="donor_id")
            rho, p_value, method, permutations = permutation_spearman(merged.CASP7_difference, merged.paired_difference)
            module_correlations.append({
                "dataset": dataset, "module": name, "n_pairs": len(merged),
                "spearman_rho": rho, "permutation_p_value": p_value,
                "permutation_method": method, "permutations": permutations,
            })
        print(f"PASS\t{dataset}\tgenes={expression.shape[0]}\tpairs={donor_targets.donor_id.nunique()}", flush=True)
        del expression, metadata
        gc.collect()

    target_summary = pd.DataFrame(target_summary)
    module_summary = pd.DataFrame(module_summary)
    module_correlations = pd.DataFrame(module_correlations)
    for dataset in loaders:
        mask = target_summary.dataset == dataset
        target_summary.loc[mask, "p_BH_targets"] = bh(target_summary.loc[mask, "exact_sign_flip_p_value"])
        mask = module_summary.dataset == dataset
        module_summary.loc[mask, "p_BH_modules"] = bh(module_summary.loc[mask, "exact_sign_flip_p_value"])
        mask = module_correlations.dataset == dataset
        valid = mask & module_correlations.permutation_p_value.notna()
        module_correlations.loc[valid, "p_BH_module_correlations"] = bh(module_correlations.loc[valid, "permutation_p_value"])

    pd.concat(target_donors, ignore_index=True).to_csv(output / "CASP3_CASP7_donor_differences.tsv", sep="\t", index=False)
    target_summary.to_csv(output / "CASP3_CASP7_cohort_results.tsv", sep="\t", index=False)
    pd.DataFrame(gene_correlations).to_csv(output / "CASP3_CASP7_donor_correlations.tsv", sep="\t", index=False)
    pd.concat(module_donors, ignore_index=True).to_csv(output / "activity_module_donor_differences.tsv", sep="\t", index=False)
    module_summary.to_csv(output / "activity_module_cohort_results.tsv", sep="\t", index=False)
    module_correlations.to_csv(output / "CASP7_activity_module_correlations.tsv", sep="\t", index=False)
    (output / "_analysis_outputs.md").write_text(
        "# Clinical-translation analysis outputs\n\n"
        "Frozen on 2026-08-19 before expression inspection. CASP3 and CASP7 use identical preprocessing. "
        "All activity-module associations are descriptive; the oxidative-stress module is general rather than melanocyte-specific.\n",
        encoding="utf-8",
    )
    print("SUMMARY\tPASS\tdatasets=5\ttargets=2\tmodules=4")


if __name__ == "__main__":
    main()
