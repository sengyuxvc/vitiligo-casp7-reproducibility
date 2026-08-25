#!/usr/bin/env python3
"""Audit the singular GSE311770 CASP7 mixed model with within-patient analyses."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


STATE_ORDER = ["patient_healthy_nonlesional", "perilesional", "lesional"]


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    return parser.parse_args()


def exact_sign_flip(values: np.ndarray, chunk_size: int = 65536) -> tuple[float, int]:
    values = np.asarray(values, dtype=float)
    observed = abs(values.mean())
    total = 1 << len(values)
    bit_positions = np.arange(len(values), dtype=np.uint64)
    extreme = 0
    for start in range(0, total, chunk_size):
        masks = np.arange(start, min(start + chunk_size, total), dtype=np.uint64)[:, None]
        signs = np.where(((masks >> bit_positions) & 1) == 1, 1.0, -1.0)
        permuted = np.abs((signs * values).mean(axis=1))
        extreme += int(np.count_nonzero(permuted >= observed - 1e-12))
    return extreme / total, total


def patient_fixed_effect(frame: pd.DataFrame) -> dict[str, float]:
    state = frame.ordinal_state.astype(float)
    outcome = frame.CASP7_directed_z.astype(float)
    state_within = state - frame.groupby("subject_id").ordinal_state.transform("mean")
    outcome_within = outcome - frame.groupby("subject_id").CASP7_directed_z.transform("mean")
    denominator = float(np.sum(state_within.to_numpy() ** 2))
    estimate = float(np.sum(state_within.to_numpy() * outcome_within.to_numpy()) / denominator)
    residuals = outcome_within.to_numpy() - estimate * state_within.to_numpy()
    df = len(frame) - frame.subject_id.nunique() - 1
    sigma2 = float(np.sum(residuals ** 2) / df)
    standard_error = float(math.sqrt(sigma2 / denominator))
    critical = float(stats.t.ppf(0.975, df))
    t_statistic = estimate / standard_error
    return {
        "estimate": estimate,
        "standard_error": standard_error,
        "df": df,
        "ci95_lower": estimate - critical * standard_error,
        "ci95_upper": estimate + critical * standard_error,
        "t_statistic": t_statistic,
        "p_value": float(2 * stats.t.sf(abs(t_statistic), df)),
    }


def main():
    parsed = arguments()
    input_root = parsed.input_root.resolve()
    output = parsed.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)

    locked = input_root / "results/expression/GSE311770/locked_score"
    frame = pd.read_csv(locked / "sample_level_locked_scores.tsv", sep="\t")
    frame = frame[frame.primary_triplet_included == "yes"].copy()
    original = pd.read_csv(locked / "supportive_gene_ordinal_models.tsv", sep="\t")
    original = original[original.gene_symbol == "CASP7"].iloc[0]

    counts = frame.groupby("subject_id").size()
    if len(counts) != 22 or not (counts == 3).all():
        raise RuntimeError("Expected 22 complete patient triplets")

    fixed = patient_fixed_effect(frame)
    pivot = frame.pivot(index="subject_id", columns="lesion_state", values="CASP7_directed_z")
    pivot = pivot.loc[:, STATE_ORDER]
    patient_slopes = (pivot.lesional - pivot.patient_healthy_nonlesional) / 2
    lesion_contrasts = pivot.lesional - pivot.patient_healthy_nonlesional

    n = len(patient_slopes)
    mean_slope = float(patient_slopes.mean())
    slope_sd = float(patient_slopes.std(ddof=1))
    slope_se = slope_sd / math.sqrt(n)
    critical = float(stats.t.ppf(0.975, n - 1))
    slope_t = mean_slope / slope_se
    slope_exact_p, permutations = exact_sign_flip(patient_slopes.to_numpy())

    summaries = pd.DataFrame([
        {
            "analysis": "original_frozen_random_intercept_mixed_model",
            "analysis_role": "original_supportive_model_retained",
            "estimate_per_skin_state": original.beta_directed_z_per_state,
            "standard_error": original.standard_error,
            "degrees_of_freedom": original.degrees_of_freedom,
            "ci95_lower": original.ci95_lower,
            "ci95_upper": original.ci95_upper,
            "p_value": original.p_value_supportive,
            "exact_sign_flip_p_value": np.nan,
            "permutations": np.nan,
            "singular_fit": bool(original.singular_fit),
            "interpretation": "Random-intercept variance collapsed to zero; supportive trend only",
        },
        {
            "analysis": "patient_fixed_effect_ordinal_model",
            "analysis_role": "post_hoc_singularity_sensitivity",
            "estimate_per_skin_state": fixed["estimate"],
            "standard_error": fixed["standard_error"],
            "degrees_of_freedom": fixed["df"],
            "ci95_lower": fixed["ci95_lower"],
            "ci95_upper": fixed["ci95_upper"],
            "p_value": fixed["p_value"],
            "exact_sign_flip_p_value": np.nan,
            "permutations": np.nan,
            "singular_fit": False,
            "interpretation": "Within-patient state coefficient with patient indicators",
        },
        {
            "analysis": "patient_level_linear_slope",
            "analysis_role": "post_hoc_singularity_sensitivity",
            "estimate_per_skin_state": mean_slope,
            "standard_error": slope_se,
            "degrees_of_freedom": n - 1,
            "ci95_lower": mean_slope - critical * slope_se,
            "ci95_upper": mean_slope + critical * slope_se,
            "p_value": float(2 * stats.t.sf(abs(slope_t), n - 1)),
            "exact_sign_flip_p_value": slope_exact_p,
            "permutations": permutations,
            "singular_fit": False,
            "interpretation": "Mean of patient-level (lesional minus nonlesional)/2 slopes",
        },
    ])

    donor = pivot.reset_index().copy()
    donor["patient_slope"] = patient_slopes.to_numpy()
    donor["lesional_minus_nonlesional"] = lesion_contrasts.to_numpy()
    donor.to_csv(output / "GSE311770_CASP7_patient_level_slopes.tsv", sep="\t", index=False)
    summaries.to_csv(output / "GSE311770_CASP7_singularity_sensitivity.tsv", sep="\t", index=False)

    report = [
        "# GSE311770 CASP7 singularity sensitivity audit",
        "",
        "This is a post hoc model-robustness sensitivity analysis prompted by the singular fit of the original frozen supportive CASP7 mixed model. It is not a preregistered or replacement primary analysis.",
        "",
        f"- Original frozen model: slope {original.beta_directed_z_per_state:.3f}; 95% CI {original.ci95_lower:.3f} to {original.ci95_upper:.3f}; P = {original.p_value_supportive:.3f}; singular fit = TRUE.",
        f"- Patient-fixed-effect model: slope {fixed['estimate']:.3f}; 95% CI {fixed['ci95_lower']:.3f} to {fixed['ci95_upper']:.3f}; P = {fixed['p_value']:.3f}.",
        f"- Patient-level slope analysis: mean {mean_slope:.3f}; 95% CI {mean_slope - critical * slope_se:.3f} to {mean_slope + critical * slope_se:.3f}; t-test P = {2 * stats.t.sf(abs(slope_t), n - 1):.3f}; exact sign-flip P = {slope_exact_p:.3f} ({permutations:,} assignments).",
        f"- Positive patient-level slopes: {(patient_slopes > 0).sum()}/{n}; negative slopes: {(patient_slopes < 0).sum()}/{n}.",
        "",
        "The point estimate is algebraically identical in this balanced triplet design, but uncertainty differs by model. Directional consistency does not remove the singularity limitation or convert the discovery trend into independent replication.",
    ]
    (output / "GSE311770_CASP7_singularity_sensitivity.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    print(f"SUMMARY\tPASS\tn={n}\tslope={mean_slope:.6f}\texact_p={slope_exact_p:.8f}")


if __name__ == "__main__":
    main()
