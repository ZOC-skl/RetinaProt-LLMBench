"""Summarize locally supplied decision labels for T4, T5 and T6."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

DECISIONS=("D1","D2","D3","D4")
CATEGORIES=("Concordant","Defensible alternative","Estimand change","Analytical error","Indeterminate")
TASKS=("T4","T5","T6")
ROLES=("autonomous","control")
BOOTSTRAP_N=2000
SEED=20261110


def tables(joined):
    per_decision = (
        joined.groupby(["role", "decision", "final_category"]).size().rename("count")
        .reindex(pd.MultiIndex.from_product([ROLES, DECISIONS, CATEGORIES],
                                           names=["role", "decision", "final_category"]), fill_value=0)
        .reset_index()
    )
    per_decision["denominator"] = per_decision.groupby(["role", "decision"])["count"].transform("sum")
    per_decision["proportion"] = per_decision["count"] / per_decision["denominator"]

    packet = joined.drop_duplicates("packet").set_index("packet").sort_index()
    matrix = joined.pivot(index="packet", columns="decision", values="final_category").loc[packet.index, list(DECISIONS)]
    weights = packet.sampling_weight.to_numpy(float)
    strata = list(packet.groupby(["task", "model", "condition"]).indices.values())
    rng = np.random.default_rng(SEED)
    draws = np.concatenate([rng.choice(ix, size=(BOOTSTRAP_N, len(ix)), replace=True) for ix in strata], axis=1)
    labels = matrix.to_numpy()
    any_error = np.any(labels == "Analytical error", axis=1)
    any_change = np.any(labels == "Estimand change", axis=1)
    any_uncertain = np.any(labels == "Indeterminate", axis=1)
    run_flags = packet[["task", "model", "condition", "role", "sampling_weight"]].copy()
    run_flags["any_analytical_error"] = any_error
    run_flags["any_estimand_change"] = any_change
    run_flags["any_indeterminate"] = any_uncertain
    run_flags["all_decisions_concordant_or_defensible"] = ~(any_error | any_change | any_uncertain)

    targets = {
        **{category: (labels == category).mean(axis=1) for category in CATEGORIES},
        "Estimand change or Analytical error": np.isin(labels, ["Estimand change", "Analytical error"]).mean(axis=1),
        "Run with any analytical error": any_error,
        "Run with all decisions concordant or defensible": ~(any_error | any_change | any_uncertain),
    }
    standardized = []
    boot_by = {}
    for role in ROLES:
        for category, vector in targets.items():
            points = []
            boots = []
            for task in TASKS:
                subset = (packet.role.eq(role) & packet.task.eq(task)).to_numpy()
                task_weights = np.where(subset, weights, 0)
                weighted = task_weights * vector
                points.append(float(weighted.sum() / task_weights.sum()))
                boots.append(weighted[draws].sum(axis=1) / task_weights[draws].sum(axis=1))
            estimates = np.mean(boots, axis=0)
            point = float(np.mean(points))
            low, high = np.quantile(estimates, [0.025, 0.975])
            boot_by[(role, category)] = point, estimates
            standardized.append({"role": role, "category": category,
                                 "unit": "run" if category.startswith("Run with") else "decision",
                                 "proportion": point, "ci_low": low, "ci_high": high})
    differences = []
    for category in targets:
        a, aa = boot_by[("autonomous", category)]
        b, bb = boot_by[("control", category)]
        low, high = np.quantile(aa - bb, [0.025, 0.975])
        differences.append({"category": category, "autonomous_minus_control": a - b, "ci_low": low, "ci_high": high})
    return {
        "final_counts.csv": per_decision,
        "final_run_summary.csv": run_flags.reset_index(),
        "final_weighted.csv": pd.DataFrame(standardized),
        "final_differences.csv": pd.DataFrame(differences),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_csv", type=Path, help="Input decision table, as described in adjudication/README.md")
    parser.add_argument("output_dir", type=Path, help="Directory for local summary tables")
    args = parser.parse_args()
    decisions = pd.read_csv(args.input_csv, keep_default_na=False)
    summaries = tables(decisions)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for filename, frame in summaries.items():
        frame.to_csv(args.output_dir / filename, index=False, encoding="utf-8")


if __name__ == "__main__":
    main()
