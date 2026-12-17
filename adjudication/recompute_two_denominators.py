"""Estimate category proportions among all decisions and among confirmed departures."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd


def summarize(r):
    labels = ["Concordant", "Defensible alternative", "Estimand change", "Analytical error", "Indeterminate"]
    depart = labels[1:4]
    packets = r.drop_duplicates("packet").set_index("packet").sort_index()
    matrix = r.pivot(index="packet", columns="decision", values="final_category").loc[packets.index].to_numpy()
    weights = packets.sampling_weight.to_numpy(float)
    rng = np.random.default_rng(20261110)
    strata = list(packets.groupby(["task", "model", "condition"]).indices.values())
    draw = np.concatenate([rng.choice(ix, size=(2000, len(ix)), replace=True) for ix in strata], axis=1)
    rows = []
    for role in ["autonomous", "control"]:
        distributions, point_estimates = [], []
        for category in labels:
            points, boot = [], []
            for task in ("T4", "T5", "T6"):
                w = np.where((packets.role.eq(role) & packets.task.eq(task)).to_numpy(), weights, 0)
                value = (matrix == category).mean(axis=1) * w
                points.append(value.sum() / w.sum())
                boot.append(value[draw].sum(axis=1) / w[draw].sum(axis=1))
            point_estimates.append(np.mean(points))
            distributions.append(np.mean(boot, axis=0))
        m = r[r.role.eq(role)]
        counts = Counter(m.final_category)
        denom = sum(point_estimates[1:4])
        denom_bs = sum(distributions[1:4])
        if not np.all(denom_bs > 0):
            raise ValueError("Each bootstrap sample must contain confirmed departures in both groups.")
        for i, category in enumerate(labels):
            point, bs = point_estimates[i], distributions[i]
            low, high = np.quantile(bs, [0.025, 0.975])
            rel = point / denom if category in depart else None
            dlow, dhigh = np.quantile(bs / denom_bs, [0.025, 0.975]) if category in depart else (None, None)
            rows.append({
                "Prompt condition": role.capitalize() if role == "autonomous" else "Prescribed",
                "Decision category": category, "Observed count": counts[category],
                "All decisions n": len(m), "Confirmed departures n": sum(counts[c] for c in depart),
                "All decisions (%)": 100 * point, "All 95% CI lower (%)": 100 * low,
                "All 95% CI upper (%)": 100 * high, "Among departures (%)": 100 * rel if rel is not None else None,
                "Departure 95% CI lower (%)": 100 * dlow if dlow is not None else None,
                "Departure 95% CI upper (%)": 100 * dhigh if dhigh is not None else None,
            })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_csv", type=Path, help="Input decision table, as described in adjudication/README.md")
    parser.add_argument("output_csv", type=Path, help="CSV file for the two-denominator summary")
    args = parser.parse_args()
    if args.input_csv.resolve() == args.output_csv.resolve():
        parser.error("The input and output paths must differ.")
    summary = summarize(pd.read_csv(args.input_csv, keep_default_na=False))
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.output_csv, index=False, encoding="utf-8")


if __name__ == "__main__":
    main()
