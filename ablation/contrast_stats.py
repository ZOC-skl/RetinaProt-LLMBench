"""Compute T4 ablation contrasts with equal weights across model strata."""

from typing import Any

import math

import numpy as np

from scipy.stats import t

def stratified_contrast(first: dict[str, Any], second: dict[str, Any], alpha: float = .05) -> dict:
    """Independent runs in fixed equally weighted model strata; first minus second."""
    if not first or set(first) != set(second):
        raise ValueError("Both groups must contain the same nonempty fixed model panel")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie between zero and one")
    h = len(first)
    terms, differences = [], []
    denominator = 0.0
    squared_ranges = 0.0
    for model in sorted(first):
        a, b = np.asarray(first[model], dtype=float), np.asarray(second[model], dtype=float)
        if a.ndim != 1 or b.ndim != 1 or len(a) < 2 or len(b) < 2:
            raise ValueError("Each stratum requires at least two one-dimensional attempts per group")
        if not all(np.isfinite(x).all() and ((0 <= x) & (x <= 1)).all() for x in (a, b)):
            raise ValueError("Utilities must be finite values in [0,1]")
        va, vb = float(a.var(ddof=1)/len(a)), float(b.var(ddof=1)/len(b))
        terms.append(va+vb)
        differences.append(float(a.mean()-b.mean()))
        denominator += va*va/(len(a)-1)+vb*vb/(len(b)-1)
        squared_ranges += (1/len(a)+1/len(b))/(h*h)
    difference = float(np.mean(differences))
    variance = float(sum(terms)/(h*h))
    se = math.sqrt(variance)
    if se > 0 and denominator > 0:
        df = sum(terms)**2/denominator
        p = float(2*t.sf(abs(difference/se), df))
        width = float(t.ppf(1-alpha/2, df))*se
        method = "Welch-Satterthwaite fixed-model equal-weight contrast"
    else:
        df = None
        p = min(1.0, 2*math.exp(-2*difference*difference/squared_ranges))
        width = math.sqrt(squared_ranges*math.log(2/alpha)/2)
        method = "Hoeffding bounded-variable zero-empirical-variance fallback"
    return {
        "difference": difference, "standard_error": se, "degrees_of_freedom": df,
        "p_unadjusted": p, "confidence_level": 1-alpha,
        "ci_low": max(-1.0, difference-width), "ci_high": min(1.0, difference+width),
        "method": method, "fixed_model_strata": h,
    }
