"""T2. Retinal vessel density and protein associations."""
import json, re, math
import numpy as np
import pandas as pd
RESULT_START, RESULT_END = "===RESULT_JSON_START===", "===RESULT_JSON_END==="

def parse_result_json(text: str) -> dict | None:
    if RESULT_START in text and RESULT_END in text:
        raw = text.split(RESULT_START, 1)[1].split(RESULT_END, 1)[0].strip()
        raw = re.sub(r"^```(?:json)?|```$", "", raw.strip(), flags=re.MULTILINE).strip()
        try:
            obj = json.loads(raw)
        except json.JSONDecodeError:
            return None
        # Only accept objects or arrays so a lone delimiter in generated code cannot count as a result.
        return obj if isinstance(obj, (dict, list)) else None
    return None

def _normalize_final(final):
    """Normalize protein records into a results list and return the input format label."""
    if final is None:
        return None, "other"
    meta = {}; res = None; fmt = "other"
    if isinstance(final, list):
        res, fmt = final, "bare_list"
    elif isinstance(final, dict):
        if "results" in final:
            meta = {k: v for k, v in final.items() if k != "results"}
            res = final["results"]
            if isinstance(res, dict): fmt = "dict"
            elif isinstance(res, list):
                fmt = "nested" if (res and all(isinstance(x, list) for x in res)) else "list"
            else: fmt = "other"
        else:
            vals = list(final.values())
            if vals and all(isinstance(v, dict) for v in vals) and \
               any(("beta" in v or "protein" in v or "p" in v) for v in vals):
                res, fmt = final, "bare_dict"
            elif ("protein" in final) or ("beta" in final):
                res, fmt = [final], "single_obj"
            else:
                res, fmt = [], "other"
    flat = []
    if isinstance(res, dict):
        # Use the mapping key when the protein identifier is missing.
        for k, v in res.items():
            if isinstance(v, dict):
                vv = dict(v); vv.setdefault("protein", k); flat.append(vv)
    elif isinstance(res, list):
        if res and all(isinstance(x, list) for x in res):
            flat = [d for sub in res for d in sub if isinstance(d, dict)]
        else:
            flat = [x for x in res if isinstance(x, dict)]
    out = dict(meta); out["results"] = flat
    return out, fmt

def _align_sign(obj: dict) -> dict:
    """Orient effect estimates to increasing vessel density before comparison."""
    conv = (obj.get("exposure_convention", "") or "").lower()
    flip = any(k in conv for k in ("minus", "low", "decr", "lower", "-1sd", "_1sd_dec"))
    if flip:
        for r in obj.get("results", []):
            if not isinstance(r, dict): continue
            if isinstance(r.get("beta"), (int, float)): r["beta"] = -r["beta"]
            r["direction"] = "neg" if (r.get("beta", 0) or 0) < 0 else "pos"
    return obj

def _get_beta(r: dict):
    v = r.get("beta")
    return float(v) if isinstance(v, (int, float)) else None

def _get_direction(r: dict):
    d = r.get("direction")
    if d in ("pos", "neg"): return d
    b = _get_beta(r)
    return None if b is None else ("neg" if b < 0 else "pos")

def score_task3(llm_json: dict, truth: dict) -> dict:
    from scipy.stats import spearmanr
    obj = _align_sign(json.loads(json.dumps(llm_json)))
    t = {r["protein"]: r for r in truth["results"] if isinstance(r, dict) and r.get("protein") is not None}
    p = {r["protein"]: r for r in obj.get("results", [])
         if isinstance(r, dict) and r.get("protein") is not None}
    shared = [pr for pr in t if pr in p]
    if not shared:
        return {"scored": False, "reason": "no shared proteins"}

    # Correlate all paired estimates. Compute relative errors for significant reference proteins.
    pair = [(pr, _get_beta(p[pr]), _get_beta(t[pr])) for pr in shared]
    pair = [(pr, bp, bt) for (pr, bp, bt) in pair if bp is not None and bt is not None]
    bp = [x[1] for x in pair]; bt = [x[2] for x in pair]
    beta_spear = float(spearmanr(bp, bt).correlation) if len(pair) > 1 else None
    sig_pairs = [(pr, a, b) for (pr, a, b) in pair if t[pr].get("significant") and b]
    beta_mare_sig = float(np.mean([abs(a - b) / abs(b) for (_, a, b) in sig_pairs])) if sig_pairs else None

    # Compare signs for proteins significant in both sets.
    both_sig = [pr for pr in shared if p[pr].get("significant") and t[pr].get("significant")]
    dir_match = [int(_get_direction(p[pr]) == _get_direction(t[pr])) for pr in both_sig]
    dir_conc = float(np.mean(dir_match)) if dir_match else None

    # Compare significant sets over the shared protein panel.
    sig_t = {pr for pr in shared if t[pr].get("significant")}
    sig_p = {pr for pr in shared if p[pr].get("significant")}
    tp = len(sig_p & sig_t); fp = len(sig_p - sig_t); fn = len(sig_t - sig_p)
    union = len(sig_p | sig_t)
    precision = tp / (tp + fp) if (tp + fp) else (1.0 if not sig_t else 0.0)
    recall = tp / (tp + fn) if (tp + fn) else 1.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0

    n_tested_pred = len(p); n_tested_true = truth.get("n_proteins_tested") or len(t)
    n_sig_pred_all = sum(1 for r in p.values() if r.get("significant"))
    n_sig_true_all = sum(1 for r in t.values() if r.get("significant"))
    return {"scored": True, "run_id": None,
            "n_shared": len(shared), "n_beta_pairs": len(pair),
            "n_tested_pred": n_tested_pred, "n_tested_true": n_tested_true,
            "beta_spearman": beta_spear, "beta_MARE_sig": beta_mare_sig,
            "direction_concordance": dir_conc,
            "sig_jaccard": (tp / union if union else 1.0),
            "sig_precision": precision, "sig_recall": recall, "sig_f1": f1,
            "n_sig_pred": n_sig_pred_all, "n_sig_true": n_sig_true_all,
            "positive_rate_pred": (n_sig_pred_all / n_tested_pred) if n_tested_pred else None,
            "positive_rate_true": (n_sig_true_all / n_tested_true) if n_tested_true else None}
