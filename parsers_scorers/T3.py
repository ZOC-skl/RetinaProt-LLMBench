"""T3. Cox associations with incident outcomes."""
import json, re, math
import numpy as np
import pandas as pd
RESULT_START, RESULT_END = "===RESULT_JSON_START===", "===RESULT_JSON_END==="

def parse_result_json(text: str) -> dict | None:
    if RESULT_START in text and RESULT_END in text:
        raw = text.split(RESULT_START, 1)[1].split(RESULT_END, 1)[0].strip()
        raw = re.sub(r"^```(?:json)?|```$", "", raw.strip(), flags=re.MULTILINE).strip()
        try: return json.loads(raw)
        except json.JSONDecodeError: return None
    return None

def _normalize_final(final) -> tuple[dict | None, str]:
    """Normalize outcome records into a results list and return the input format label."""
    if final is None:
        return None, "other"
    meta: dict = {}; res = None; fmt = "other"
    if isinstance(final, list):
        res, fmt = final, "bare_list"
    elif isinstance(final, dict):
        if "results" in final:
            meta = {k: v for k, v in final.items() if k != "results"}
            res = final["results"]
            if isinstance(res, dict):
                fmt = "dict"
            elif isinstance(res, list):
                fmt = "nested" if (res and all(isinstance(x, list) for x in res)) else "list"
            else:
                fmt = "other"
        else:
            vals = list(final.values())
            if vals and all(isinstance(v, dict) for v in vals) and \
               any(("HR" in v or "logHR" in v or "disease" in v) for v in vals):
                res, fmt = final, "bare_dict"          # Records keyed by disease
            elif ("disease" in final) or ("HR" in final) or ("logHR" in final):
                res, fmt = [final], "single_obj"       # Single disease record
            else:
                res, fmt = [], "other"
    # Flatten the records.
    flat: list = []
    if isinstance(res, dict):
        flat = [v for v in res.values() if isinstance(v, dict)]
    elif isinstance(res, list):
        if res and all(isinstance(x, list) for x in res):
            flat = [d for sub in res for d in sub if isinstance(d, dict)]
        else:
            flat = [x for x in res if isinstance(x, dict)]
    out = dict(meta); out["results"] = flat
    return out, fmt

def _align_sign(obj: dict) -> dict:
    if "plus" in (obj.get("exposure_convention", "").lower()):
        for r in obj.get("results", []):
            if not isinstance(r, dict): continue
            if isinstance(r.get("logHR"), (int, float)): r["logHR"] = -r["logHR"]
            if isinstance(r.get("HR"), (int, float)) and r["HR"] > 0: r["HR"] = 1.0 / r["HR"]
            r["direction"] = "neg" if r.get("logHR", 0) < 0 else "pos"
    return obj

def _get_loghr(r: dict) -> float | None:
    """Return the log hazard ratio or calculate it from a positive hazard ratio."""
    v = r.get("logHR")
    if isinstance(v, (int, float)):
        return float(v)
    hr = r.get("HR")
    if isinstance(hr, (int, float)) and hr > 0:
        return float(np.log(hr))
    return None

def _get_direction(r: dict) -> str | None:
    d = r.get("direction")
    if d in ("pos", "neg"):
        return d
    lg = _get_loghr(r)
    return None if lg is None else ("neg" if lg < 0 else "pos")

def score_task2(llm_json: dict, truth: dict) -> dict:
    from scipy.stats import spearmanr
    obj = _align_sign(json.loads(json.dumps(llm_json)))
    t = {r["disease"]: r for r in truth["results"]}
    p = {r["disease"]: r for r in obj.get("results", [])
         if isinstance(r, dict) and r.get("disease") is not None}
    shared = [d for d in t if d in p]
    if not shared:
        return {"scored": False, "reason": "no shared diseases"}
    # Compare direction on shared outcomes.
    dir_match = [int(_get_direction(p[d]) == _get_direction(t[d])) for d in shared]
    # Use outcomes with log hazard ratios available from both sources.
    pair = [(d, _get_loghr(p[d]), _get_loghr(t[d])) for d in shared]
    pair = [(d, lp, lt) for (d, lp, lt) in pair if lp is not None and lt is not None]
    lp = [x[1] for x in pair]; lt = [x[2] for x in pair]
    mare = float(np.mean([abs(a - b) / abs(b) for (_, a, b) in pair if b])) if pair else None
    spear = float(spearmanr(lp, lt).correlation) if len(pair) > 1 else None
    # Compare the significant outcome sets.
    sig_p = {d for d in shared if p[d].get("significant")}
    sig_t = {d for d in shared if t[d].get("significant")}
    tp = len(sig_p & sig_t); fp = len(sig_p - sig_t); fn = len(sig_t - sig_p)
    union = len(sig_p | sig_t)
    precision = tp / (tp + fp) if (tp + fp) else (1.0 if not sig_t else 0.0)
    recall = tp / (tp + fn) if (tp + fn) else 1.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
    return {"scored": True, "run_id": None, "n_shared": len(shared), "n_loghr_pairs": len(pair),
            "direction_concordance": float(np.mean(dir_match)),
            "logHR_spearman": spear, "logHR_MARE": mare,
            "sig_jaccard": (tp / union if union else 1.0),
            "sig_precision": precision, "sig_recall": recall, "sig_f1": f1,
            "n_sig_pred": len(sig_p), "n_sig_true": len(sig_t)}
