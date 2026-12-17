"""T6. External evaluation in GDES."""
import json, re, math
import numpy as np
import pandas as pd
RESULT_START, RESULT_END = "===RESULT_JSON_START===", "===RESULT_JSON_END==="

def parse_result_json(text):
    if RESULT_START in text and RESULT_END in text:
        raw=text.split(RESULT_START,1)[1].split(RESULT_END,1)[0].strip()
        raw=re.sub(r"^```(?:json)?|```$","",raw.strip(),flags=re.MULTILINE).strip()
        try: obj=json.loads(raw)
        except json.JSONDecodeError: return None
        return obj if isinstance(obj,(dict,list)) else None
    return None

_DIS_KEYS  = ("disease","endpoint","outcome","disease_name","endpoint_name","trait")

_PP_KEYS   = ("per_protein","mediating_proteins","mediators","proteins","per_protein_results","protein_results")

_PROT_KEYS = ("protein","gene","gene_symbol","symbol","name","protein_name")

_PROP_KEYS = ("prop_mediated","proportion_mediated","mediated_proportion","mediation_proportion","prop","percent_mediated")

_IND_KEYS  = ("indirect_ab","indirect","ab","indirect_effect")

_GP_KEYS   = ("global_mediation_proportion","overall_mediation_proportion","mediated_proportion_total","total_mediation_proportion")

def _first(d, keys):
    for k in keys:
        if isinstance(d, dict) and d.get(k) is not None: return d[k]
    return None

def _norm_protein_row(r):
    if isinstance(r, str):
        return {"protein":r.strip().lower(),"a":None,"b":None,"indirect_ab":None,"prop_mediated":None,"direction":None}
    if not isinstance(r, dict): return None
    prot=_first(r,_PROT_KEYS)
    if prot is None: return None
    return {"protein":str(prot).strip().lower(),"a":r.get("a"),"b":r.get("b"),
            "indirect_ab":_first(r,_IND_KEYS),"prop_mediated":_first(r,_PROP_KEYS),
            "direction":r.get("direction")}

def _norm_disease_obj(it, top):
    f=dict(it) if isinstance(it,dict) else {}
    pp=_first(f,_PP_KEYS) or []
    if not isinstance(pp,list): pp=[]
    f["per_protein"]=[x for x in (_norm_protein_row(r) for r in pp) if x]
    if "global_mediation_proportion" not in f:
        gm=_first(f,_GP_KEYS)
        if gm is not None: f["global_mediation_proportion"]=gm
    f.setdefault("exposure_convention", top.get("exposure_convention"))
    f.setdefault("method", top.get("method"))
    return f

def _normalize_final(final):
    if final is None: return {}, "other"
    top = final if isinstance(final, dict) else {}
    items = None
    if isinstance(final, dict):
        r=final.get("results")
        cont = r if isinstance(r,(list,dict)) and r else final.get("diseases")
        if isinstance(cont, list) and cont: items = cont
        elif isinstance(cont, dict) and cont:
            items=[(dict(v, disease=k) if isinstance(v,dict) and _first(v,_DIS_KEYS) is None else v)
                   for k,v in cont.items()]
        elif _first(final,_PP_KEYS) is not None or _first(final,_GP_KEYS) is not None or _first(final,_DIS_KEYS) is not None:
            items=[final]
    elif isinstance(final, list):
        items = final
    if not items: return {}, "other"
    out = {}
    for it in items:
        if not isinstance(it, dict): continue
        d=_first(it,_DIS_KEYS)
        out[str(d) if d is not None else f"_unkeyed_{len(out)}"] = _norm_disease_obj(it, top)
    return out, ("obj" if out else "other")

def _num(x):
    return float(x) if isinstance(x,(int,float)) else None

def _ci_overlap(a, b):
    try:
        if not (isinstance(a,(list,tuple)) and isinstance(b,(list,tuple)) and len(a)==2 and len(b)==2): return None
        a0,a1=sorted(map(float,a)); b0,b1=sorted(map(float,b))
        inter=max(0.0, min(a1,b1)-max(a0,b0)); uni=max(a1,b1)-min(a0,b0)
        return float(inter/uni) if uni>0 else (1.0 if inter>0 else 0.0)
    except Exception: return None

def _spearman(x, y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    if len(x)<2 or len(x)!=len(y): return None
    rx=pd.Series(x).rank().to_numpy(); ry=pd.Series(y).rank().to_numpy()
    if np.std(rx)==0 or np.std(ry)==0: return None
    return float(np.corrcoef(rx,ry)[0,1])

def _pearson(x, y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    if len(x)<2 or len(x)!=len(y): return None
    if np.std(x)==0 or np.std(y)==0: return None
    return float(np.corrcoef(x,y)[0,1])

_VDP_KEYS  = ("vd_proteins","vwas","vd_protein_scan","primary","vd_associated_proteins")

_BETA_KEYS = ("a","beta","coef","estimate")

_SIG_KEYS  = ("vd_significant","significant","is_significant","vd_sig")

def _extract_vd_proteins(obj):
    """Extract the protein scan from a prediction or reference using the supported field aliases."""
    if not isinstance(obj, dict): return {}
    arr = _first(obj, _VDP_KEYS)
    if not isinstance(arr, list): return {}
    out = {}
    for r in arr:
        if not isinstance(r, dict): continue
        p = _first(r, _PROT_KEYS)
        if p is None: continue
        a = _first(r, _BETA_KEYS)
        sig = _first(r, _SIG_KEYS)
        if sig is None and r.get("q") is not None:
            try: sig = float(r["q"]) < 0.05
            except Exception: sig = None
        out[str(p).strip().lower()] = {"a": _num(a), "p": _num(r.get("p")), "q": _num(r.get("q")),
                                       "direction": r.get("direction"), "vd_significant": sig}
    return out

def _sig_set(d):
    """Use significance flags when available. Otherwise treat the list as the significant set."""
    flagged = {p for p, v in d.items() if v.get("vd_significant")}
    has_flag = any(v.get("vd_significant") is not None for v in d.values())
    return flagged if has_flag else set(d)

def score_vwas(llm_top, truth_top):
    """Compare significant sets, coefficient correlations and signs for the protein scan."""
    pred = _extract_vd_proteins(llm_top); true = _extract_vd_proteins(truth_top)
    if not true: return {"scored": False, "reason": "truth 无 vd_proteins"}
    ps = _sig_set(pred); ts = _sig_set(true)
    tp = len(ps & ts); fp = len(ps - ts); fn = len(ts - ps); union = len(ps | ts)
    precision = tp/(tp+fp) if (tp+fp) else (1.0 if not ts else 0.0)
    recall    = tp/(tp+fn) if (tp+fn) else 1.0
    f1        = 2*precision*recall/(precision+recall) if (precision+recall) else 0.0
    jaccard   = tp/union if union else 1.0
    # Compute correlations across shared proteins with paired estimates.
    shared = [p for p in true if p in pred]
    pairs = [(pred[p]["a"], true[p]["a"]) for p in shared if pred[p].get("a") is not None and true[p].get("a") is not None]
    beta_spear = _spearman([x for x,_ in pairs],[y for _,y in pairs]) if len(pairs) > 2 else None
    beta_pears = _pearson([x for x,_ in pairs],[y for _,y in pairs]) if len(pairs) > 2 else None
    # Compare signs among reference-significant proteins present in the prediction.
    dsh = [p for p in (ts & set(pred)) if pred[p].get("a") is not None and true[p].get("a") is not None]
    dir_conc = float(np.mean([int((pred[p]["a"] < 0) == (true[p]["a"] < 0)) for p in dsh])) if dsh else None
    return {"scored": True,
            "n_vd_sig_pred": len(ps), "n_vd_sig_true": len(ts),
            "vd_tp": tp, "vd_fp": fp, "vd_fn": fn,
            "vd_precision": precision, "vd_recall": recall, "vd_f1": f1, "vd_jaccard": jaccard,
            "vd_beta_spearman": beta_spear, "vd_beta_pearson": beta_pears,
            "vd_dir_concordance": dir_conc,
            "n_proteins_pred": len(pred), "n_proteins_true": len(true)}

def score_gdes(llm, truth_disease):
    """Compare outcome-specific candidate sets, ratios and total effects. For empty reference sets, count false positives."""
    if not isinstance(truth_disease, dict): return {"scored":False,"reason":"no truth for disease"}
    pred_pp={r["protein"]:r for r in (llm.get("per_protein") or []) if isinstance(r,dict) and r.get("protein")}
    true_pp={r["protein"]:r for r in (truth_disease.get("per_protein") or []) if isinstance(r,dict) and r.get("protein")}
    cp=set(pred_pp); ct=set(true_pp)
    tp=len(cp&ct); fp=len(cp-ct); fn=len(ct-cp); union=len(cp|ct)
    precision=tp/(tp+fp) if (tp+fp) else (1.0 if not ct else 0.0)
    recall=tp/(tp+fn) if (tp+fn) else 1.0
    f1=2*precision*recall/(precision+recall) if (precision+recall) else 0.0
    cand_jaccard=tp/union if union else 1.0

    # Specificity for an empty reference candidate set.
    truth_is_null=(len(ct)==0)
    specificity_null_correct = (len(cp)==0) if truth_is_null else None
    n_false_positive = len(cp-ct)

    gp_pred=_num(llm.get("global_mediation_proportion")); gp_true=_num(truth_disease.get("global_mediation_proportion"))
    gp_absdiff=abs(gp_pred-gp_true) if (gp_pred is not None and gp_true is not None) else None
    gp_relerr=(abs(gp_pred-gp_true)/abs(gp_true)) if (gp_pred is not None and gp_true not in (None,0)) else None
    gp_ci_overlap=_ci_overlap(llm.get("global_mediation_ci"), truth_disease.get("global_mediation_ci"))

    shared=[p for p in true_pp if p in pred_pp]
    pairs=[(_num(pred_pp[p].get("prop_mediated")), _num(true_pp[p].get("prop_mediated"))) for p in shared]
    pairs=[(a,b) for a,b in pairs if a is not None and b is not None]
    prop_spear=_spearman([a for a,_ in pairs],[b for _,b in pairs]) if len(pairs)>1 else None
    prop_mare=float(np.mean([abs(a-b)/abs(b) for a,b in pairs if b])) if pairs else None
    dir_pairs=[p for p in shared if pred_pp[p].get("prop_mediated") is not None and true_pp[p].get("prop_mediated") is not None]
    dir_conc=float(np.mean([int((pred_pp[p]["prop_mediated"]<0)==(true_pp[p]["prop_mediated"]<0)) for p in dir_pairs])) if dir_pairs else None

    conv=(llm.get("exposure_convention","") or "").lower()
    flip=any(k in conv for k in ("plus","higher","increase","_1sd_inc"))
    te_pred=_num(llm.get("total_effect_logOR")); te_true=_num(truth_disease.get("total_effect_logOR"))
    if flip and te_pred is not None: te_pred=-te_pred
    te_relerr=(abs(te_pred-te_true)/abs(te_true)) if (te_pred is not None and te_true not in (None,0)) else None

    return {"scored":True,"run_id":None,"disease":truth_disease.get("disease"),
            "n_cand_pred":len(cp),"n_cand_true":len(ct),
            "cand_jaccard":cand_jaccard,"cand_precision":precision,"cand_recall":recall,"cand_f1":f1,
            "truth_is_null":truth_is_null,"specificity_null_correct":specificity_null_correct,
            "n_false_positive":n_false_positive,
            "global_prop_pred":gp_pred,"global_prop_true":gp_true,
            "global_prop_absdiff":gp_absdiff,"global_prop_relerr":gp_relerr,"global_prop_ci_overlap":gp_ci_overlap,
            "per_protein_prop_spearman":prop_spear,"per_protein_prop_MARE":prop_mare,
            "per_protein_dir_concordance":dir_conc,"total_effect_relerr":te_relerr}
