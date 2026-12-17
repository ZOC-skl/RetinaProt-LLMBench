"""T4. Candidate selection with fixed inputs."""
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
    """Normalize an outcome list, an outcome mapping or one record. Return the mapping and its format label."""
    if final is None: return {}, "other"
    top = final if isinstance(final, dict) else {}
    items = None
    if isinstance(final, dict):
        r=final.get("results")
        cont = r if isinstance(r,(list,dict)) and r else final.get("diseases")
        if isinstance(cont, list) and cont: items = cont              # List of outcome records
        elif isinstance(cont, dict) and cont:                         # Records keyed by outcome
            items=[(dict(v, disease=k) if isinstance(v,dict) and _first(v,_DIS_KEYS) is None else v)
                   for k,v in cont.items()]
        elif _first(final,_PP_KEYS) is not None or _first(final,_GP_KEYS) is not None or _first(final,_DIS_KEYS) is not None:
            items=[final]                                             # Single outcome record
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

def score_task4(llm, truth_disease):
    """Compare candidate sets, joint ratios, protein-specific estimates and total effects for one outcome."""
    from scipy.stats import spearmanr
    if not isinstance(truth_disease, dict): return {"scored":False,"reason":"no truth for disease"}
    pred_pp={r["protein"]:r for r in (llm.get("per_protein") or []) if isinstance(r,dict) and r.get("protein")}
    true_pp={r["protein"]:r for r in (truth_disease.get("per_protein") or []) if isinstance(r,dict) and r.get("protein")}
    cp=set(pred_pp); ct=set(true_pp)
    tp=len(cp&ct); fp=len(cp-ct); fn=len(ct-cp); union=len(cp|ct)
    precision=tp/(tp+fp) if (tp+fp) else (1.0 if not ct else 0.0)
    recall=tp/(tp+fn) if (tp+fn) else 1.0
    f1=2*precision*recall/(precision+recall) if (precision+recall) else 0.0
    cand_jaccard=tp/union if union else 1.0

    gp_pred=_num(llm.get("global_mediation_proportion")); gp_true=_num(truth_disease.get("global_mediation_proportion"))
    gp_absdiff=abs(gp_pred-gp_true) if (gp_pred is not None and gp_true is not None) else None
    gp_relerr=(abs(gp_pred-gp_true)/abs(gp_true)) if (gp_pred is not None and gp_true not in (None,0)) else None
    gp_ci_overlap=_ci_overlap(llm.get("global_mediation_ci"), truth_disease.get("global_mediation_ci"))

    shared=[p for p in true_pp if p in pred_pp]
    pairs=[(_num(pred_pp[p].get("prop_mediated")), _num(true_pp[p].get("prop_mediated"))) for p in shared]
    pairs=[(a,b) for a,b in pairs if a is not None and b is not None]
    prop_spear=float(spearmanr([a for a,_ in pairs],[b for _,b in pairs]).correlation) if len(pairs)>1 else None
    prop_mare=float(np.mean([abs(a-b)/abs(b) for a,b in pairs if b])) if pairs else None
    dir_pairs=[p for p in shared if pred_pp[p].get("prop_mediated") is not None and true_pp[p].get("prop_mediated") is not None]
    dir_conc=float(np.mean([int((pred_pp[p]["prop_mediated"]<0)==(true_pp[p]["prop_mediated"]<0)) for p in dir_pairs])) if dir_pairs else None

    conv=(llm.get("exposure_convention","") or "").lower()
    flip=any(k in conv for k in ("plus","higher","increase","_1sd_inc"))
    te_pred=_num(llm.get("total_effect_logHR")); te_true=_num(truth_disease.get("total_effect_logHR"))
    if flip and te_pred is not None: te_pred=-te_pred
    te_relerr=(abs(te_pred-te_true)/abs(te_true)) if (te_pred is not None and te_true not in (None,0)) else None

    return {"scored":True,"run_id":None,"disease":truth_disease.get("disease"),
            "n_cand_pred":len(cp),"n_cand_true":len(ct),
            "cand_jaccard":cand_jaccard,"cand_precision":precision,"cand_recall":recall,"cand_f1":f1,
            "global_prop_pred":gp_pred,"global_prop_true":gp_true,
            "global_prop_absdiff":gp_absdiff,"global_prop_relerr":gp_relerr,"global_prop_ci_overlap":gp_ci_overlap,
            "per_protein_prop_spearman":prop_spear,"per_protein_prop_MARE":prop_mare,
            "per_protein_dir_concordance":dir_conc,"total_effect_relerr":te_relerr}
