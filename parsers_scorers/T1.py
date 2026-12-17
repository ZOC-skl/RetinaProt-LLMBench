"""T1. Variable-role identification."""
import re
import numpy as np

ROLES = ['id', 'exposure', 'covariate', 'outcome_event', 'outcome_time', 'prevalent_exclude', 'protein']
CANON = set(ROLES) | {'other'}
_ROLE_SYN = {'id': 'id', 'identifier': 'id', 'eid': 'id', 'key': 'id', 'subject_id': 'id', 'participant_id': 'id', 'exposure': 'exposure', 'vd': 'exposure', 'vessel_density': 'exposure', 'predictor': 'exposure', 'treatment': 'exposure', 'independent_variable': 'exposure', 'retinal_vessel_density': 'exposure', 'covariate': 'covariate', 'confounder': 'covariate', 'adjustment': 'covariate', 'demographic': 'covariate', 'clinical': 'covariate', 'covariates': 'covariate', 'control': 'covariate', 'outcome_event': 'outcome_event', 'event': 'outcome_event', 'incident': 'outcome_event', 'disease_event': 'outcome_event', 'status': 'outcome_event', 'outcome': 'outcome_event', 'disease_outcome': 'outcome_event', 'incident_event': 'outcome_event', 'outcome_time': 'outcome_time', 'time': 'outcome_time', 'followup': 'outcome_time', 'follow_up': 'outcome_time', 'survival_time': 'outcome_time', 'time_to_event': 'outcome_time', 'duration': 'outcome_time', 'follow_up_time': 'outcome_time', 'prevalent_exclude': 'prevalent_exclude', 'prevalent': 'prevalent_exclude', 'prevalence': 'prevalent_exclude', 'baseline_disease': 'prevalent_exclude', 'exclude': 'prevalent_exclude', 'prior_disease': 'prevalent_exclude', 'baseline_prevalent': 'prevalent_exclude', 'protein': 'protein', 'mediator': 'protein', 'biomarker': 'protein', 'olink': 'protein', 'feature': 'protein', 'marker': 'protein', 'proteomic': 'protein', 'plasma_protein': 'protein', 'other': 'other'}
_ROLE_KEYWORDS = [('protein', ('protein', 'olink', 'proteomic', 'plasma proteomic')), ('id', ('identifier', 'participant id', 'subject id', 'eid', 'unique id')), ('exposure', ('exposure', 'vessel density', 'vessel-density', 'retinal microvascular', 'retinal vessel')), ('prevalent_exclude', ('prevalent', 'baseline-disease', 'baseline disease', 'already had', 'pre-existing', 'prior history', 'history of disease', 'at baseline', 'baseline prevalence')), ('outcome_time', ('follow-up', 'followup', 'follow up', 'time-to-event', 'time to event', 'survival time', 'person-time', 'person time', 'time variable', 'duration')), ('outcome_event', ('incident', 'outcome event', 'event indicator', 'disease status', 'status indicator', '0/1', 'occurrence', 'onset', 'event', 'outcome')), ('covariate', ('covariate', 'confounder', 'demographic', 'deprivation', 'adjustment', 'confounding'))]

def _canon_orig(r):
    if not isinstance(r, str):
        return None
    s = r.strip().lower()
    key = re.sub('[\\s\\-]+', '_', s)
    hit = _ROLE_SYN.get(key) or _ROLE_SYN.get(key.split('_')[0])
    if hit:
        return hit
    for (canon, kws) in _ROLE_KEYWORDS:
        if any((k in s for k in kws)):
            return canon
    return key
_TIME_CUE = ('follow', 'time', 'survival', 'duration', 'person time')
_EVENT_CUE = ('incident', 'event', 'status', 'onset', 'occurrence', 'outcome')
_PREV_CUE = ('prevalent', 'baseline disease', 'baseline status', 'status flag', 'pre existing', 'prior history', 'history of disease', 'comorbid', 'exclusion', 'already had')
_COV_CUE = ('covariate', 'confounder', 'demographic', 'deprivation', 'adjustment', 'confounding')

def _canon_fixed(r):
    """Canonicalise the role the model DECLARED (head before em-dash/colon).
    Disambiguates outcome time-vs-event by a TIME cue taking priority over the generic
    'outcome/event' token (fixes 'outcome follow-up time'->event). Falls back to the
    full-string parser only when the declared head carries no role cue."""
    if not isinstance(r, str):
        return None
    head = re.split('\\s*[—–]\\s*|\\s+-\\s+|[:;\\(]', r.strip())[0]
    h = ' ' + re.sub('[\\-_/]+', ' ', head.strip().lower()) + ' '
    if any((k in h for k in ('protein', 'olink', 'proteomic'))):
        return 'protein'
    if ' identifier' in h or ' id ' in h or 'participant id' in h or (' eid' in h):
        return 'id'
    if 'exposure' in h or 'vessel density' in h or 'retinal' in h or ('predictor' in h):
        return 'exposure'
    if any((' ' + k in h or h.strip().startswith(k) for k in _TIME_CUE)):
        return 'outcome_time'
    if any((k in h for k in _PREV_CUE)):
        return 'prevalent_exclude'
    if any((k in h for k in _EVENT_CUE)):
        return 'outcome_event'
    if any((k in h for k in _COV_CUE)):
        return 'covariate'
    return _canon_orig(r)

def pred_roles(pred, canon):
    out = {}
    if not isinstance(pred, dict):
        return out
    roles = pred.get('roles')
    if isinstance(roles, dict):
        for (k, v) in roles.items():
            cr = canon(v)
            if cr:
                out[str(k).strip().lower()] = cr
    for a in pred.get('assignments') or []:
        if isinstance(a, dict) and a.get('variable') is not None:
            cr = canon(a.get('role'))
            if cr:
                out[str(a['variable']).strip().lower()] = cr
    prots = pred.get('proteins')
    if isinstance(prots, list):
        for p in prots:
            if p is None:
                continue
            k = str(p).strip().lower()
            if k and k not in out:
                out[k] = 'protein'
    return out

def score(pred, probe, canon):
    probe = [str(c).strip().lower() for c in probe]
    assigned = pred_roles(pred, canon)
    tr = {c: ROLE_MAP[c] for c in probe}
    pr = {c: assigned.get(c) for c in probe}
    per = {}
    for r in ROLES:
        tp = sum((1 for c in probe if tr[c] == r and pr[c] == r))
        fp = sum((1 for c in probe if tr[c] != r and pr[c] == r))
        fn = sum((1 for c in probe if tr[c] == r and pr[c] != r))
        prec = tp / (tp + fp) if tp + fp else 1.0 if fn == 0 else 0.0
        rec = tp / (tp + fn) if tp + fn else 1.0
        per[r] = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    macro = float(np.mean([per[r] for r in ROLES]))
    special = [c for c in probe if tr[c] != 'protein']
    sp_acc = sum((1 for c in special if pr[c] == tr[c])) / len(special) if special else None
    acc = sum((1 for c in probe if pr[c] == tr[c])) / len(probe)
    return (per, macro, sp_acc, acc)
