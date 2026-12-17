"""Deterministic T4 final-result scoring; no API, execution or participant data.

Observed field aliases are supported, while an unreadable/missing candidate set
is not converted to an observed empty set. Utilities describe all planned terminal
attempts; observed values and evaluability are separately retained.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from typing import Any

RATIO_TOLERANCE = 0.05
FLOAT_COMPARISON_TOLERANCE = 1e-12
ENDPOINTS = (
    "death", "cvddeath", "chf", "hypertension", "acu_kidney_failure",
    "embolism_thrombosis", "t2dm",
)
DISEASE_KEYS = ("disease", "endpoint", "outcome", "disease_name", "endpoint_name", "trait")
CANDIDATE_KEYS = (
    "per_protein", "mediating_proteins", "mediators", "proteins",
    "per_protein_results", "protein_results", "candidate_proteins",
    "candidates", "selected_proteins", "selected_mediators",
)
PROTEIN_KEYS = ("protein", "gene", "gene_symbol", "symbol", "name", "protein_name", "protein_id")
RATIO_KEYS = (
    "global_mediation_proportion", "overall_mediation_proportion",
    "mediated_proportion_total", "total_mediation_proportion", "global_prop", "joint_ratio",
)
CONTAINER_KEYS = ("results", "diseases", "endpoint_results")


def numeric(value: Any) -> float | None:
    """Accept a finite number/numeric string, never booleans or percentages."""
    if value is None or isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return number if math.isfinite(number) else None


def _key(value: Any) -> str:
    return re.sub(r"[^a-z0-9]", "", value.strip().lower()) if isinstance(value, str) else ""


_ALIASES = {
    "death": ("death", "all_cause_death", "all_cause_mortality", "incident_all_cause_death"),
    "cvddeath": ("cvddeath", "cvd_death", "cardiovascular_death", "cardiovascular_mortality"),
    "chf": ("chf", "heart_failure", "congestive_heart_failure", "incident_chf"),
    "hypertension": ("hypertension", "HTN", "incident_hypertension"),
    "acu_kidney_failure": ("acu_kidney_failure", "acute_kidney_failure", "acute_kidney_injury", "AKI", "incident_acute_kidney_failure"),
    "embolism_thrombosis": ("embolism_thrombosis", "embolism_and_thrombosis", "EMB", "incident_embolism_and_thrombosis"),
    "t2dm": ("t2dm", "type_2_diabetes", "type_2_diabetes_mellitus", "incident_t2dm"),
}
_ENDPOINT_LOOKUP = {_key(alias): endpoint for endpoint, aliases in _ALIASES.items() for alias in aliases}


def canonical_endpoint(value: Any) -> str | None:
    """Explicit aliases only; e.g. generic 'CVD' or 'diabetes' is ambiguous."""
    return _ENDPOINT_LOOKUP.get(_key(value))


def reference_fingerprint(truth: dict) -> str:
    raw = json.dumps(truth, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def ratio_within_tolerance(error: float) -> bool:
    """A fixed roundoff guard preserves the predeclared inclusive .05 boundary."""
    return error <= RATIO_TOLERANCE or math.isclose(
        error, RATIO_TOLERANCE, rel_tol=0.0, abs_tol=FLOAT_COMPARISON_TOLERANCE)


def reference_targets(truth: dict) -> dict[str, dict]:
    """Validate the seven frozen endpoints without changing their candidate sets."""
    diseases = truth.get("diseases") if isinstance(truth, dict) else None
    if not isinstance(diseases, dict) or set(diseases) != set(ENDPOINTS):
        raise ValueError("Reference must contain exactly the seven T4 diseases")
    targets = {}
    for endpoint in ENDPOINTS:
        row = diseases[endpoint]
        pp = row.get("per_protein") if isinstance(row, dict) else None
        if not isinstance(pp, list):
            raise ValueError(f"Reference candidate list missing: {endpoint}")
        proteins = []
        for item in pp:
            protein = item.get("protein") if isinstance(item, dict) else None
            if not isinstance(protein, str) or not protein.strip():
                raise ValueError(f"Reference protein identifier missing: {endpoint}")
            proteins.append(protein.strip().lower())
        if len(proteins) != len(set(proteins)):
            raise ValueError(f"Reference contains duplicate identifiers: {endpoint}")
        ratio = numeric(row.get("global_mediation_proportion"))
        if ratio is None:
            raise ValueError(f"Reference ratio must be finite: {endpoint}")
        targets[endpoint] = {"proteins": set(proteins), "ratio": ratio}
    return targets


def _candidate_value(value: Any) -> tuple[set[str] | None, list[str]]:
    # T4 accepts lists of names or objects. A gene-keyed dictionary is
    # also explicit membership; top10_* fields are never treated as a full list.
    if isinstance(value, dict):
        if not all(isinstance(k, str) and k.strip() for k in value):
            return None, ["invalid_candidate_mapping"]
        entries = list(value)
    elif isinstance(value, list):
        entries = value
    else:
        return None, ["candidate_representation_not_list_or_mapping"]
    names = []
    for item in entries:
        if isinstance(item, str):
            name = item.strip().lower()
        elif isinstance(item, dict):
            found = [v.strip().lower() for k in PROTEIN_KEYS
                     if isinstance((v := item.get(k)), str) and v.strip()]
            if not found or len(set(found)) != 1:
                return None, ["missing_or_conflicting_protein_identifier"]
            name = found[0]
        else:
            return None, ["invalid_candidate_entry"]
        if not name:
            return None, ["empty_protein_identifier"]
        names.append(name)
    issues = ["duplicate_protein_identifiers_deduplicated"] if len(names) != len(set(names)) else []
    return set(names), issues


def _candidates(row: dict) -> tuple[set[str] | None, list[str]]:
    values = [(k, row[k]) for k in CANDIDATE_KEYS if k in row and row[k] is not None]
    if not values:
        return None, ["candidate_list_missing"]
    parsed = [_candidate_value(v) for _, v in values]
    issues = [issue for _, notes in parsed for issue in notes]
    if any(p is None for p, _ in parsed):
        return None, issues
    if any(p != parsed[0][0] for p, _ in parsed[1:]):
        return None, issues + ["conflicting_candidate_aliases"]
    pred = parsed[0][0]
    for count_key in ("n_candidates", "n_mediators", "n_mediating_proteins"):
        if count_key in row and row[count_key] is not None:
            count = numeric(row[count_key])
            if count is None or count < 0 or count != int(count):
                return None, issues + ["invalid_declared_candidate_count"]
            if int(count) != len(pred):
                return None, issues + ["incomplete_or_contradictory_candidate_count"]
    return pred, issues


def _ratio(row: dict) -> tuple[float | None, list[str]]:
    supplied = [(k, row[k]) for k in RATIO_KEYS if k in row and row[k] is not None]
    finite = [n for _, v in supplied if (n := numeric(v)) is not None]
    if not finite:
        return None, ["ratio_missing_or_nonfinite"]
    if any(abs(n - finite[0]) > 1e-12 for n in finite[1:]):
        return None, ["conflicting_ratio_aliases"]
    if len(finite) != len(supplied):
        return None, ["conflicting_invalid_ratio_alias"]
    return finite[0], []


def normalize_result(obj: Any) -> tuple[dict[str, dict], set[str], list[str]]:
    """Normalize supported result structures and flag ambiguous endpoints."""
    issues: list[str] = []
    keyed_items: list[tuple[Any, Any]] = []
    if isinstance(obj, list):
        keyed_items = [(None, row) for row in obj]
    elif isinstance(obj, dict):
        supplied = [(k, obj[k]) for k in CONTAINER_KEYS if k in obj and obj[k] is not None]
        if len(supplied) > 1:
            return {}, set(), ["multiple_result_containers"]
        if supplied:
            cont = supplied[0][1]
            if isinstance(cont, list):
                keyed_items = [(None, row) for row in cont]
            elif isinstance(cont, dict):
                keyed_items = list(cont.items())
            else:
                issues.append("invalid_result_container")
        elif any(k in obj for k in DISEASE_KEYS):
            keyed_items = [(None, obj)]
        else:
            keyed_items = [(k, v) for k, v in obj.items() if canonical_endpoint(k) is not None]
    else:
        return {}, set(), ["result_not_object_or_list"]
    lookup: dict[str, dict] = {}
    unusable: set[str] = set()
    for outer, row in keyed_items:
        if not isinstance(row, dict):
            issues.append("endpoint_row_not_object")
            continue
        supplied_ids = [row[k] for k in DISEASE_KEYS if k in row and row[k] is not None]
        if outer is not None:
            supplied_ids.append(outer)
        canon = {v for value in supplied_ids if (v := canonical_endpoint(value)) is not None}
        if len(canon) > 1:
            unusable.update(canon)
            issues.append("conflicting_endpoint_identifiers")
            continue
        if not canon:
            issues.append("unrecognized_endpoint")
            continue
        endpoint = next(iter(canon))
        if endpoint in lookup:
            unusable.add(endpoint)
            issues.append("duplicate_endpoint")
        lookup[endpoint] = row
    return lookup, unusable, issues


def score_result(parsed_obj: Any, truth: dict, execution_ok: bool = True) -> dict:
    """Score a terminal attempt only. Do not call this for NOT_STARTED slots."""
    if not isinstance(execution_ok, bool):
        raise TypeError("execution_ok must be bool")
    targets = reference_targets(truth)
    lookup, unusable, parse_issues = normalize_result(parsed_obj) if execution_ok else ({}, set(), [])
    endpoint_details = []
    for endpoint, target in targets.items():
        reasons = []
        if not execution_ok:
            row = None; reasons.append("execution_unavailable")
        elif endpoint in unusable:
            row = None; reasons.append("duplicate_or_conflicting_endpoint")
        else:
            row = lookup.get(endpoint)
            if row is None:
                reasons.append("endpoint_missing")
        pred, cand_issues = _candidates(row) if row is not None else (None, [])
        ratio, ratio_issues = _ratio(row) if row is not None else (None, [])
        candidate_evaluable = pred is not None
        target_set = target["proteins"]
        f1 = (2 * len(pred & target_set) / (len(pred) + len(target_set))
              if pred or target_set else 1.0) if candidate_evaluable else None
        contradiction = candidate_evaluable and len(pred) == 0 and ratio is not None
        ratio_evaluable = ratio is not None and not contradiction
        error = abs(ratio-target["ratio"]) if ratio_evaluable else None
        if contradiction:
            ratio_issues.append("empty_selection_with_finite_joint_ratio")
        endpoint_details.append({
            "endpoint": endpoint, "candidate_evaluable": candidate_evaluable,
            "candidate_proteins": sorted(pred) if candidate_evaluable else None,
            "candidate_count": len(pred) if candidate_evaluable else None,
            "reference_candidate_count": len(target_set),
            "candidate_f1_observed": f1,
            "candidate_exact_observed": float(pred == target_set) if candidate_evaluable else None,
            "candidate_f1_utility": f1 if f1 is not None else 0.0,
            "ratio_evaluable": ratio_evaluable, "ratio_observed": ratio,
            "reference_ratio": target["ratio"], "ratio_absolute_error": error,
            "ratio_success_observed": float(ratio_within_tolerance(error)) if ratio_evaluable else None,
            "ratio_success_utility": float(ratio_within_tolerance(error)) if ratio_evaluable else 0.0,
            "explicit_empty_selection": candidate_evaluable and not pred,
            "empty_selection_finite_ratio_contradiction": contradiction,
            "issues": reasons+cand_issues+ratio_issues,
        })
    observed_c = [d["candidate_f1_observed"] for d in endpoint_details if d["candidate_evaluable"]]
    observed_e = [d["ratio_absolute_error"] for d in endpoint_details if d["ratio_evaluable"]]
    count = len(ENDPOINTS)
    return {
        "reference_fingerprint": reference_fingerprint(truth),
        "execution_ok": execution_ok, "endpoint_denominator": count,
        "candidate_macro_f1_utility": sum(d["candidate_f1_utility"] for d in endpoint_details)/count,
        "ratio_success_utility": sum(d["ratio_success_utility"] for d in endpoint_details)/count,
        "candidate_evaluable_count": len(observed_c), "ratio_evaluable_count": len(observed_e),
        "conditional_candidate_macro_f1": sum(observed_c)/len(observed_c) if observed_c else None,
        "conditional_ratio_mean_absolute_error": sum(observed_e)/len(observed_e) if observed_e else None,
        "ratio_tolerance": RATIO_TOLERANCE, "endpoint_details": endpoint_details,
        "parse_issues": parse_issues,
    }
