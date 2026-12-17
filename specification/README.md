# Task inputs and scoring functions

VD means retinal vessel density. Use local copies of your own data dictionary, model predictions and reference targets.

## Task inputs

- **T1.** Give the model the dataset header and the names of the columns to classify. Keep the reference role mapping separate for scoring.
- **T2 and T3.** Supply task instructions and a data dictionary for code generation. Run any analysis of participant records in the authorized environment. For scoring, supply protein-level associations for T2 or outcome-level hazard ratios for T3.
- **T4.** Supply an upstream protein list and coefficients oriented to lower VD. For the prescribed template, set `<N_VD_PROTEINS>` to the number of proteins in this list. Use the same inputs for both prompt conditions.
- **T5.** The model designs the analysis without a supplied candidate list. The informed condition adds biological context.
- **T6.** The external analysis uses binary cardiovascular and kidney disease outcomes. Scoring takes a protein scan and separate records for each outcome.

For the prescribed T4 and T5 joint ratio, the denominator is the total log hazard ratio re-estimated in the score-eligible sample. For T6, the denominator is the initial total log odds ratio.

## Calling the scorers

The table uses the function names in the source files. The T2, T3 and T5 functions retain their original internal numbering. Use the module name to select the study task.

| Module | Function | Inputs |
| --- | --- | --- |
| [T1](../parsers_scorers/T1.py) | `score(pred, probe, canon)` | Predicted roles, target column names and a role normalizer |
| [T2](../parsers_scorers/T2.py) | `score_task3(pred, truth)` | Objects with a `results` list keyed by `protein`. Include `beta` and `significant` in each record. |
| [T3](../parsers_scorers/T3.py) | `score_task2(pred, truth)` | Objects with a `results` list keyed by `disease`. Include `logHR` or a positive `HR`. |
| [T4](../parsers_scorers/T4.py) | `score_task4(pred, truth)` | One pair of outcome records |
| [T5](../parsers_scorers/T5.py) | `score_task6(pred, truth)` | One pair of outcome records |
| [T6](../parsers_scorers/T6.py) | `score_vwas(pred, truth)` and `score_gdes(pred, truth)` | Top-level objects with `vd_proteins` for the scan, then one pair of outcome records at a time |

For T1, set the module's `ROLE_MAP` before scoring. The following example assumes you have loaded your own `role_map`, `prediction` and `target_columns`. Use the canonical labels in `T1.ROLES` for scored classes.

```python
from parsers_scorers import T1

T1.ROLE_MAP = {name.strip().lower(): role for name, role in role_map.items()}
scores = T1.score(prediction, target_columns, T1._canon_fixed)
```

T2–T6 expose `parse_result_json(text)` for tagged responses and `_normalize_final(obj)` for structured predictions. The latter returns the normalized prediction and a format label. T4–T6 use outcome records containing `per_protein` entries with a `protein` identifier and a separate `global_mediation_proportion` field for the joint ratio. Use the corresponding outcome in your local reference when comparing records.
