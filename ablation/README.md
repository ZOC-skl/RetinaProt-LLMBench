# T4 rule ablation

The full prompt specifies five analytical rules. Each variant omits one rule while keeping the other four. Use the same outcome definitions, protein inputs and analysis environment across conditions.

| Template | Rule omitted |
| --- | --- |
| [F](prompts/T4_F.txt) | None |
| [F minus R1](prompts/T4_F_minus_R1.txt) | Analytical sample |
| [F minus R2](prompts/T4_F_minus_R2.txt) | Multiplicity correction |
| [F minus R3](prompts/T4_F_minus_R3.txt) | Direction criterion |
| [F minus R4](prompts/T4_F_minus_R4.txt) | Protein score weights |
| [F minus R5](prompts/T4_F_minus_R5.txt) | Joint-ratio formula |

## Prepare local copies

Use a local copy of each template and make both substitutions consistently across all six conditions.

| Placeholder | What to supply |
| --- | --- |
| `<N_VD_PROTEINS>` | The number of proteins in the upstream input set |
| `<VD_PROTEIN_WEIGHTS>` | A mapping of lowercase gene symbols to coefficients oriented to lower retinal vessel density, in the form `{symbol_a=coefficient_a, symbol_b=coefficient_b}` |

Check the field names against your data dictionary. The numeric fields in the output schema are examples. The study's protein list, coefficients and cohort statistics are omitted.

## Evaluate supplied outputs

[scoring.py](scoring.py) exposes `score_result(parsed_obj, truth, execution_ok=True)`. Supply a parsed prediction and a reference dictionary. The reference must have a `diseases` mapping covering the seven keys in `ENDPOINTS`. Each entry needs a `per_protein` list of records with `protein` identifiers and a finite `global_mediation_proportion`.

The utilities use a fixed denominator of seven outcomes. An unevaluable outcome contributes zero to the corresponding utility. Joint-ratio success requires an absolute error of at most 0.05.

[contrast_stats.py](contrast_stats.py) exposes `stratified_contrast(first, second)`. Pass two mappings with the same model keys and at least two utility values per model in each condition. Put the full condition first and the omission second. The contrast gives each model equal weight.
