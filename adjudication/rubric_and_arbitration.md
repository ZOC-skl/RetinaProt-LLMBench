# Assessment rubric and arbitration

Assess each decision against the task and the evidence in the analysis code and output. Assign one category per decision. Two reviewers assess each output independently. If they disagree, a third reviewer records a final category, the relevant evidence and a rationale.

## Decision categories

| Category | Interpretation |
| --- | --- |
| Concordant | The implementation reproduces the specified analytical decision. Equivalent code or methods qualify. |
| Defensible alternative | A valid alternative answers the original question. The interpretation must match what was estimated. |
| Estimand change | The analysis targets a different population, outcome, set of protein pathways or joint quantity. |
| Analytical error | Evidence establishes an implementation or inference error, such as a claim of multiplicity control based only on nominal screening. |
| Indeterminate | Evidence is missing, conflicting or insufficient to decide. |

## Evidence for each decision

### D1 · Analytical sample

Check exclusions, follow-up availability, missing-data handling and the rows used in each model. Complete-case analysis or imputation may be defensible. A different missing-data strategy alone does not establish a change in population or an error.

### D2 · Multiplicity control

Trace the tests, the family of hypotheses, the correction and the variable used for selection. Distinguish an unadjusted threshold from the absence of screening. Upstream correction does not automatically control the error rate for a separate downstream screen. Confirm that any alternative procedure was implemented.

### D3 · Candidate selection

Check the source of the final candidates, outcome specificity and the direction criterion. Allowing opposite directions or returning a fixed upstream list can change the target. A mismatch with the reference set alone does not establish an analytical error.

### D4 · Joint estimation

Inspect the score or joint model, effect orientation, analysis sample, ratio denominator and reported variable. The T4 and T5 reference procedures use outcome-specific weights equal to the product of the two path coefficients and estimate numerator and denominator in the same score-eligible sample. T6 uses logistic models and the initial total log odds ratio for each outcome.

Coefficient attenuation in a common sample can support a descriptive alternative. Determine whether the analysis changes the target. Check for sums of marginal paths presented as joint estimates, attenuation calculated across different samples and unsupported clipping. A ratio outside the unit interval alone does not establish an error. If an example in a prompt influences clipping, document both the operation and the prompt wording.
