# Structured assessment of T4–T6

Two reviewers independently classify four analytical decisions in each sampled output. A third reviewer resolves disagreements. See the [assessment rubric](rubric_and_arbitration.md) for the categories and evidence required.

## Input table

Both scripts accept a local UTF-8 CSV containing one row per decision. Each packet represents one output and must have exactly one row for each decision D1–D4. Supply the following columns.

| Column | Meaning |
| --- | --- |
| `packet` | Unique identifier for an output, shared across its four decisions |
| `task` | `T4`, `T5` or `T6` |
| `model` | Model identifier |
| `condition` | Prompt condition used to define the sampling stratum |
| `role` | `autonomous` or `control` for prescribed prompts |
| `sampling_weight` | Positive inverse sampling probability for the packet |
| `decision` | `D1`, `D2`, `D3` or `D4` |
| `final_category` | One of the five category names in the rubric |

Keep the task, model, condition, role and weight constant within a packet. Include both roles in each task, and use separate conditions for the two roles. The scripts weight packets within tasks and give equal weight to T4, T5 and T6. Bootstrap resampling keeps all four decisions for a packet together.

## Local summaries

From the repository root, replace the example input and destination paths with your own. Use a new output location outside the repository.

```sh
python adjudication/recompute_five_categories.py ../private/decisions.csv ../private/tables
python adjudication/recompute_two_denominators.py ../private/decisions.csv ../private/proportions.csv
```

The [first script](recompute_five_categories.py) writes decision counts, packet flags, weighted summaries and differences between roles. The [second script](recompute_two_denominators.py) estimates proportions among all decisions and among confirmed departures. Confirmed departures comprise defensible alternatives, estimand changes and analytical errors. Conditional estimates require a positive departure denominator in both groups in every bootstrap sample.
