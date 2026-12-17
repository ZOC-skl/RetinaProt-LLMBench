# RetinaProt-LLMBench

RetinaProt-LLMBench evaluates how large language models make analytical decisions in retinal proteomics. Six tasks follow a workflow from identifying variables to applying an analysis in an external cohort.

This repository provides prompt templates, scoring functions, a controlled rule ablation and a rubric for reviewing analytical decisions. The code takes **your own model predictions and reference targets** as inputs. It does not include participant data, study reference answers, experimental results or individual assessment records.

## Tasks

| Task | Analytical goal | Prompts | Python module |
| --- | --- | --- | --- |
| T1 | Identify the role of each variable | [T1](prompts/T1) | [T1.py](parsers_scorers/T1.py) |
| T2 | Test associations between retinal vessel density and plasma proteins | [T2](prompts/T2) | [T2.py](parsers_scorers/T2.py) |
| T3 | Estimate associations with incident outcomes using Cox models | [T3](prompts/T3) | [T3.py](parsers_scorers/T3.py) |
| T4 | Select candidate proteins from fixed upstream inputs | [T4](prompts/T4) | [T4.py](parsers_scorers/T4.py) |
| T5 | Design the analysis from the research question | [T5](prompts/T5) | [T5.py](parsers_scorers/T5.py) |
| T6 | Apply the workflow in an external cohort | [T6](prompts/T6) | [T6.py](parsers_scorers/T6.py) |

## Setup

Use a Python 3.10 virtual environment. From the repository root, install the dependencies and check the imports.

```sh
python -m pip install numpy==2.2.6 pandas==2.3.3 scipy==1.15.3
python -c "from parsers_scorers import T1, T2, T3, T4, T5, T6"
python -c "from ablation import scoring, contrast_stats"
```

## Using the materials

- [Prompt templates](prompts/README.md) cover prescribed and autonomous conditions. T5 also includes a background-informed condition. Fill the T4 placeholders in local copies before use.
- [Scoring guide](specification/README.md) describes the input fields, reference format and function names for each task.
- [Rule ablation](ablation/README.md) compares a full T4 prompt with five variants that each omit one analytical rule.
- [Structured assessment](adjudication/README.md) explains how to review four decisions in T4–T6 and summarize local ratings. To inspect the command-line options, run the commands below.

```sh
python adjudication/recompute_five_categories.py --help
python adjudication/recompute_two_denominators.py --help
```

The Python modules score supplied outputs and summarize ratings. They do not call model providers or execute cohort analyses. Keep local inputs and generated files outside this repository. See the article's Data availability statement for cohort access.
