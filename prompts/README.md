# Main prompt templates

The 13 templates below correspond to Supplementary Notes 2–14. The number in each cell identifies the note. Each link opens the prompt text.

| Task | Prescribed | Autonomous | Background-informed autonomous |
| --- | --- | --- | --- |
| T1 | [3](T1/prescribed.txt) | [2](T1/autonomous.txt) | — |
| T2 | [5](T2/prescribed.txt) | [4](T2/autonomous.txt) | — |
| T3 | [7](T3/prescribed.txt) | [6](T3/autonomous.txt) | — |
| T4 | [9](T4/prescribed.txt) | [8](T4/autonomous.txt) | — |
| T5 | [12](T5/prescribed.txt) | [10](T5/autonomous.txt) | [11](T5/informed_autonomous.txt) |
| T6 | [14](T6/prescribed.txt) | [13](T6/autonomous.txt) | — |

Prescribed prompts specify the analytical rules. Autonomous prompts leave the model to choose the analysis. The third T5 condition adds background knowledge about cardiovascular, kidney and metabolic disease.

The templates refer to data dictionaries and fixed T4 inputs. In a local copy of the prescribed T4 prompt, replace `<N_VD_PROTEINS>` with the size of the supplied protein set. Use the same upstream inputs for both T4 conditions. See [Task inputs](../specification/README.md) and [T4 rule ablation](../ablation/README.md) for details.
