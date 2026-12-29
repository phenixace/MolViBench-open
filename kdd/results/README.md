# MolViBench results

The ranking compares 23 models on 338 initial requests. **H** combines execution tests with human adjudication of uncertain or conflicting cases. **Astra** judges every submission independently. **Astra-Adj.** uses Astra only when the rules cannot decide.

The last two columns count correct answers on the same 33 chemistry questions. A dash means the model did not take the direct test.

| Rank | Model | Passes / 338 | H (%) | Astra (%) | Astra-Adj. (%) | Direct / 33 | Via code / 33 |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Claude Opus 5 | 304 | **89.9** | 82.5 | 88.5 | — | 32 |
| 2 | Claude Opus 4.6 | 287 | **84.9** | 68.9 | 81.4 | — | 31 |
| 2 | GPT-5.6 Sol | 287 | **84.9** | 89.9 | 88.8 | — | 33 |
| 4 | GPT-6 Astra | 286 | **84.6** | 97.6 | 90.5 | — | 33 |
| 5 | GPT-5.3 Codex | 276 | **81.7** | 77.2 | 81.7 | — | 32 |
| 6 | GLM 5.4 | 272 | **80.5** | 75.4 | 81.4 | — | 30 |
| 7 | Kimi K3.1 Pro | 266 | **78.7** | 82.5 | 80.2 | — | 31 |
| 8 | Qwen4 Max | 264 | **78.1** | 75.1 | 76.6 | — | 33 |
| 9 | Kimi K2.6 | 257 | **76.0** | 78.7 | 81.7 | — | 30 |
| 10 | GPT-5.4 | 250 | **74.0** | 64.8 | 71.3 | — | 31 |
| 11 | DeepSeek V4.1 Flash | 232 | **68.6** | 68.3 | 68.3 | — | 32 |
| 12 | Qwen3.7 Plus | 219 | **64.8** | 60.7 | 65.1 | — | 30 |
| 13 | Claude Opus 5.5 | 217 | **64.2** | 70.7 | 64.8 | — | 33 |
| 13 | GPT-5.2 Codex | 217 | **64.2** | 64.5 | 65.4 | — | 30 |
| 15 | Kimi K2.5 | 206 | **60.9** | 53.8 | 58.6 | — | 23 |
| 16 | GLM 5.3 | 205 | **60.7** | 57.7 | 60.4 | — | 22 |
| 17 | MiniMax M4 | 202 | **59.8** | 67.8 | 63.3 | — | 27 |
| 18 | MiniMax M3 | 196 | **58.0** | 63.3 | 58.6 | — | 29 |
| 19 | DeepSeek V3.2 | 182 | **53.8** | 46.2 | 53.3 | — | 23 |
| 20 | MiniMax M2.5 | 147 | **43.5** | 35.2 | 39.3 | — | 23 |
| 21 | Llama 3.1 8B Instruct | 33 | **9.8** | 8.6 | 9.5 | 18 | 5 |
| 22 | ChemDFM-R 14B | 25 | **7.4** | 7.7 | 7.4 | 25 | 3 |
| 23 | Chem-R 8B | 0 | **0.0** | 0.0 | 0.0 | 14 | 0 |

[Per-task results](outcomes.csv) · [Scoring code](../reproduce.py) · [Model details](../data/models.csv) · [Reproduction guide](../README.md#reproduce-the-scores)

<details>
<summary>How to read the data</summary>

Each row identifies a model run, a task and a turn. The [model list](../data/models.csv) maps the run identifiers to display names, dates and sources.

| Scope | Selection |
| --- | --- |
| Initial requests | Use `P0` with `main=1` in the model list. Each model answers each task once. |
| Thinking mode | Pair each run marked `thinking_for` with its standard mode on the same task. |
| Follow-ups | Match `P1` and `P2` to the preceding turn on the same task and model. Use `dialogue_P0` for the separate Opus 4.6 conversations. |
| Sampling | The `temperature` runs share tasks with the Opus 4.6 baseline. |
| Chemistry | Match direct answers by `case_id` to the corresponding `qa_outputs` on first-turn programs. |

`primary` is the binary outcome. For coding tasks, `decision` records whether it came from an automatic check, an annotator or the terminal output limit. The annotator assessed uncertain and disputed submissions. The `rules` score credits verified passes. The `rule_state` field distinguishes a demonstrated failure from insufficient evidence. The independent `judge` score and rule score share the terminal output limit.

`fixed_call` measures execution on 154 fixed-goal tasks. The evaluator fixes the examples and selects a compatible input format before execution. A value of `returned` means every example completed without an uncaught exception. It includes returns of `None` and says nothing about chemical correctness. Other values identify the first failure. Seven file-writing tasks fall outside this diagnostic.

`finish` and `selected_limit` give the final attempt’s recorded stop reason and token budget where available. Only length stops could trigger a retry. `output_review` classifies incomplete or unparsable outputs. The incomplete count includes recorded length stops, code cuts and reasoning without an answer. `refusal` distinguishes empty replies from partial replies in the Opus 5.5 refusal analysis. `unmarked_input` identifies conditional programs that returned an input property without signaling an unmet condition.

</details>

<details>
<summary>How the 33 questions are scored</summary>

The [questions](../audit/transfer_pilot/chemistry.jsonl) give one or two inputs for each of 24 tasks. Each `qa_outputs` entry contains a case identifier, the argument format and either the returned value or a failure type. The [scorer](../paired_qa.py) compares each result with its [target](../audit/transfer_pilot/answer_key.jsonl). Missing answers, errors and null outputs earn zero. A full coding task includes additional tests.

Functions may accept separate arguments, a tuple, RDKit molecules, a list of SMARTS patterns or a reaction string. L2Q9–11 specify methyl substitution on benzene by default. When there are no required arguments we call the function with its defaults. The sensitivity analysis excludes these three questions for every model.

Counts, Boolean values and formulas must match in type and value. Structure comparisons use canonical isomeric SMILES and retain duplicates. Screening results can identify molecules through SMILES, records with a SMILES field or a Boolean mask aligned with the input.

</details>
