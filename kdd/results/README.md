# Interpreting the released decisions

[Outcomes](outcomes.csv) contains 10,456 experimental positions. A position represents a configuration, task and turn within a named experiment. Identical evaluation inputs can share one decision. Counting all rows as independent programs would inflate the sample size.

| Scope | Rows | Use |
| --- | ---: | --- |
| P0 | 8,450 | 23 models on 338 tasks, plus two thinking runs on the same tasks |
| dialogue_P0 | 268 | Fresh Claude Opus 4.6 baseline for the paired experiment |
| P1 | 804 | Three models by 268 first follow-ups |
| P2 | 159 | Three models by 53 second follow-ups |
| temperature | 676 | Two additional Claude Opus 4.6 samples |
| chemistry | 99 | Three local models by 33 direct questions on 24 fixed-goal tasks |

## Selecting responses

The [configuration key](configurations.csv) maps source identifiers to names. The [model ranking](scores.csv) and [workflow scores](workflows.csv) use P0 rows with `main=1`, one run per model (23 × 338 = 7,774 responses). For Claude Opus 4.6 and DeepSeek V3.2 the ranking uses standard mode.

The two extra P0 runs have a `thinking_for` value pointing to their standard-mode ID. The [thinking comparison](thinking.csv) pairs each response with its standard-mode counterpart on the same task. A gain means only thinking mode passed. A loss means only standard mode passed. Rates are percentages.

The top-level first-turn statistics in [diagnostics.json](diagnostics.json) use the 23 ranked models. The `conditional_ranking` block pairs Claude Opus 5 and GPT-6 Astra on the same conditional tasks. The `all_p0` block covers all 8,450 first responses, including the 676 additional thinking responses. It gives the pass rates, agreement between the judge and adjudication, negative-branch checks and fixed-call diagnostic. The latter uses only the 154 eligible tasks in each run.

For the dialogue comparison use `claude-opus-4.6` for the dialogue arm and `claude-opus-4-6` for the main baseline. GPT-6 Astra and Qwen4 Max share their first responses across both analyses. Match P1 to P0 and P2 to P1 on task and configuration before counting gains and losses.

## Fields

- `task_id`, `stage`, `openness` and optional `case_id` link each record to the [question metadata](../data/questions.csv) or [paired questions](../audit/transfer_pilot/chemistry.jsonl).
- `primary` is the frozen binary decision. For code, `decision` indicates human adjudication, automation, or terminal length failure. An annotator resolved uncertain or disputed cases. For chemistry it describes direct-answer correctness.
- `rules` and `rule_state` describe the final rule replay. Only demonstrated passes earn one point. Inconclusive checks receive zero. The same rule-only checks apply across experimental groups. Human decisions and judge votes do not enter the rule score. `judge` is the LLM judge with the common final-length rule. These fields are empty for chemistry questions.
- `finish` is the selected attempt's recorded stop reason. Unknown records lack historical metadata. `selected_limit` is the logged output budget where available. Only length stops could trigger a larger budget. The replacement was taken without comparing scores.
- `output_review` records manual inspection of incomplete or unparsable programs. The values are `code_cut`, `no_answer_after_think` and `syntax_error`. A blank means no such annotation. In `scores.csv`, `length` counts recorded length stops only. The paper's `Inc.` column corresponds to `incomplete`, which counts rows with `finish=length` or either of the first two review labels.
- `refusal` distinguishes an empty answer from a partial fragment in the Claude Opus 5.5 provider-refusal audit. A blank field elsewhere makes no claim about unrecorded causes. The provider code and OpenRouter filter category agreed on all 73 records.
- `unmarked_input` groups four diagnostics for a program returning the input property on a failed condition without signaling that the operation was skipped. It is an analysis flag, independent of the reporting denominator.
- `fixed_call` records execution on 3,850 initial responses to 154 fixed-goal tasks. Seven tasks that write files are excluded because the diagnostic uses a read-only sandbox. The runner compiles the code and calls `level_function` with positional arguments in the supplied order. A status of `returned` means that every call completed normally, including calls that returned `None` or caught an exception internally. Any other recorded status identifies the first failure. Blank cells fall outside the cohort.

For RQ2, use the top-level `execution` and `execution_by_level` fields in `diagnostics.json` (3,542 rows). The appendix uses `all_p0.execution` to include both thinking runs (3,850 rows). ESR is the percentage of submissions with status `returned`. The comparison uses the same submissions for human-adjudicated evaluation and Astra-adjudicated evaluation. The latter uses the judge label only when the rules report insufficient evidence.

## Direct answers and program outputs

The [direct questions](../audit/transfer_pilot/chemistry.jsonl) give one or two specific inputs for each of 24 tasks. The [program records](qa_program_outputs.jsonl) contain one result per ranked model and input (23 × 33). They come from the same first-turn functions as the main evaluation. The [scorer](../paired_qa.py) matches each `case_id` to its [answer key](../audit/transfer_pilot/answer_key.jsonl). A correct result earns one point. Errors, null outputs and missing programs earn zero. Whole-task decisions use additional tests and are scored separately.

The `binding` field records how the function takes its inputs. Most accept positional arguments directly. Other functions take a tuple, RDKit molecules at the listed zero-based positions, a list of SMARTS values or a reaction string with the indicated arrow. L2Q9–11 ask for methyl substitution on benzene by default. Functions with no mandatory parameters use their defaults. The others receive benzene. Columns ending in `_excluding_benzene` omit these three questions from both sides of the comparison.

The scorer compares Boolean values, counts and formulas by type and value. For structures it compares canonical isomeric SMILES and preserves multiplicity. Screening results can identify the selected molecules through SMILES, records with a SMILES field or an input-aligned Boolean mask.

The [per-model table](qa_comparison.csv) counts correct direct responses from the chemistry scope in `outcomes.csv` and correct program results. Blank direct-answer cells mean the model was evaluated only through code.

## Workflow summaries

[Workflow results](workflows.csv) use the [task mapping](../data/task_workflows.csv). The primary grouping counts each task once. Inclusive groups also count secondary memberships and can overlap. All three scores use the same initial responses within each group.

## Reading the comparisons

One annotator adjudicated uncertain or conflicting cases. Rule replay and adjudication share execution evidence. The [reference self-checks](reference_checks.csv) test reference implementations. [Model release dates](timeline.csv) follow catalog identifiers or dated provider releases.
