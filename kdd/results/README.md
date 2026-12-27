# Interpreting the released decisions

[Outcomes](outcomes.csv) contains 10,456 experimental positions. A position represents a configuration, task and turn within a named experiment. Identical evaluation inputs can share one decision. Counting all rows as independent programs would inflate the sample size.

| Scope | Rows | Use |
| --- | ---: | --- |
| P0 | 8,450 | Main experiment, 25 configurations by 338 tasks |
| dialogue_P0 | 268 | Fresh Claude Opus 4.6 baseline for the paired experiment |
| P1 | 804 | Three configurations by 268 first follow-ups |
| P2 | 159 | Three configurations by 53 second follow-ups |
| temperature | 676 | Two additional Claude Opus 4.6 samples |
| chemistry | 99 | Three local models by 33 direct questions on 24 fixed-goal tasks |

The [configuration key](configurations.csv) maps source identifiers to names. The `main` flag marks the 25 entries in the main table. For paired comparisons use `claude-opus-4.6` for the dialogue arm and `claude-opus-4-6` for the main baseline. GPT-6 Astra and Qwen4 Max share their first responses across both analyses. Match P1 to P0 and P2 to P1 on task and configuration before counting gains and losses.

## Fields

- `task_id`, `stage`, `openness` and optional `case_id` link each record to the [question metadata](../data/questions_v2/questions.csv) or [paired questions](../audit/v2/transfer_pilot/chemistry.jsonl).
- `primary` is the frozen binary decision. For code, `decision` indicates human adjudication, automation, or terminal length failure. An annotator resolved uncertain or disputed cases. For chemistry it describes direct-answer correctness.
- `rules` and `rule_state` describe the final rule replay. Only demonstrated passes earn one point. Inconclusive checks receive zero. The replay never changes a frozen primary decision. `judge` is the LLM judge with the common final-length rule. These fields are empty for chemistry questions.
- `finish` is the selected attempt's recorded stop reason. Unknown records lack historical metadata. `selected_limit` is the logged output budget where available. Only length stops could trigger a larger budget. The replacement was taken without comparing scores.
- `refusal` distinguishes an empty answer from a partial fragment in the Claude Opus 5.5 provider-refusal audit. A blank field elsewhere makes no claim about unrecorded causes. The provider code and OpenRouter filter category agreed on all 73 records.
- `unmarked_input` groups four diagnostics for a program returning the input property on a failed condition without signaling that the operation was skipped. It is an analysis flag, independent of the reporting denominator.
- `fixed_call` covers 3,850 initial programs on 154 fixed-goal tasks, excluding seven file tasks. Only `returned` means that all example calls returned a value other than None. This diagnostic does not determine the primary decision.

## Workflow summaries

[Workflow results](workflows.csv) use the [task mapping](../data/task_workflows.csv). The primary grouping counts each task once. Inclusive groups also count secondary memberships and can overlap. All three scores use the same initial responses within each group.

## Reading the comparisons

One annotator adjudicated uncertain or conflicting cases. Rule replay and adjudication share execution evidence. The [reference self-checks](reference_checks.csv) test reference implementations. [Version dates](timeline.csv) follow catalog identifiers or dated provider releases.
