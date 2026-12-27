# Task data

Use [active.csv](questions_v2/active.csv) for the 338 initial requests and [followups.csv](questions_v2/followups.csv) for the scripted turns. Join on `task_id` and select the turn by `stage`. The model receives one language per conversation. English is the evaluation language. Chinese text is available for reuse.

| Level | Operation | Tasks | P1 | P2 |
| --- | --- | ---: | ---: | ---: |
| L1 | Recall an API or compute one property | 75 | 35 | 5 |
| L2 | Compose molecular operations | 69 | 58 | 9 |
| L3 | Apply chemical reasoning | 58 | 48 | 8 |
| L4 | Handle conditions and constraints | 74 | 73 | 10 |
| L5 | Design a workflow | 62 | 54 | 21 |

[Metadata](questions_v2/questions.csv) preserves the original identifiers. Select `status=active`. Openness describes the first request. O1 has a fixed goal under stated or standard conventions. O2 admits multiple valid outcomes. O3 leaves a preference unresolved. The `goal_stage` field records when a concrete target becomes available. Keep labels, rationales and future requirements out of model inputs.

## Workflow families

The [12 workflow families](workflow_families.csv) describe task selection. They include molecular characterization, ADMET screening, virtual screening, combinatorial chemistry, lead optimization, reactions, clustering and selection, QSAR and machine learning, molecular generation, file handling, stereochemistry, and rule-based filtering. The [task mapping](task_workflows.csv) is a retrospective annotation of the initial requests. Each task has one primary family based on its main objective. Additional families, separated by `|`, identify other operations explicitly requested. The labels use the P0 wording and do not use model responses or scores. They are separate from the frozen level and openness labels used in the paper. See the [workflow summaries](../results/workflows.csv) for disjoint and overlapping counts.

The [question manifest](questions_v2/release.json) and [curation history](../audit/question_review/) document the frozen question set. The dated notes inside `questions_v2` describe the question freeze. See the [evaluation guide](../audit/v2/README.md) for the scoring protocol.
