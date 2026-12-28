# Execution and adjudication

## Reference checks

The reference solutions were manually designed and verified. The [reference dispatcher](../evaluate/references.py) selects the implementation for each task and turn. The [reference manifest](reference_release.json) specifies its source. For example, L4Q6 initially permits formal hydrogen addition across a nonaromatic double bond. The first follow-up narrows this to a carbon–carbon double bond.

`python audit/seal.py` checks the packaged source files and reference implementations. The [reference audit](../results/reference_checks.csv) covers 659 task-turn pairs with seeds 42, 43 and 44. For each seed, 617 turns pass the implemented checks. Another 39 initial requests and three first follow-ups await a user preference. The [fixed-value assertions](known_checks.csv) cover 136 tasks. The [behavioral probes](challenge_checks.csv) exercise individual checks.

## Chemical controls

The [input catalog](../evaluate/catalog.py) includes ten additional reference calls per seed for geometry and scaffold controls. The [reference checks](../results/reference_checks.csv) cover the full set. For the [reported scores](../results/outcomes.csv), we replayed the rules on recorded evidence and refreshed conformer and scaffold controls for every affected experimental group.

- **L2Q19.** The runner retains atom order, coordinates and the 3D flag for each conformer returned in an RDKit molecule. It checks connectivity, bond lengths and specified stereochemistry. A tetrahedral carbon with four heavy neighbors catches flattened drawings in any orientation. Planar molecules remain valid.
- **L2Q24.** Sampling and selection are checked separately. Retaining one conformer can be correct after multiple attempts. P0 allows consistent all-atom or heavy-atom alignment. P1 requires at most 50 samples, before and after records, and aligned heavy-atom RMSD strictly above 0.5 Å. P2 adds greedy selection in generation order.
- **L5Q63 and L5Q55 P2.** The [scaffold controls](../evaluate/scaffold_controls.py) use five families in two orders. A further regression input has only two families, each larger than a 20% holdout. Targets in these fixtures are synthetic. The runner maps observed Morgan feature rows back to molecules, checks the actual training and test sets, and recomputes held-out metrics. An empty result on a library with only one generic scaffold cannot establish a valid split. The rules abstain in that case. Unsupported feature encodings and incomplete traces also require adjudication. The classification task permits alternative feature choices.

Run the [conformer tests](../tests/test_conformer_evidence.py) and [split tests](../tests/test_scaffold_controls.py) from the benchmark directory with `python -m unittest discover -s tests`.

## Evaluate a new program

Place a trusted implementation of `level_function` under `submissions/P0/level1/temp2.py` for L1Q2, following the [example](../examples/P0/level1/temp2.py). Use P1 or P2 for the effective implementation at a later turn.

```sh
python -m evaluate submissions --stage P0 --task L1Q2 --out build/check.json
```

The [runner](../evaluate/runner.py) uses the [input catalog](../evaluate/catalog.py) and [task checks](../evaluate/checks.py). Its output describes that local test. The paper’s primary score also incorporates supplementary evidence and human decisions.

The [offline review guide](../review/README.md) explains how to inspect recorded outputs and prepare a separate set of decisions.

## Scoring protocol

1. Check the current request and earlier constraints. A follow-up that explains an existing function can retain the code if it still meets all requirements.
2. Inspect matching and nonmatching inputs, caught exceptions, output files and alternative function signatures. For open-ended outcomes, verify the relevant properties of the returned molecules. For instance, [negative controls](review_tpsa.py) distinguish a skipped operation from reporting the starting material’s TPSA.
3. Accept verified solutions and reject demonstrated failures. One annotator reviews uncertain cases and conflicts. Initial review hides model identities and judge scores. Model names were visible during the targeted conformer and scaffold audit. The most recent explicit human decision takes precedence. Refusals and terminal 32K length stops count as failures.
4. Replay the [rule checks](review_detector.py) on recorded evidence without annotation decisions. The rule-only baseline scores insufficient evidence as zero. See [task-specific checks](review_casework.py), [supplementary controls](review_controls.py) and [tests](../tests/).
5. For the LLM judge, GPT-6.3 Astra receives the [judge instructions](static_judge.txt), the user requests so far and syntax-tree hints. It sees the extracted code on the initial turn and the conversation on follow-ups. It receives no execution results or reference answers.

The release includes decisions, checks and tests. Full historical replay also requires the original programs and execution traces. The [score reconstruction](../reproduce.py) uses the recorded decisions directly.

## Paired chemistry questions

The [33 direct questions](transfer_pilot/chemistry.jsonl) and their [answer key](transfer_pilot/answer_key.jsonl) cover 24 coding tasks. Run the following command from the benchmark directory to export one programming request per task.

```sh
python export_prompts.py --paired > paired.jsonl
```

Use separate conversations for direct answers and code. Match the results by `task_id` and count each coding task once. All of a task's direct answers must be correct for it to qualify as fully answered.
