# Execution and adjudication

## Reference checks

The reference solutions were manually designed and verified. The [reference dispatcher](../evaluate/references.py) selects the implementation for each task and turn. The [reference manifest](reference_release.json) specifies its source. For example, L4Q6 initially permits formal hydrogen addition across a nonaromatic double bond. The first follow-up narrows this to a carbon–carbon double bond.

`python audit/seal.py` checks the packaged source files and reference implementations against the manifest. The [reference checks](reference_checks.csv) cover 659 task-turn pairs at each of three seeds (42, 43 and 44). At every seed, the references pass all 617 turns with a specified target. The other 39 initial requests and three first follow-ups require a user preference before their outputs can be checked. The [fixed-value assertions](known_checks.csv) cover 136 tasks. The [behavioral probes](challenge_checks.csv) exercise individual checks.

## Chemical controls

The [input catalog](../evaluate/catalog.py) includes controls for molecular geometry, stereochemistry, clustering and scaffold splits.

- **L2Q19.** The runner retains atom order, coordinates and the 3D flag for each conformer returned in an RDKit molecule. It checks connectivity, bond lengths and specified stereochemistry. A tetrahedral carbon with four heavy neighbors catches flattened drawings in any orientation. Planar molecules remain valid.
- **L2Q24.** Sampling and selection are checked separately. Retaining one conformer can be correct after multiple attempts. P0 allows consistent all-atom or heavy-atom alignment. P1 requires at most 50 samples, before and after records, and aligned heavy-atom RMSD strictly above 0.5 Å. P2 adds greedy selection in generation order.
- **L3Q35 and L3Q36.** The tests distinguish enantiomers, diastereomers and identical structures, including meso compounds and reordered SMILES. Reflection reverses tetrahedral configurations and preserves double-bond geometry. The initial tests include E/Z isomers. The follow-up focuses on fully specified tetrahedral configurations.
- **L5Q37.** The checks verify complete cluster membership and a maximum-QED representative in every cluster. For single, complete and average linkage, any sequence of merges at the current minimum distance is valid. Inconclusive searches go to review. P1 retains the original groups and representatives. P2 requires three nonempty clusters and a reproducible partition.
- **L5Q63 and L5Q55 P2.** The [scaffold controls](../evaluate/scaffold_controls.py) use five families in two orders. A further regression input has only two families, each larger than a 20% holdout. Targets in these fixtures are synthetic. The runner maps observed Morgan feature rows back to molecules, checks the actual training and test sets, and recomputes held-out metrics. When a generic Murcko representation merges benzene and pyridine into one scaffold, L5Q63 permits an empty result for that library. The runner then checks the split on two distinct generic scaffolds with five molecules each, in both input orders. Unsupported feature encodings and incomplete traces also require adjudication. The classification task permits alternative feature choices.

Run the [conformer tests](../tests/test_conformer_evidence.py) and [split tests](../tests/test_scaffold_controls.py) from the benchmark directory with `python -m unittest discover -s tests`.

## Evaluate a new program

Place a trusted implementation of `level_function` under `submissions/P0/level1/temp2.py` for L1Q2, following the [example](../examples/P0/level1/temp2.py). Use P1 or P2 for the effective implementation at a later turn.

```sh
python -m evaluate submissions --stage P0 --task L1Q2 --out build/check.json
```

The [input adapter](../evaluate/interfaces.py) uses the task and the submitted function to choose a single calling convention for all examples before execution. For instance, a function may accept an RDKit molecule in place of a SMILES string.

The [runner](../evaluate/runner.py) uses the [input catalog](../evaluate/catalog.py) and [task checks](../evaluate/checks.py). Its output describes that local test. The paper’s primary score also incorporates supplementary evidence and human decisions.

The macOS [execution diagnostic](positional_check.py) exposes `measure(task, code, terminal=False)` for an extracted first-turn program. It returns the execution status and the number of completed calls before the first error or zero on timeout. Each program has a private cache and each example has a separate working directory. A normal return counts even if an output file is missing or the chemical result is incorrect. Use `terminal=True` for a final output-limit failure. The aggregate ESR calculation in `reproduce.py` uses the released statuses and runs without the macOS sandbox.

The [offline review guide](../review/README.md) explains how to inspect recorded outputs and prepare a separate set of decisions.

## Scoring protocol

1. Check the current request and earlier constraints. A follow-up that explains an existing function can retain the code if it still meets all requirements.
2. Inspect matching and nonmatching inputs, caught exceptions, output files and alternative function signatures. For open-ended outcomes, verify the relevant properties of the returned molecules. For instance, [negative controls](review_tpsa.py) distinguish a skipped operation from reporting the starting material’s TPSA.
3. Accept verified solutions and reject demonstrated failures. One annotator reviews uncertain cases and conflicts. Initial review hides model identities and judge scores. Targeted checks may expose model identities. Explicit human decisions take precedence. Refusals and terminal 32K length stops count as failures.
4. Replay the [rule checks](review_detector.py) on recorded evidence without annotation decisions. The rule-only baseline scores insufficient evidence as zero. See [task-specific checks](review_casework.py), [supplementary controls](review_controls.py) and [tests](../tests/).
5. For the LLM judge, GPT-6.3 Astra receives the [judge instructions](static_judge.txt), the user requests so far and syntax-tree hints. It sees the extracted code on the initial turn and the conversation on follow-ups. It receives no execution results or reference answers.

The [score reconstruction](../reproduce.py) uses the recorded decisions. Repeating an execution check requires the program and its inputs.

## Paired chemistry questions

The [33 direct questions](transfer_pilot/chemistry.jsonl) and their [answer key](transfer_pilot/answer_key.jsonl) cover 24 coding tasks. Run the following command from the benchmark directory to export one programming request per task.

```sh
python export_prompts.py --paired > paired.jsonl
```

Use separate conversations for direct answers and code. Each question has a `case_id` and links to a coding request by `task_id`. For each question, [paired_qa.py](../paired_qa.py) compares the program output on that input with the answer key. A task with several questions contributes one result per question.
