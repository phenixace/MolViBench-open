# MolViBench: Evaluating LLMs on Molecular Vibe Coding

MolViBench tests whether a model can turn a chemist’s request into a working Python function. It includes 338 initial requests, 268 first follow-ups and 53 second follow-ups. The [results table](results/README.md) ranks 23 models by human-adjudicated execution and compares direct answers with computed answers on the same inputs.

## Reproduce the scores

Run from this directory with Python 3.10 or later. The [per-task results](results/outcomes.csv) supply all model decisions and program outputs for the paired chemistry questions.

```sh
python -m pip install -r requirements.txt
python reproduce.py --out build/results.json
```

The command prints the ranking and writes one report. It includes execution and judge diagnostics, paired conversations, workflow scores, the thinking-mode comparisons and a sensitivity analysis for the chemistry questions. Omit `--out` to display the ranking without writing a file.

Execution Success Rate (ESR) measures how often a program runs all examples without an uncaught exception. The report covers all 338 initial tasks, including file operations and open-ended requests. Under `diagnostics`, see `execution` for the 23 ranked models, `execution_by_level` and `execution_by_openness` for subgroup results, and `all_p0` for the same analyses including both thinking-mode runs. The ranking uses human-adjudicated execution (H).

## Inspect a candidate program

The [program archive](results/programs.jsonl.gz) contains one JSON record per coding outcome. Match it to the [scores](results/outcomes.csv) by `scope`, `configuration` and `task_id`. The reader uses the Python standard library and prints the source without executing it.

```sh
python programs.py --model claude-opus-5 --task L2Q24
python programs.py --model qwen4-max --task L2Q24 --scope P1
python programs.py --verify
```

The default scope is `P0`. Each record includes the extracted `code` and its UTF-8 `sha256`. Submitted code can contain errors. For a follow-up assessed with an earlier program, `status` is `inherited`, `source_stage` identifies that turn and `fragment` holds any partial code from the follow-up. The outcome belongs to the current turn. A null `code` indicates no program (`no_program`), a terminal output limit (`length_limit`) or an unparseable mixture of prose and source (`mixed_response`). Direct chemistry questions have no program record.

Treat generated code as untrusted. Use an isolated environment without credentials or network access for execution.

## Generate requests

[Task data](data/README.md) includes the English requests used for evaluation and Chinese translations. Each follow-up uses the actual replies from the same conversation.

```sh
python export_prompts.py --task L5Q55
python export_prompts.py > initial.jsonl
python export_prompts.py --stage P1 --history answers.jsonl > first.jsonl
python export_prompts.py --stage P2 --history answers.jsonl > second.jsonl
```

Supply the `messages` array to the model. Save one configuration and run per history file. Each JSON line needs `task_id`, `stage` and the verbatim visible `answer`. Include P0 replies for P1, and P0 and P1 replies for P2. The [generation template](generation_prompts.py) applies to all three turns.

> You may use any Python standard library module. Third-party packages are limited to rdkit, numpy, pandas, scikit-learn, matplotlib, and selfies.

## Verify references and test a program

The reference solutions were manually designed and verified. Use a fresh environment with RDKit 2025.03.3. These commands use the `build` directory created above.

```sh
export PYTHONHASHSEED=42
python audit/seal.py
python audit/verify.py build/reference_checks.csv 42 43 44
python -m unittest discover -s tests
python -m evaluate examples --task L1Q2 --out build/example.json
```

The last command runs a [molecular formula example](examples/P0/level1/temp2.py). **The runner executes Python code.** Run only trusted programs locally. Isolate untrusted code from the host, network and credentials. See the [evaluation guide](audit/README.md) for automatic checks and adjudication.

## Review submissions

Open the [English review page](review/index.html) locally to inspect the input, reference value, recorded output and candidate code. The [review guide](review/README.md) explains how to prepare a deck, save decisions and resume. Four practice submissions are included.

See the [task mapping](data/task_workflows.csv) and [workflow definitions](data/workflow_families.csv) for the 12 overlapping workflow families.

## Figures

[Figure 2](figures/overview.pdf) has an [editable diagrams.net source](figures/overview.drawio). To redraw the timeline, openness, follow-up and ranking figures from the [recorded decisions](results/outcomes.csv) and [illustrative ranking example](figures/ranking_example.json), run

```sh
python figures/kdd_charts.py build/figures
```

The [model metadata](data/models.csv) gives the source for each date. The timeline and the initial pass rates use one run per model. The script also writes `intervals.json` with the level-adjusted O1 minus O2 gap and the paired change after the first follow-up. Both use 10,000 task resamples and report 95% intervals in percentage points.

## License

The [MIT license](LICENSE) covers the project’s own code.
