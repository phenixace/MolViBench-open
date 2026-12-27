# MolViBench: Evaluating LLMs on Molecular Vibe Coding

MolViBench tests whether a model can turn a chemist’s request into a working Python function. It includes 338 initial requests, 268 first follow-ups and 53 second follow-ups. The [main results](results/scores.csv) cover 23 models in 25 configurations.

## Reproduce the scores

Run from this directory with Python 3.10 or later. The calculation uses the standard library and the [recorded decisions](results/outcomes.csv).

```sh
python reproduce.py --out build
```

Compare `build/scores.csv`, `build/diagnostics.json` and `build/workflows.csv` with the [published tables and diagnostics](results/README.md). Choose a new output directory for each run. The primary score is the fraction of requests that passed execution-based evaluation with human adjudication. The other columns report a rule-only replay and an LLM judge.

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
python -m pip install -r requirements-eval.txt
python audit/question_review/compile_v2.py --check
python audit/v2/seal.py
python audit/v2/verify.py build/reference_checks.csv 42 43 44
python -m unittest discover -s tests
python -m evaluate.v2 examples --task L1Q2 --out build/example.json
```

The last command runs a [molecular formula example](examples/P0/level1/temp2.py). **The runner executes Python code.** Run only trusted programs locally. Isolate untrusted code from the host, network and credentials. See the [evaluation guide](audit/v2/README.md) for automatic checks and adjudication.

## Review submissions

Open the [English review page](review/index.html) locally to inspect the input, reference value, recorded output and candidate code. The [review guide](review/README.md) explains how to prepare a deck, save decisions and resume. Four practice submissions are included.

See the [task mapping](data/task_workflows.csv) and [workflow definitions](data/workflow_families.csv) for the 12 overlapping workflow families.

## Figures

[Figure 2](figures/overview.pdf) has an [editable diagrams.net source](figures/overview.drawio). To redraw the timeline, openness and ranking figures from the [recorded decisions](results/outcomes.csv) and [illustrative ranking example](figures/ranking_example.json), run

```sh
python figures/kdd_charts.py build/figures
```

The [version table](results/timeline.csv) gives the source for each date.

## License

The [MIT license](LICENSE) covers the project’s own code.
