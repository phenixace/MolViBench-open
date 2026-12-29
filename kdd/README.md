# MolViBench: Evaluating LLMs on Molecular Vibe Coding

MolViBench tests whether a model can turn a chemist’s request into a working Python function. It includes 338 initial requests, 268 first follow-ups and 53 second follow-ups. The [main results](results/scores.csv) include one row per model for 23 models. A [paired comparison](results/thinking.csv) tests thinking mode on the same 338 requests for Claude Opus 4.6 and DeepSeek V3.2.

## Reproduce the scores

Run from this directory with Python 3.10 or later. The calculation uses the standard library and the [recorded decisions](results/outcomes.csv).

```sh
python reproduce.py --out build
```

Compare `build/scores.csv`, `build/thinking.csv`, `build/diagnostics.json` and `build/workflows.csv` with the [published tables and diagnostics](results/README.md). Choose a new output directory for each run. The primary score is the fraction of requests that passed execution-based evaluation with human adjudication. The other columns report a rule-only replay and an LLM judge.

Model and workflow scores use 7,774 initial responses. The main execution diagnostic covers 3,542 responses from the same 23 models on 154 fixed-goal tasks. Appendix comparisons include two additional thinking runs. Execution Success Rate (ESR) measures how often the program compiles and completes every example without an uncaught exception. Any return value, including `None`, counts. Task-specific checks and human adjudication determine the primary score separately.

### Direct chemistry answers and program outputs

For RQ3, compare answers on the same 33 inputs with RDKit installed. Run the following command after creating `build` above.

```sh
python paired_qa.py --out build/qa_comparison.csv
```

The [comparison](results/qa_comparison.csv) scores the [recorded program outputs](results/qa_program_outputs.jsonl) against the [answer key](audit/transfer_pilot/answer_key.jsonl). Only three models also answered the questions directly. See [the matching rules](results/README.md#direct-answers-and-program-outputs) for details.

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
python -m pip install -r requirements.txt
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

The [model timeline](results/timeline.csv) gives the source for each date. The timeline and the initial pass rates use one run per model. The script also writes `intervals.json` with the level-adjusted O1 minus O2 gap and the paired change after the first follow-up. Both use 10,000 task resamples and report 95% intervals in percentage points.

## License

The [MIT license](LICENSE) covers the project’s own code.
