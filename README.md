# MolViBench: Evaluating LLMs on Molecular Vibe Coding

[![arXiv](https://img.shields.io/badge/arXiv-2605.02351-b31b1b.svg)](https://arxiv.org/abs/2605.02351)

MolViBench tests whether a model can turn a chemist’s request into a working Python function. The [benchmark and evaluation guide](kdd/README.md) covers 338 initial tasks, 268 first follow-ups and 53 second follow-ups.

## Run MolViBench

From the repository root, export all initial requests with `python kdd/export_prompts.py > initial.jsonl`. See the [run guide](kdd/README.md#generate-requests) for follow-ups.

## Results

The [model table](kdd/results/scores.csv) ranks 23 models using human-adjudicated execution. The [thinking-mode comparison](kdd/results/thinking.csv) reports the two additional paired runs separately. To recompute scores from [task-level decisions](kdd/results/outcomes.csv), use Python 3.10 or later.

```sh
cd kdd
python reproduce.py --out build
```

## Resources

- [Task data and labels](kdd/data/README.md)
- [Generation template](kdd/generation_prompts.py)
- [Reference implementations](kdd/evaluate/references.py)
- [Execution and adjudication](kdd/audit/README.md)
- [Offline English review page and instructions](kdd/review/README.md)
- [Task-to-workflow mapping](kdd/data/task_workflows.csv)
- [Evaluation results](kdd/results/README.md)

## Citation

If you find MolViBench useful in your research, please cite the paper.

```bibtex
@article{li2026molvibench,
  title={MolViBench: Evaluating LLMs on Molecular Vibe Coding},
  author={Li, Jiatong and Ren, Yuxuan and Wang, Weida and Zheng, Changmeng and Wei, Xiao-yong and Li, Qing and Bian, Yatao},
  journal={arXiv preprint arXiv:2605.02351},
  year={2026}
}
```

## License

MIT License
