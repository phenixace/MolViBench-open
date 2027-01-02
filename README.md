# MolViBench: Evaluating LLMs on Molecular Vibe Coding

[![arXiv](https://img.shields.io/badge/arXiv-2605.02351-b31b1b.svg)](https://arxiv.org/abs/2605.02351)

MolViBench tests whether a model can turn a chemist’s request into a working Python function. The [benchmark and evaluation guide](kdd/README.md) covers 338 initial tasks, 268 first follow-ups and 53 second follow-ups.

## Run MolViBench

From the repository root, export all initial requests with `python kdd/export_prompts.py > initial.jsonl`. See the [run guide](kdd/README.md#generate-requests) for follow-ups.

## Results

[**View all 23 models and the matched chemistry questions**](kdd/results/README.md)

The ranking uses human-adjudicated execution on 338 tasks per model. The last two columns compare direct answers with program outputs on the same 33 inputs.

```sh
cd kdd
python -m pip install -r requirements.txt
python reproduce.py
```

## Resources

- [Task data and labels](kdd/data/README.md)
- [Generation template](kdd/generation_prompts.py)
- [Candidate programs](kdd/README.md#inspect-a-candidate-program)
- [Reference implementations](kdd/evaluate/references.py)
- [Execution and adjudication](kdd/audit/README.md)
- [Offline English review page and instructions](kdd/review/README.md)
- [Task-to-workflow mapping](kdd/data/task_workflows.csv)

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
