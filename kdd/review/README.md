# Offline review

Download [index.html](index.html) and open it in a modern browser. The page works locally. It displays text, recorded values and optional molecular drawings. It does not execute candidate programs or contact a server.

## Try the examples

The four practice submissions use actual benchmark prompts and reference outputs with illustrative candidate functions. They are separate from the study. Select an example number to inspect its inputs and results. In the third example of L1Q50, two SMILES represent the same molecule. Compare the structures and inspect how the function tests molecular identity.

## Prepare new material

Use the [evaluation environment](../README.md#verify-references-and-test-a-program). From the release root, run the following commands with a new output directory.

```sh
mkdir -p build
python -m evaluate.v2 examples --task L1Q2 --out build/check.json --run-id demo --evidence build/run.jsonl
python review/prepare.py build/run.jsonl build/review.jsonl --structures
```

The first Python command executes a [trusted example](../examples/P0/level1/temp2.py). Run untrusted submissions in an isolated environment. The runner writes complete, serializable executions to its evidence file. Check the run summary separately for failures and omissions.

The second command reads the recorded program and outputs as data. It runs the bundled reference for the same task, turn and seed. A reference is shown only for matching inputs at the same example position once a target is specified. `null` is a recorded value. “Unavailable” means there is no aligned reference. A valid solution can differ from the illustrated one. The optional `--structures` flag previews up to four single-string inputs as SMILES when they parse and can be drawn. Omit it to reduce file size.

Review decks contain a random identifier per entry. Model metadata, prior decisions and automatic verdicts are omitted. Program text and return values are preserved, so inspect them for identifying information before sharing. Keep the exact deck for resuming a review.

## Make and save decisions

1. Choose **Open deck** and select the prepared JSONL. Use the arrow keys to move between submissions, and the numbered buttons to inspect examples.
2. Select **Pass** (1), **Fail** (2) or **Defer** (3). Notes are optional. Only passes and failures count toward completion. Use the filter to revisit deferred items or undo a decision.
3. Choose **Export decisions** to save a JSON file. The page keeps work in memory until export. The export contains a digest of the deck, submission IDs, task IDs, turns, decisions and notes.
4. Reopen the same deck and choose **Restore decisions**. The page checks the deck digest before applying the file. Regenerating a deck creates new identifiers. Practice labels can only be restored in practice mode.
