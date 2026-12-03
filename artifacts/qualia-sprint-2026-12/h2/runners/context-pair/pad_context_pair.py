#!/usr/bin/env python3
"""Keep archived batch geometry in both arms and exclude padding from receipts."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

import context_pair
import replay_hybrid


class TrimmedProgress:
    def __init__(self, out, parents):
        self.out = out
        self.parents = parents
        self.seen = 0

    def write(self, line):
        batch = json.loads(line)
        batch_size = len(batch["doc_ids"])
        count = min(self.parents - self.seen, batch_size)
        self.seen += batch_size
        if count == batch_size:
            return self.out.write(line)
        if count <= 0:
            raise ValueError("Unexpected extra scoring batch")
        batch["doc_ids"] = batch["doc_ids"][:count]
        batch["scores"] = {
            arm: {metric: values[:count] for metric, values in scores.items()}
            for arm, scores in batch["scores"].items()
        }
        return self.out.write(json.dumps(batch, allow_nan=False) + "\n")

    def flush(self):
        self.out.flush()


def evaluate_padded(evaluate):
    def run(model, originals, arms, windows, ids, device, progress):
        remainder = len(ids) % context_pair.BATCH
        if not remainder:
            return evaluate(model, originals, arms, windows, ids, device, progress)
        pad = context_pair.BATCH - remainder
        expanded = np.concatenate((windows, np.repeat(windows[-1:], pad, axis=0)))
        expanded_ids = np.concatenate((ids, np.repeat(ids[-1:], pad)))
        tracked = TrimmedProgress(progress, len(ids))
        print(f"H2_CONTEXT_FIXED_BATCH_PADDING context={replay_hybrid.PREFIX} rows={pad}", flush=True)
        scores, timings, captured = evaluate(model, originals, arms, expanded, expanded_ids, device, tracked)
        if tracked.seen != len(expanded_ids):
            raise ValueError("The scorer did not emit the complete padded schedule")
        for arm_metrics in scores.values():
            arm_metrics[-1] = {metric: array[:remainder] for metric, array in arm_metrics[-1].items()}
        for samples in captured.values():
            samples[-1] = samples[-1][:remainder * context_pair.LABELS]
        return scores, timings, captured

    return run


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("checkpoint", "schedule", "previous", "parameters", "fit", "walsh-selection", "output-dir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    args = parser.parse_args()
    with patch.object(replay_hybrid, "evaluate", evaluate_padded(replay_hybrid.evaluate)):
        context_pair.score(args)
    parents = context_pair.DESIGN["parents"] if args.device == "cuda" else 2
    padding = (-parents) % context_pair.BATCH
    ids, _, _, _, _, _ = context_pair.load_schedule(args.schedule)
    receipt = dict(parents_per_context=parents, batch_documents=context_pair.BATCH,
                   padding_per_context=padding, evaluated_rows_per_context=parents + padding,
                   padding_source_id=str(ids[parents - 1]), padding_source_index=parents - 1,
                   padding_rule="copies of last parent only in final batch, excluded from reports and raw scores")
    with (args.output_dir / "batch-policy.json").open("x") as stream:
        json.dump(receipt, stream, sort_keys=True, indent=2)
    print("H2_CONTEXT_PADDED_PAIR_VERIFIED", parents, flush=True)
