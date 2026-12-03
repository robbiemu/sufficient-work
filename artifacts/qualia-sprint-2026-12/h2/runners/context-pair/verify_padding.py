#!/usr/bin/env python3
"""Check the released padding adapter with the complete sealed schedule on CPU."""

import argparse
from io import StringIO
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

import numpy as np

import context_pair as pair
from pad_context_pair import evaluate_padded, replay_hybrid


def check_shape(ids, windows, prefix):
    expected = np.arange(len(ids), dtype=np.float64)
    rows = len(ids) + (-len(ids)) % pair.BATCH

    def evaluator(_model, _originals, _arms, padded, padded_ids, _device, raw):
        assert padded.shape == (rows, prefix + pair.LABELS + 1)
        np.testing.assert_array_equal(padded[:len(ids)], windows)
        np.testing.assert_array_equal(padded_ids[:len(ids)], ids)
        np.testing.assert_array_equal(padded[len(ids):], np.repeat(windows[-1:], rows - len(ids), axis=0))
        np.testing.assert_array_equal(padded_ids[len(ids):], np.repeat(ids[-1:], rows - len(ids)))
        scores = {arm: [] for arm in pair.ARMS}
        for i in range(0, rows, pair.BATCH):
            block = np.arange(i, i + pair.BATCH, dtype=np.float64)
            batch = {arm: {field: block.copy() for field in pair.RAW_FIELDS} for arm in pair.ARMS}
            raw.write(json.dumps({"doc_ids": padded_ids[i:i + pair.BATCH].tolist(),
                                  "scores": {arm: {key: values.tolist() for key, values in fields.items()}
                                             for arm, fields in batch.items()}}) + "\n")
            for arm, fields in batch.items():
                scores[arm].append(fields)
        return scores, {}, {"example": [np.arange(pair.BATCH * pair.LABELS).reshape(-1, 1)
                                        for _ in range(rows // pair.BATCH)]}

    raw = StringIO()
    with patch.object(replay_hybrid, "PREFIX", prefix):
        scores, _, capture = evaluate_padded(evaluator)(None, {}, {}, windows, ids, None, raw)
    assert len(capture["example"][-1]) == (len(ids) % pair.BATCH) * pair.LABELS
    with tempfile.TemporaryDirectory(prefix="h2-check-padding-") as scratch:
        path = Path(scratch) / "scores.jsonl"
        path.write_text(raw.getvalue())
        saved = pair.read_raw(path, ids)
    for arm in pair.ARMS:
        for key in pair.RAW_FIELDS:
            np.testing.assert_array_equal(saved[arm][key], expected)
            np.testing.assert_array_equal(np.concatenate([batch[key] for batch in scores[arm]]), expected)
    return {"context": prefix, "retained_parents": len(ids), "forwarded_rows": rows,
            "trimmed_rows": rows - len(ids), "checked_metric_values": len(ids) * len(pair.ARMS) * len(pair.RAW_FIELDS)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, required=True)
    cli.add_argument("--padded-short", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    real = args.base / "cpu"
    assert (real / "run.exit").read_text().startswith("exit_code=0 ")
    assert "H2_CONTEXT_PAIR_COMPLETE 2" in (real / "run.log").read_text()
    assert "H2_CONTEXT_FIXED_BATCH_PADDING context=48 rows=10" in (args.padded_short / "run.log").read_text()
    ids, _, short, long, _, schedule = pair.load_schedule(real / "schedule.npz")
    cpu_long = real / "results/batches.jsonl"
    cpu_short = args.padded_short / "results/batches-48.jsonl"
    pair.read_raw(cpu_long, ids[:2])
    pair.read_raw(cpu_short, ids[:2])
    receipt = {"status": "verified", "schedule": schedule,
               "real_workspace_short_padded_sha256": pair.digest(cpu_short),
               "real_workspace_long_two_parent_sha256": pair.digest(cpu_long),
               "wrapper_checks": [check_shape(ids, short, pair.SHORT), check_shape(ids, long, pair.LONG)]}
    with args.output.open("x") as stream:
        json.dump(receipt, stream, sort_keys=True, indent=2)
    print("H2_CONTEXT_COMPOSITION_VERIFIED", len(ids), flush=True)
