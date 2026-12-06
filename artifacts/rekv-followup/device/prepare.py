"""Export a fixed terminal continuation and a CPU oracle for each pinned prompt."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct
import sys
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "artifacts/rekv-solve/directional"
sys.path[:0] = [str(SOURCE / "resident"), str(ROOT / "scripts")]
import stacked
from kv_cert_intervals import _exp_tables, _inverse_sqrt_bounds

R = stacked.R
RESIDENT = SOURCE / "resident"
CAPTURE_PIN = "9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6"
TRACE = RESIDENT / "fifth/checked-0-0.jsonl.gz"


def as_words(x):
    return (np.asarray(x, dtype="<f4").view("<u4") >> 16).astype("<u2")


def as_state(state):
    return np.concatenate([x.ravel() for x in state]).astype("<f8")


class ProbeFile(stacked.ExactFile):
    def bind(self, query, pivot, part, initial_exp, gamma, hub_cost):
        self.pivot = pivot
        self.gamma = gamma
        return super().bind(query, pivot, part, initial_exp, gamma, hub_cost)


def single_probe(query, key, val, row):
    page_count = row["P"] - row["direct"]
    pair = row["pol"]["F_batch8"]
    order = [page for step in pair[-1] for page in step["ids"]]
    keys, values = [x[:page_count * 32].reshape(-1, 32, 128) for x in (key, val)]
    header = stacked.seal(keys, values, 8, 3, 0, 6)

    files = ProbeFile(R, keys, values, (page_count, 8, 3, 6))
    try:
        files.verify_proxy(keys, values, header)
        state, check, prefixes, *_ = stacked.setup(
            query, keys, values, key[page_count * 32:], val[page_count * 32:], header, files
        )
        for state in prefixes(state, order[:-2]):
            pass
        scale = max(header[2], R.norm_bounds(val[page_count * 32:])[0].max())
        upper = max(header[3], R.norm(val[page_count * 32:]).max())
        image = b"".join([
            as_state(state).tobytes(), header[4].astype("<f4").tobytes(),
            files.pivot.astype("<f8").tobytes(), np.asarray(files.gamma, dtype="<f8").tobytes(),
            struct.pack("<2d", scale, upper), bytes(128),
        ])
        assert len(image) == 7184

        states = [state, *prefixes(state, order[-2:])]
        results = [check(s) for s in states]
        assert [r[3] for r in results] == [False, False, True], (row["id"], [r[2] for r in results], pair[6])
        assert abs(results[-1][2].max() - pair[6]) < 2e-12, (results[-1][2].max(), pair[6])
        expected = b"".join(
            as_state(s).tobytes() + y[2].astype("<f8").tobytes() + as_words(y[0]).tobytes()
            for s, y in zip(states, results)
        )
        pages = []
        for page_id in order[-2:]:
            raw = os.pread(files.raw.fileno(), stacked.RAW_BYTES, page_id * stacked.RAW_BYTES)
            offset = page_id * stacked.COEFFICIENT_BYTES
            aligned = offset // 128 * 128
            line = os.pread(files.tape.fileno(), 256, aligned)
            assert len(raw) == 16384 and len(line) == 256
            pages.append(raw + line)

        # Independent ordinary FP64 replay of the full dense group. CPU prefix
        # agreement supplies the directed arithmetic check.
        scores = (query @ key.T) / np.sqrt(np.float64(128))
        w = np.exp(scores - scores.max(axis=1, keepdims=True))
        target = (w @ val) / w.sum(axis=1, keepdims=True)
        dense_error = float((np.linalg.norm(results[-1][0] - target, axis=-1) / scale).max())
        assert dense_error < 0.05
        rejects = []
        for s, result in zip(states[:2], results[:2]):
            mass, _, au, bu, *_ = s
            if (au > .05 * scale * mass).any():
                rejects.append("mass")
            elif (au + bu * result[1] > .05000000001 * scale * mass).any():
                rejects.append("distance")
            else:
                rejects.append("directed")
        meta = dict(
            id=row["id"], layer_sha256=row["sha"], offset=row["offset"], active_pages=page_count,
            fixed_prefix=len(order)-2, exact_page_ids=order[-2:],
            pressure_max=[float(r[2].max()) for r in results],
            frozen_prefix_shortcuts=rejects,
            dense_fp64_error_max=dense_error,
        )
        return image + bytes(8192 - len(image)) + as_words(query).tobytes() + struct.pack("<2I", *order[-2:]), pages, expected, meta
    finally:
        files.close()


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("capture", type=Path)
    arg.add_argument("output", type=Path)
    arg.add_argument("--limit", type=int, default=8)
    args = arg.parse_args()
    if not 1 <= args.limit <= 8:
        arg.error("--limit must be in [1, 8]")

    picked = {}
    with gzip.open(TRACE, "rt") as f:
        for line in f:
            row = json.loads(line)
            policy = row["pol"]["F_batch8"]
            if "F_batch8" not in row["completion"] and policy[1] >= 2:
                picked.setdefault(row["id"][0], row)
    rows = {row["i"]: row for row in list(picked.values())[:args.limit]}
    assert len(rows) == args.limit
    opts = SimpleNamespace(
        captures=args.capture, manifest_sha256=CAPTURE_PIN,
        indices=",".join(map(str, rows)), all_offsets=False, prices=str(RESIDENT / "fifth/exact-dense.jsonl.gz"),
    )
    with args.output.open("xb") as f:
        f.write(struct.pack("<4sI2d", b"RKV1", len(rows), *_inverse_sqrt_bounds(128)))
        for table in _exp_tables():
            f.write(np.asarray(table, dtype="<f8").tobytes())
        cases = []
        for row, query, key, val in R.inputs(opts):
            selected = rows[row["i"]]
            assert all(row[k] == selected[k] for k in ("id", "sha", "offset"))
            config, pages, expected, meta = single_probe(query, key, val, selected)
            f.write(config)
            for page in pages:
                f.write(page)
            f.write(expected)
            cases.append(meta)
            print(f"Prepared {meta['id']} at {meta['exact_page_ids']}", flush=True)
        assert len(cases) == len(rows)
    with args.output.with_suffix(".json").open("x") as f:
        json.dump(dict(
            fixture_sha256=hashlib.sha256(args.output.read_bytes()).hexdigest(),
            capture_manifest_sha256=CAPTURE_PIN,
            fixed_trace_sha256=hashlib.sha256(TRACE.read_bytes()).hexdigest(),
            numpy=np.__version__, fixtures=cases,
        ), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
