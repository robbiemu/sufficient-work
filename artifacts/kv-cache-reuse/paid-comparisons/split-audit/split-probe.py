"""Numerical cross-check of selected reached events and original-RMS errors.

Use the deposited issuer only to recover the completed marks, reached grid,
emitted words and per-level records. Recompute the events on all rows and
compare with a direct binary64 dense reference. This is an empirical check.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path("artifacts/kv-cache-reuse")
PILOT = ROOT / "rolling-pilots/length-scaled-regions"
sys.path.insert(0, str(PILOT / "paid-query"))
from split_pack_walk import BANK, OFFSETS, Record, Writer, phase_for, query, seed_for, trajectory


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def digest(array):
    return sha256(array.tobytes()).hexdigest()


def real(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def numerical(row, run, marks, q, keys, values):
    n, m = row["visible"], row["pool"]
    assert digest(run.output) == row["output_sha256"] and digest(marks) == row["tape_sha256"]
    assert run.stops == row["stops"] and len(run.events) == row["reached"]
    core = np.r_[0, m:n]
    scores = np.einsum("hi,ni->hn", q, keys)
    origin = scores[:, core].max(axis=1, keepdims=True)
    weights = np.exp((scores - origin) / np.sqrt(128.0))
    probs = weights / weights.sum(axis=1, keepdims=True)
    target = probs @ values
    scale = np.sqrt(probs @ np.square(values).sum(axis=1))
    relative = np.linalg.norm(run.output - target, axis=1) / scale
    assert 0 <= relative.max() < .05
    sentinel = max(event[0] for event in run.events) + 1
    hit, heavy = [np.full((4, m), sentinel, dtype="<u2") for _ in range(2)]
    separation = np.inf
    for j, head, row_ids, hot, entry, estimate, passed in run.events:
        tau = float(run.grid[head][j])
        sealed = weights[head, 1:m]
        for seen, cut in ((hit, tau*marks[1:m]), (heavy, tau)):
            separation = min(separation, np.min(np.abs(np.log(sealed / cut))))
            first = (seen[head, 1:] == sentinel) & (sealed >= cut)
            seen[head, 1:][first] = j
        chosen = np.flatnonzero(hit[head] <= j)
        assert np.array_equal(chosen, row_ids)
        assert np.array_equal(heavy[head, chosen] <= j, hot)
        assert np.array_equal(hit[head, chosen], entry)
        known = np.r_[core, chosen[hot]]
        light = chosen[~hot]
        coeff = weights[head, known]
        x = (coeff @ values[known] + tau*values[light].sum(axis=0)) / (coeff.sum()+tau*len(light))
        assert x.astype("<f4").tobytes() == estimate.tobytes()
        assert passed == (row["stops"][head] == j)
    acquired = (n-m+1) + int((hit < sentinel).any(axis=0).sum())
    if row["issued"]:
        assert row["V_B"] == acquired*256
    else:
        extra_v = (n-acquired)*256
        extra_k = sum(row["split_terms_B"].values()) - sum(row["split_sparse_terms_B"].values())
        assert extra_v + extra_k == row["split_fallback_increment_B"]
        assert (extra_v, extra_k) == (16_504_320, 8_656_640)
    assert separation > 1e-10
    assert digest(hit) == row["first_entry_sha256"] and digest(heavy) == row["first_heavy_entry_sha256"]
    return relative.max(), separation


def main(raw):
    for case, draw, offsets in (("pg19-65536", 0, (121, 230, 247)), ("pg19-16384", 1, (119, 262))):
        live = load(ROOT / f"paid-comparisons/evidence/{case}.json.gz")
        k, v, windows, source = trajectory(raw, case)
        assert live["source_sha256"] == source
        nominal, qs, positions = windows[0]
        targets = tuple(int(positions[t]) for t in OFFSETS)
        writer = Writer(len(k), BANK.read_bytes(), targets)
        for offset in range(max(offsets)+1):
            n = int(positions[offset])+1
            writer.append(k[writer.n:n], v[writer.n:n])
            if offset not in offsets:
                continue
            q = real(qs[offset])
            phase = phase_for(n-1, targets)
            if draw:
                run = query(writer, q, phase, seed=4_000_000_000 + draw*100_000 + n)
            else:
                run = Record(writer, q, phase, seed_for(n))
            row = live["schedules"][str(draw)]["rows"][offset]
            marks = np.asarray(run.tape.complete(writer.m))
            error, margin = numerical(row, run, marks, q, real(k[:n]), real(v[:n]))
            print(case, draw, offset, len(run.events), f"RMS ratio {error:.10g}, log gap {margin:.6g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    main(parser.parse_args().raw)
