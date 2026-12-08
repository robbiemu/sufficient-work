#!/usr/bin/env python3
"""Check the signed comparator's lines using a genuinely adaptive stopping loop."""
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

capture, evidence = map(Path, sys.argv[1:])
spec = importlib.util.spec_from_file_location("wire_under_review", evidence / "replay.py")
wire = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wire)
from audit_paid_signed import Paid
from kv_cert_intervals import down, exp_bounds, norm_bounds, up
from live_clock import ClockForest, stat_test
from replay_signed_prefix import SignedCache, SignedPlan
from replay_split_prefix import exact_widths
from replay_index import dyadic_roots, seed_for

GRID = wire.GRID
END = len(GRID)
LAYOUT = (0, 1, 2, 3, 7)


def decode(words):
    return (words.astype("<u4") << 16).view("<f4").astype("f8")


def adaptive_read(cache, q, keys, values, m, marks, compare):
    paid = Paid(cache, LAYOUT, q, decode(keys[m:]))
    pivot_lo, pivot_hi, pivot_nominal = paid.pivot()
    assert paid.bytes == compare["after_pivot_B"]
    heads = len(q)
    entry = np.full((heads, m), END, dtype="i8")
    can_refine = np.full((heads, m), END, dtype="i8")
    exact_weight = np.zeros((heads, m), dtype="f8")
    is_heavy = np.zeros_like(can_refine)
    def refresh(ids):
        if not len(ids):
            return
        real = paid.level[ids] == 7
        complete = ids[real]
        weight = np.exp(paid.exact_logits[:, complete] - pivot_nominal[:, None])
        exact_weight[:, complete] = weight
        entry[:, complete] = np.searchsorted(-GRID, -weight/marks[complete], side="left")
        is_heavy[:, complete] = np.searchsorted(-GRID, -weight, side="left")
        can_refine[:, complete] = END
        partial = ids[~real]
        lo, hi = paid.lo[:, partial], paid.hi[:, partial]
        wl, wh = exp_bounds(down(lo-pivot_hi[:, None]), up(hi-pivot_lo[:, None]))
        wh = np.minimum(wh, 1.)
        earliest = np.searchsorted(-GRID, -up(wh / marks[partial]), side="left")
        packed_floor = np.minimum(earliest, END-1)
        ambiguous = wl < up(GRID[packed_floor]*marks[partial])
        possible_heavy = np.searchsorted(-GRID, -wh, side="left")
        can_refine[:, partial] = np.minimum(np.where(ambiguous, earliest, END), possible_heavy)
        entry[:, partial] = earliest
        is_heavy[:, partial] = END
    refresh(np.arange(m))

    tail = decode(values[m:])
    tail_w = np.exp((q @ decode(keys[m:]).T/math.sqrt(q.shape[1])) - pivot_nominal[:, None])
    known = list(zip(tail_w.sum(1), tail_w @ tail, tail_w @ np.einsum("ij,ij->i",tail,tail)))
    vmax = float(norm_bounds(decode(values[:m]))[1].max())
    active = np.ones(heads, dtype=bool)
    anchors = [None]*heads
    stops = np.full(heads, END)
    earned_values = {}
    trace_events = np.full((heads,m), END, dtype="<u2")
    trace_heavy = np.zeros((heads,m), dtype=bool)
    checks = 0

    # Dense reads and weights are audit witnesses only.
    witness = q @ decode(keys).T / math.sqrt(q.shape[1])
    actual = np.exp(witness-witness.max(1,keepdims=True))
    true_entry = np.searchsorted(-GRID, -(actual[:, :m]/marks), side="left")
    assert np.array_equal(pivot_nominal, witness.max(1))
    for j, tau in enumerate(GRID):
        needed = (can_refine[active] <= j).any(0)
        for stage, next_stage in zip(LAYOUT, LAYOUT[1:]):
            rows = np.flatnonzero(needed & (paid.level == stage))
            paid.open(rows, stage, next_stage)
            refresh(rows)
            needed[rows] = (can_refine[active][:, rows] <= j).any(0)
        assert not needed.any()
        for h in np.flatnonzero(active):
            hits = np.flatnonzero(entry[h] <= j)
            heavy = is_heavy[h, hits] <= j
            assert np.array_equal(hits, np.flatnonzero(true_entry[h] <= j))
            assert np.array_equal(hits[heavy], np.flatnonzero(actual[h,:m] >= tau))
            absent = [int(row) for row in hits if row not in earned_values]
            if absent:
                earned_values.update(zip(absent, decode(values[absent])))
            v = np.asarray([earned_values[int(row)] for row in hits]).reshape(-1,q.shape[1])
            v2 = np.einsum("ij,ij->i",v,v)
            first = np.column_stack((entry[h,hits], marks[hits]))
            ok, _, anchors[h] = stat_test(j, known[h], GRID, vmax, ~heavy, heavy,
                exact_weight[h,hits], v, v2, anchors[h], first)
            checks += 1
            if ok:
                stops[h] = j
                active[h] = False
                trace_events[h,hits] = entry[h,hits]
                trace_heavy[h,hits[heavy]] = True
        if not active.any():
            break
    assert not active.any()
    result_counts = {str(a):int(b.loaded.sum()) for a,b in paid.bands.items()}
    assert result_counts == compare["line_counts_by_next_stage"]
    assert paid.bytes == compare["total_K_B"]
    assert wire.prior.transcript(trace_events, trace_heavy) == compare["transcript"]
    return {"stops":stops.tolist(), "levels_checked":checks, "signed_K":paid.bytes, "line_counts":result_counts}


receipt = json.loads((evidence / "receipt.json").read_bytes())
source = Path("artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz")
with gzip.open(source) as handle:
    rows = json.load(handle)["rows"]
with np.load(capture,allow_pickle=False) as bits:
    queries = decode(bits["q"][[0,-1],:4])
    keys = bits["k"][:,0].copy()
    values = bits["v"][:,0].copy()
for row, expected, q in zip(rows, receipt["queries"], queries):
    m,n = row["m"],row["n"]
    exponents = ((keys[:m] >> 7) & 255).astype("u1")
    codec = SignedCache.encode(keys[:m], exact_widths(exponents, LAYOUT, "row"),
                               SignedPlan.encode(keys[:m]), LAYOUT, "row")
    identity = tuple(row[x] for x in ("model","workload","nominal","layer","group","position"))
    marks = ClockForest(dyadic_roots(m), seed_for(identity, 0)).complete(m)
    reference = row["replicas"][0]
    assert hashlib.sha256(marks.astype("<f8").tobytes()).hexdigest() == reference["shared_mark_sha256"]
    got = adaptive_read(codec,q,keys[:n],values[:n],m,marks,expected["signed_selective"])
    assert got["stops"] == reference["stops"]["entry"]["levels"]
    print(row["offset"], got, flush=True)

