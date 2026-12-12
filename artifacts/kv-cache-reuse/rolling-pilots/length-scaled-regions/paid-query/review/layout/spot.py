"""Spot check paired fresh seeded calls, including physical fetches and full masks."""
import argparse
import gzip
from hashlib import sha256
import json
from math import fsum
from pathlib import Path
import random

import numpy as np

from wire import Alias, BANK, Writer, grow, packed_query, query, restricted, trajectory
from audit_paid import audit, population, realized
from inputs import decode
from replay_paid import phase_for


class Tap(np.ndarray):
    """Allow array views for forming lines, then insist each fetch is fresh."""
    def __array_finalize__(self, source):
        self.seen = getattr(source, "seen", set())

    def __getitem__(self, ids):
        if isinstance(ids, slice):
            assert self.shape[1:] == (32,)
            return super().__getitem__(ids)
        assert self.shape[1:] in ((128,), (4, 32))
        visited = set(map(int, ids))
        assert len(visited) == len(ids) and not (self.seen & visited)
        self.seen.update(visited)
        return np.asarray(super().__getitem__(ids))


def masks(reader, q, w, marks, mpfr):
    retained, origins, lo, hi, values = population(q, w.k[:w.n], w.v[:w.n], w.m, mpfr)
    assert np.array_equal(reader.origins, origins)
    assert not reader.log["grid"]["terminal_enabled"]
    vmax = np.linalg.norm(values[:w.m], axis=1).max()
    first = np.full((4, w.m), 99)
    stops = [None]*4
    for j, h, rows, hot, levels, x, stop in reader.events:
        t = float(reader.grid[h][j])
        a, b = np.nextafter(t, -np.inf), np.nextafter(t, np.inf)
        lower = np.nextafter(a*np.nextafter(marks, -np.inf), -np.inf)
        upper = np.nextafter(b*np.nextafter(marks, np.inf), np.inf)
        l, u = lo[h, :w.m], hi[h, :w.m]
        hits = l >= upper
        heavy = l >= b
        assert np.array_equal(hits, u >= lower) and np.array_equal(heavy, u >= a)
        hits[0] = heavy[0] = False
        assert np.array_equal(np.flatnonzero(hits), rows) and np.array_equal(heavy[rows], hot)
        first[h, hits] = np.minimum(j, first[h, hits])
        assert np.array_equal(levels, first[h, rows])
        # Independent central-weight contraction. Sum every addressed coordinate
        # with fsum in chronological order, outside the live vectorized kernel.
        ids = np.union1d(retained, rows)
        weights = (lo[h, ids]+hi[h, ids])/2
        weights[np.isin(ids, rows[~hot])] = t
        den = fsum(weights)
        out = np.array([fsum(col)/den for col in (values[ids]*weights[:, None]).T], "<f4")
        assert out.tobytes() == x.tobytes()
        exact = np.union1d(retained, rows[hot])
        light = rows[~hot]
        product = np.asarray(reader.grid[h], dtype=float)[first[h, light]]*marks[light]
        guard = audit.independent_guard((lo[h, exact]+hi[h, exact])/2, values[exact], values[light],
                                        product, t, vmax, x.astype(float), len(reader.grid[h]))
        assert (guard <= .05) == stop
        assert stops[h] is None
        if stop:
            stops[h] = j
            if reader.log["issued"]:
                assert x.tobytes() == reader.output[h].tobytes()
    assert stops == reader.stops
    assert reader.log["issued"] == all(s is not None for s in stops)
    requested = set(retained) | set(np.flatnonzero((first < 99).any(axis=0)))
    assert (requested if reader.log["issued"] else set(range(w.n))) == set(reader.access.value_rows)
    return max(realized(lo, hi, values, reader.output))


def split_cost(r, w, marks):
    """Independent 2+1+1 control from BF16 boxes, rank sizes and final cuts.
    See dyadic/review/reader/reconstruct.py for the original two-seal derivation.
    """
    n, m, q = w.n, w.m, r.q
    words = np.arange(65536, dtype="<u2")
    finite = np.sort(decode(words[(words & 0x7f80) != 0x7f80]))
    raw = decode(w.k[:n])
    pivot = (q@raw[np.r_[0, m:n]].T).max(axis=1)
    tau = [float(g[-1 if j is None else j]) for g, j in zip(r.grid, r.stops)]
    cut = np.log(np.outer(tau, marks))
    third = fourth = rank = 0
    checkpoints = set()
    dense = not r.log["issued"]
    for start in range(0, m, 128):
        x = raw[start:start+128]
        left, right = x.min(axis=0), x.max(axis=0)
        span = right-left
        y = (x-left)/np.where(span == 0., 1., span)
        requested = np.ones(128, dtype=bool)
        if not start:
            requested[0] = False
        for bins in (4, 8, 16):
            low = left + np.minimum(bins-1, np.floor(y*bins))*(span/bins)
            high = low + span/bins
            assert ((low <= x) & (x <= high)).all()
            upper = np.maximum(q, 0)@high.T + np.minimum(q, 0)@low.T
            slack = ((upper-pivot[:, None])/np.sqrt(128.) - cut[:, start:start+128]).max(axis=0)
            assert np.abs(slack).min() > 1.e-8
            requested &= slack > 0
            group = requested.reshape(16, 8).any(axis=1)
            if bins == 4:
                group[0] |= not start
                third += 16 if dense else int(group.sum())
            elif bins == 8:
                fourth += int(group.sum())
                count = np.searchsorted(finite, high, side="right")-np.searchsorted(finite, low)
                assert (count > 0).all()
                widths = np.ceil(np.log2(count)).astype(int)
                lengths = (widths.sum(axis=1)+7)//8
        if not start:
            requested[0] = True
        if dense:
            requested[:] = True
        ends = np.cumsum(lengths)
        lines = set()
        for i in np.flatnonzero(requested):
            checkpoints.add((start+i)//512)
            if lengths[i]:
                lines.update(range((ends[i]-lengths[i])//128, (ends[i]+127)//128))
        rank += len(lines)
    page_dir = (m//128+16)//16
    return 36*m + 128*(page_dir+len(checkpoints)+third+fourth+rank) + 256*(n-m+len(r.access.value_rows))


def verify(w, alias, q, case, ci, t, draw, mpfr, evidence):
    seed = 4_000_000_000 + ci*1_000_000 + draw*100_000 + w.n
    keys, values, second = w.k.view(Tap), w.v.view(Tap), w.stages[1].view(Tap)
    source = random.Random(seed)
    purchased = []

    def bits(width):
        assert width % 64 == 0
        purchased.append(width)
        return source.getrandbits(width)

    phase = phase_for(w.n-1, w.targets)
    a = query(w, q, phase, seed=seed)
    with restricted(w):
        w.k, w.v, w.stages[1] = keys, values, second
        b = packed_query(w, alias, q, phase, bit_source=bits)
    spent = sum(purchased)
    assert spent == a.log["random"]["random_bits"] == b.log["random"]["random_bits"]
    assert b.log["traffic"]["address_sha256"] == a.log["traffic"]["address_sha256"]
    assert b.output.tobytes() == a.output.tobytes() and b.grid == a.grid and b.stops == a.stops
    assert keys.seen == set(b.access.key_rows) and values.seen == set(b.access.value_rows)
    assert second.seen == {i//4 for i in b.access.prefix_rows[1]}
    assert len(b.access.prefix_rows[0]) == w.m-1
    total = (256*(len(keys.seen)+len(values.seen)) + 128*len(second.seen)
             + 128 + len(alias.directory) + sum(map(len, alias.parts)))
    assert total == b.log["traffic"]["joint_B"]
    assert b.log["joint_plus_source_B"] == total+128*((spent+1023)//1024)
    assert b.log["traffic"]["norm_B"] == 128
    for x, y in zip(a.events, b.events, strict=True):
        for u, v in zip(x, y, strict=True):
            assert np.asarray(u).tobytes() == np.asarray(v).tobytes()
    marks = np.asarray(b.tape.complete(w.m))
    assert marks.tobytes() == np.asarray(a.tape.complete(w.m)).tobytes()
    error = masks(b, q, w, marks, mpfr)
    split = split_cost(b, w, marks)
    if evidence:
        for name, r in (("redraw", a), ("redraw-packed", b)):
            rows = gzip.decompress((evidence/name/f"{case}-{draw}.jsonl.gz").read_bytes()).splitlines()
            rec = json.loads(rows[t])
            assert (rec["visible"], rec["seed"], rec["bits"], rec["error"]) == (w.n, seed, spent, error)
            assert rec["split"] == split
            assert rec["stops"] == r.stops and rec["priced"] == r.log["joint_plus_source_B"]
            assert rec["output"] == sha256(r.output.tobytes()).hexdigest()
            assert rec["tape"] == sha256(marks.tobytes()).hexdigest()
            assert rec["trace"] == sha256(json.dumps(r.log["attempts"], sort_keys=True).encode()).hexdigest()
    print(case, t, draw, seed, len(b.events), b.stops, total, spent, split, error)


def run(args):
    cases = ("pg19-16384", "ruler-16384", "nested")
    for ci, case in enumerate(cases):
        k, v, windows, _ = trajectory(args.nested if ci == 2 else args.raw, case)
        targets = tuple(int(ps[i]) for _, _, ps in windows for i in (0, 127, 255, 383))
        w = Writer(len(k), BANK.read_bytes(), targets)
        alias = Alias()
        _, qs, pos = windows[0]
        tests = [{127: 1, 199: 1}, {255: 2, 328: 1}, {58: 2, 383: 1}][ci]
        for t in sorted(set(tests) | {0, 127, 255, 383}):
            old = w.m
            grow(w, k, v, int(pos[t])+1)
            if w.m != old:
                alias.publish(w)
            if t in tests:
                verify(w, alias, decode(qs[t]), case, ci, t, tests[t], args.mpfr, args.evidence)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for label in ("raw", "nested", "mpfr", "evidence"):
        ap.add_argument("--"+label, type=Path, required=label != "evidence")
    run(ap.parse_args())
