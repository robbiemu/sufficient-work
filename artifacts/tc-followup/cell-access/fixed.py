"""Nonnegative cell queries, one shared weight bit per tile. Only reads call pay."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import csv
import json
import sys


HERE = Path(__file__).resolve().parent
C = HERE.parent / "calibration"
BITS = (0, 1)
MAX = 50_000_000


def bank():
    for n in (0, 12, *(n for n in range(24) if n not in (0, 12))):
        group = json.loads(gzip.decompress((C / "clipping" / f"layer-{n:02}.json.gz").read_bytes()))
        for name, r in sorted(group["rows"].items(), key=lambda z: z[1]["pos"]):
            i = r["pos"]
            source = (C / "curves" / f"solve-{i:03}.json.gz").read_bytes()
            check = json.loads(gzip.decompress(source))
            assert group["number"] == n and check["inputs"]["pos"] == i
            rows = r["blocks"]
            wire = json.dumps(rows, separators=(",", ":")).encode()
            assert sha256(wire).hexdigest() == check["inputs"]["table"]
            assert len(rows)*64 == r["shape"][0]
            yield i, n, name, r["shape"][1], rows, check["curve"]


def sweep(h, pay, order=None):
    """Solve each task on a tile, then finish it only in case of conflict."""
    orders = tuple(range(h))
    chosen = []
    for t in BITS:
        acc, paid = [0, 0], [0, 0]
        while True:
            winners = {w for w in BITS if paid[w] == h and acc[w] <= acc[1-w]}
            if winners:
                chosen.append(winners)
                break
            w = min(BITS, key=lambda w: (acc[w], w))
            assert paid[w] < h
            j = (orders if order is None else order[t, w])[paid[w]]
            acc[w] += pay(t, w, j)
            paid[w] += 1
    common = chosen[0] & chosen[1]
    if common:
        return [min(common)]
    return list(BITS)


def cover(v, target):
    if target == 0:
        return 0
    k = 0
    for n, a in enumerate(sorted(v, reverse=True), 1):
        k += a
        if k >= target:
            return n
    raise AssertionError


def price(row):
    h = len(row)//2
    p = [[[row[h*t+j][w][0] for j in range(h)] for w in BITS] for t in BITS]
    a = [[sum(s) for s in x] for x in p]
    dominant = [w for w in BITS if all(b[w] <= b[1-w] for b in a)]
    if not dominant:
        return 4*h, None, ()
    r = []
    for w in dominant:
        need = tuple(cover(p[t][1-w], a[t][w]) for t in BITS)
        r.append((2*h+sum(need), w, need))
    return min(r)


def step(row):
    h = len(row)//2
    trace = {}

    def pay(t, w, j):
        if (t, w, j) not in trace:
            trace[t, w, j] = row[h*t+j][w][0]
        return trace[t, w, j]

    options = sweep(h, pay)
    costs = [(tuple(sum(pay(t, w, j) for j in range(h)) for t in BITS), w)
             for w in options]
    if len(options) == 1:
        w, = options
        for t in BITS:
            assert costs[0][0][t] <= sum(trace.get((t, 1-w, j), 0) for j in range(h))
    return costs, len(trace)


def merge(fr, options, index):
    # Each option is ((first, second), bit). Keep one mask per efficient pair.
    candidates = sorted((b+y, a+x, g | (w << index))
                        for b, a, g in fr for (x, y), w in options)
    out = []
    for v in candidates:
        if not out or v[1] < out[-1][1]:
            out.append(v)
    return out, len(candidates)


def census():
    for i, layer, name, k, rows, curve in bank():
        charges = Counter()
        total = 0
        front = [(0, 0, 0)]
        for j, r in enumerate(rows):
            assert len(r) == 8 and all(v[w][0] > 0 for v in r for w in BITS)
            options, count = step(r)
            lo, win, need = price(r)
            assert count >= lo
            assert (win is None) == (len(options) == 2)
            charges.update(dict(full=16, minimum=lo, paid=count, trade=int(win is None)))
            charges.update("r"+str(x) for x in need)
            front, work = merge(front, options, j)
            total += work
            assert total <= MAX
        assert [list(p) for p in front] == curve["old"]
        yield dict(i=i, layer=layer, name=name, k=k, knots=len(front), work=total,
                   **{a: charges[a] for a in ("full", "minimum", "paid", "trade",
                                              "r1", "r2", "r3", "r4")})


def print_rows(records):
    w = None
    for v in records:
        if w is None:
            w = csv.DictWriter(sys.stdout, fieldnames=list(v), lineterminator="\n")
            w.writeheader()
        w.writerow(v)


if __name__ == "__main__":
    assert __debug__
    print_rows(census())
