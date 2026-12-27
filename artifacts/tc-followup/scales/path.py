"""Enumerate all changes of the readout's success labels along the fixed scale ray."""
from bisect import bisect_left, bisect_right
from contextlib import redirect_stdout
from itertools import combinations
import json
from panels import (IDS, Panel, REPORT, TAGS, TASKS, combine, compare, discord,
                    forms, load, order, query, scores, verify)
from roots import BITS, GRID, difference, mul, roots, value

NAMES = ("kendall", "recall", "exact", "centered", "raw")
CONTROLS = {"1/16": (1, 257), "1": (1, 2), "16": (256, 257)}


def bits(m, h, c, raw):
    return "".join("1" if flag else "0" for flag in (m <= 504, h >= 12, h == 16, c, raw))


def ranking(components, n):
    assert min(query(g, n) for g in components) > 0
    dots, lengths = [], []
    for triplet in zip(*(scores(g, n) for g in components), strict=True):
        d, y = zip(*triplet, strict=True)
        assert min(y) > 0
        dots.append(d)
        lengths.append(y)
    squares = [mul(x, x) for x in dots]
    zeros = [set(roots(d)) for d in dots]
    swaps, rejected = [], 0
    for i, j in combinations(IDS, 2):
        # Compare the squared cosines. Opposite signs cannot tie.
        p = difference(mul(squares[i], lengths[j]), mul(squares[j], lengths[i]))
        for cell in roots(p):
            assert cell not in zeros[i] and cell not in zeros[j]
            if value(dots[i], cell)*value(dots[j], cell) > 0:
                swaps.append((cell, i, j))
            else:
                rejected += 1
    swaps.sort()
    assert len({c for c, i, j in swaps}) == len(swaps)
    return swaps, rejected


def direction(components, a, b, centered):
    x, y, z = zip(*(forms(g, a, b, centered) for g in components), strict=True)
    assert min(x+y) > 0
    p = difference(mul(z, z), mul(x, y), 25, 16)
    valid = []
    for cell in roots(p):
        # The positive side of p has nonzero z throughout this bracket
        # up to the root, since x,y>0. Only positive cosines pass.
        k = cell if value(p, cell) > 0 else cell+1
        if value(z, k) > 0:
            valid.append(cell)
    return (z[0] > 0 and p[0] > 0), valid


def run(panel, n):
    g = panel.components
    a = order(panel.head, n)
    rank = {v: i for i, v in enumerate(a)}
    selected = set(a[:16])
    b = order(panel.key, n)
    start = b[:]
    m = discord(a, b)
    h = len(selected & set(b[:16]))
    swaps, rejected = ranking(g, n)
    events = []
    masks = set()
    dirs = {}
    changes = 0
    fixed = {}
    points = sorted((GRID*u//v, tag) for tag, (u, v) in CONTROLS.items())

    def emit(cell, side, cause):
        nonlocal labels
        new = bits(m, h, *passes)
        if new != labels:
            events.append([str(cell), new, side, cause])
            labels = new

    def segment(left):
        nonlocal passes, pending
        mask = tuple(sorted(b[:16]))
        masks.add(mask)
        if mask not in dirs:
            dirs[mask] = [direction(g, a, mask, flag) for flag in (True, False)]
        passes, pending = [], []
        for j, (initial, crossings) in enumerate(dirs[mask]):
            k = bisect_left(crossings, left)
            assert k == len(crossings) or crossings[k] != left
            passes.append(initial ^ (k % 2 == 1))
            pending.extend((c, j) for c in crossings[k:])
        pending.sort(reverse=True)

    passes = pending = None
    segment(-1)
    initial = labels = bits(m, h, *passes)
    for cell, i, j in swaps+[(GRID, None, None)]:
        while pending and pending[-1][0] < cell:
            r, k = pending.pop()
            passes[k] = not passes[k]
            emit(r, "R" if passes[k] else "L", NAMES[k+3])
        assert not pending or pending[-1][0] > cell
        while points and points[0][0] < cell:
            at, tag = points.pop(0)
            fixed[tag] = (b[:], m, h)
        if i is None:
            break
        assert not points or points[0][0] > cell
        s, t = b.index(i), b.index(j)
        assert abs(s-t) == 1
        u = min(s, t)
        old, new = b[u:u+2]
        b[u], b[u+1] = new, old
        m += 1 if rank[old] < rank[new] else -1
        if u == 15:
            changes += 1
            h += int(new in selected)-int(old in selected)
            assert h == len(selected & set(b[:16]))
            segment(cell)
        emit(cell, "L" if old < new else "R", f"{i}={j}")
    assert all(int(u[0]) < int(v[0]) for u, v in zip(events, events[1:]))
    assert b == order(panel.query, n) and m == discord(a, b)
    assert not points
    for label, mat, current in [(initial, panel.key, start), (labels, panel.query, b)]:
        d, l, c, raw = compare(a, current, mat)
        assert label == bits(d, l, c >= .8, raw >= .8)
    controls = {}
    cells = [int(e[0]) for e in events]
    for tag, (u, v) in CONTROLS.items():
        t = v-u
        mat = combine(list(zip([t*t, t*u, u*u], g, strict=True)))
        current = order(mat, n)
        d, l, c, raw = compare(a, current, mat)
        assert fixed[tag] == (current, d, l)
        at = GRID*u//v
        assert at not in cells
        j = bisect_right(cells, at)
        assert (events[j-1][1] if j else initial) == bits(d, l, c >= .8, raw >= .8)
        controls[tag] = dict(m=d, hits=l, cos=round(c, 12), raw=round(raw, 12),
                             flags=bits(d, l, c >= .8, raw >= .8), reference=current[:16])
    return dict(initial=initial, events=events, changes=changes, masks=len(masks), first=a[:16],
                swaps=len(swaps), opposite_sign=rejected, controls=controls)


def main():
    import sys
    assert __debug__
    with redirect_stdout(sys.stderr):
        verify()
    report = load(REPORT)
    bank = {}
    for task in TASKS:
        panel = Panel(task, report)
        bank[task] = {tag: run(panel, n) for tag, n in TAGS.items()}
    allcells = [e[0] for row in bank.values() for request in row.values() for e in request["events"]]
    assert len(set(allcells)) == len(allcells)
    print(json.dumps(dict(bits=BITS, metrics=NAMES, rows=bank), separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
