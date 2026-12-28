"""Exact search over shared weight switches and independent activation blocks.

L[g][j][w][x] in 2^-532 units. Eight blocks of eight columns, four per task.
"""
from hashlib import sha256
from itertools import product

import frontier as ft
import loss_sketch as ls

try:
    from night_guard import poll
except ImportError:
    def poll(*args, **kwargs):
        pass

BOTH = (0, 1)
LIMIT = 50_000_000
STATES = 1_000_000


def choice(x, j):
    return (x >> j) & 1


def check_table(rows):
    assert rows and all(len(row) == 8 for row in rows)
    for row in rows:
        for block in row:
            assert len(block) == 2
            assert all(len(p) == 2 and all(type(v) is int and v >= 0 for v in p)
                       for p in block)


def direct(rows, w, x):
    return tuple(sum(row[j][choice(w, i)][choice(x, j)] for i, row in enumerate(rows)
                     for j in range(b, b+4)) for b in (0, 4))


def matrix(rows, x):
    return [[tuple(sum(row[j][w][choice(x, j)] for j in range(b, b+4)) for b in (0, 4))
             for w in BOTH] for row in rows]


def five(rows, m, k):
    """Pack and decode every table. Parse all signed jumps, interactions and a grid."""
    check_table(rows)
    assert len(rows)*64 == m
    encoded, read = [], []
    for x in [0, 17, 34, 68, 136]:
        u, v = ls.grouped_coefficients(matrix(rows, x), 1)
        wire = ls.pack(m, k, u, v)
        assert ls.unpack(wire) == (m, k, u, v)
        encoded.append(wire)
        read.append((u, v))
    base, steps = read[0]
    count = 0
    mismatch, changes = 0, 0
    for t in BOTH:
        for a in range(4):
            j = a+4*t
            offsets, deltas = read[a+1]
            assert offsets[t]-base[t] == sum(row[j][0][1]-row[j][0][0] for row in rows)
            for i, row in enumerate(rows):
                p = 2*i+t
                diff = deltas[p]-steps[p]
                block = row[j]
                assert diff == block[1][1]-block[0][1]-block[1][0]+block[0][0]
                count += 1
                changes += diff != 0
    masks = [(1 << len(rows))-1, sum(1 << i for i in range(0, len(rows), 2))]
    masks = [0, *masks, masks[0]^masks[1]]
    for w in masks:
        points = [ls.evaluate(o, d, w) for o, d in read]
        assert points[0] == direct(rows, w, 0)
        for x in range(16):
            actual = direct(rows, w, 17*x)
            for t in BOTH:
                value = points[0][t]+sum(points[b+1][t]-points[0][t] for b in range(4) if choice(x,b))
                assert actual[t] == value
                naive = points[0][t]+sum(read[b+1][0][t]-base[t] for b in range(4) if choice(x,b))
                mismatch += naive != value
    return dict(hashes=[sha256(s).hexdigest() for s in encoded],
                bytes=[len(s) for s in encoded], worst_bytes=5*ls.fixed_bytes(m, k),
                interactions=count, nonzero=changes, errors_reuse=mismatch, grid_tests=128)


def bounds(columns):
    pairs = [(min(v), max(v)) for v in columns]
    return sum(x for x, y in pairs), sum(y for x, y in pairs)


def reduce_box(rows, baseline=False):
    weights = [BOTH for _ in rows]
    inputs = [(0,) if baseline else BOTH for _ in range(8)]
    steps = []
    while True:
        changed = False
        for j, opts in enumerate(inputs):
            if len(opts) == 1:
                continue
            lo, hi = bounds([[r[j][w][1]-r[j][w][0] for w in weights[i]]
                             for i, r in enumerate(rows)])
            if lo >= 0 or hi <= 0:
                value = int(lo < 0)
                steps.append(["x", j, value, lo, hi])
                inputs[j] = (value,)
                changed = True
        for i, opts in enumerate(weights):
            if len(opts) == 1:
                continue
            row = rows[i]
            span = [bounds([[row[j][1][x]-row[j][0][x] for x in inputs[j]]
                            for j in range(b,b+4)]) for b in (0, 4)]
            lo, hi = min(x for x, y in span), max(y for x, y in span)
            if lo >= 0 or hi <= 0:
                value = int(lo < 0)
                steps.append(["w", i, value, *span])
                weights[i] = (value,)
                changed = True
        if not changed:
            break
    return weights, inputs, steps


class Stop(Exception):
    pass


class Meter:
    """Budget logical candidates before any merge, including the old-problem comparison."""
    def __init__(self, limit=LIMIT, slots=STATES):
        self.used = self.peak = 0
        self.limit, self.slots = limit, slots
        self.operations = 0

    def reserve(self, count, need):
        assert count >= 0 and need >= count
        if self.used + count > self.limit or need > self.slots:
            raise Stop(dict(used=self.used, extra=count, slots=need, peak=self.peak))
        self.used += count
        self.peak = max(self.peak, need)
        self.operations += 1


def merge(a, b):
    i = j = 0
    out = []
    while i < len(a) or j < len(b):
        if j == len(b) or (i < len(a) and a[i] <= b[j]):
            point = a[i]
            i += 1
        else:
            point = b[j]
            j += 1
        if not out or point[1] < out[-1][1]:
            out.append(point)
    return out


def solve(rows, meter, baseline=False, retained=0):
    allowed, choices, steps = reduce_box(rows, baseline)
    front = []
    branches = []
    for bits in product(*choices):
        poll()
        x = sum(t << i for i, t in enumerate(bits))
        table = matrix(rows, x)
        const = [0, 0]
        mask = 0
        for j, opts in enumerate(allowed):
            if len(opts) == 1:
                s, = opts
                const = [a+b for a, b in zip(const, table[j][s])]
                mask |= s << j
                table[j] = [(0, 0), (0, 0)]
        (b, a, w), shifts = ft.reduce_choices(table)
        assert not w & mask
        hold = retained + len(front)
        meter.reserve(1, hold+1)
        states = [(b+const[1], a+const[0], mask|w|(x << len(rows)))]
        before = meter.used
        for cost, gain, bit in sorted(shifts, key=ft.rate, reverse=True):
            poll()
            n = len(states)
            meter.reserve(2*n, hold+3*n)
            states = ft.transition(states, cost, gain, 1 << bit)
        branches.append(dict(x=x, trades=len(shifts), width=len(states), work=meter.used-before))
        if not front:
            front = states
        else:
            n = len(front)+len(states)
            meter.reserve(n, retained+2*n)
            front = merge(front, states)
        del states
    assert all(a[0] < b[0] and a[1] > b[1] for a, b in zip(front, front[1:]))
    mask = (1 << len(rows))-1
    for b, a, state in front:
        poll()
        assert direct(rows, state & mask, state >> len(rows)) == (a, b)
    return front, dict(reductions=steps, choices_x=[list(u) for u in choices],
                       remaining_w=sum(len(v) == 2 for v in allowed), branches=branches)


def comparison(old, new):
    """On the common feasible ray the step functions change only at their knots."""
    assert new[0][0] <= old[0][0] and new[-1][1] <= old[-1][1]
    prev = now = -1
    i = j = 0
    gains = []
    while i < len(old) or j < len(new):
        b = min([s[t][0] for s, t in [(old, i), (new, j)] if t < len(s)])
        if i < len(old) and old[i][0] == b:
            prev = old[i][1]
            i += 1
        if j < len(new) and new[j][0] == b:
            now = new[j][1]
            j += 1
        if prev != -1:
            assert 0 <= now <= prev
            gains.append((prev-now, b))
    return dict(cells=len(gains), improved=sum(v > 0 for v, _ in gains),
                minimum=min(gains), maximum=max(gains),
                feasible_gain=old[0][0]-new[0][0], endpoint_gain=old[-1][1]-new[-1][1])


def both(rows, meter):
    check_table(rows)
    old, original = solve(rows, meter, True)
    new, joint = solve(rows, meter, False, len(old))
    return dict(original=original, joint=joint, old=old, new=new,
                changes=comparison(old, new), trace=vars(meter))


def blind(rows, meter, retained=0):
    """A separately ordered exhaustive check. Minimize each task's activation bits per mask."""
    n = 1 << len(rows)
    meter.reserve(n, retained+2*n)
    candidates = []
    for w in range(n):
        if not w % 128:
            poll()
        totals, bits = [0, 0], 0
        for j in range(8):
            val, x = min((sum(row[j][choice(w, i)][x] for i, row in enumerate(rows)), x)
                         for x in BOTH)
            bits |= x << j
            totals[j//4] += val
        candidates.append((totals[1], totals[0], w | (bits << len(rows))))
    candidates.sort()
    return merge(candidates, [])
