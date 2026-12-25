"""Two calibrated choices per independent output group, both products charged.

Costs always ordered (first loss, second loss). A frontier point is
(second loss, first loss, row-choice mask). One means 7/8 clipping.
"""
from bisect import bisect_right
from fractions import Fraction
import hashlib
from itertools import groupby
import math
from time import perf_counter


class ResourceLimit(Exception):
    """No feasible/infeasible conclusion follows from this event."""


def grouped(rows, width):
    if type(width) is not int or width < 1 or not rows:
        raise ValueError("bad grouping")
    out = []
    for i in range(0, len(rows), width):
        block = rows[i:i+width]
        out.append(tuple(tuple(sum(row[j][k] for row in block) for k in range(2)) for j in range(2)))
    return out


def evaluate(rows, mask):
    if not (type(mask) is int and 0 <= mask < 1 << len(rows)):
        raise ValueError("invalid mask")
    a = b = 0
    for i, options in enumerate(rows):
        x, y = options[(mask >> i) & 1]
        a += x
        b += y
    return b, a, mask


def reduce_choices(rows):
    if not rows:
        raise ValueError("empty groups")
    b = a = mask = 0
    shifts = []
    for i, row in enumerate(rows):
        if (len(row) != 2 or any(len(pair) != 2 for pair in row) or
                any(type(x) is not int or x < 0 for pair in row for x in pair)):
            raise ValueError("require two pairs of nonnegative integer costs")
        ref = min((0, 1), key=lambda j: (row[j][1], row[j][0], j))
        x, y = row[ref]
        ax, by = row[1-ref]
        a += x
        b += y
        mask |= ref << i
        if ax < x:
            assert by > y
            shifts.append((by-y, x-ax, i))
    return (b, a, mask), shifts


def rate(t):
    return Fraction(t[1], t[0])


def expected(base, shifts):
    """The sorted deterministic endpoints of all exposed segments."""
    out = [base]
    b, a, mask = base
    for _, group in groupby(sorted(shifts, key=rate, reverse=True), key=rate):
        for cost, gain, i in group:
            b, a, mask = b+cost, a-gain, mask ^ (1 << i)
        out.append((b, a, mask))
    return out


def transition(states, cost, gain, bit):
    """Linear merge of a decreasing staircase with a translated copy."""
    i = j = 0
    count = len(states)
    dest = []
    while i < count or j < count:
        if j == count or (i < count and states[i][0] < states[j][0]+cost):
            state = states[i]
            i += 1
        else:
            b, a, mask = states[j]
            state = b+cost, a-gain, mask ^ bit
            j += 1
            if i < count and states[i][0] == state[0]:
                state = min(state, states[i])
                i += 1
        if not dest or state[1] < dest[-1][1]:
            dest.append(state)
    return dest


def deterministic(base, shifts, memory=1_000_000, work=50_000_000, tick=lambda: None):
    states = [base]
    sizes, expanded = [1], 0
    # Start with steep trades. This affects intermediate work, never the value.
    for cost, gain, i in sorted(shifts, key=rate, reverse=True):
        tick()
        # Both current and next rows live during a transition. The next
        # row contains at most twice as many points as the current row.
        if 3*len(states) > memory or expanded + 2*len(states) > work:
            raise ResourceLimit(dict(next_group=i, before=len(states), expanded=expanded,
                                     worst_resident=3*len(states), sizes=sizes))
        expanded += 2*len(states)
        states = transition(states, cost, gain, 1 << i)
        sizes.append(len(states))
    return states, dict(sizes=sizes, expanded=expanded)


def at(points, budget, randomized=False):
    """None means infeasible. Return loss and a mixture of at most two masks."""
    i = bisect_right(points, budget, key=lambda row: row[0])-1
    if i < 0:
        return None
    b, a, mask = points[i]
    if not randomized or i+1 == len(points) or budget == b:
        return Fraction(a), ((mask, Fraction(1)),)
    y, x, high = points[i+1]
    w = Fraction(budget-b, y-b)
    return Fraction(a) + w*(x-a), ((mask, 1-w), (high, w))


def staircase(points):
    return all(x[0] < y[0] and x[1] > y[1] for x, y in zip(points, points[1:]))


def hull(points):
    out = []
    for p in points:
        while len(out) >= 2:
            x, y = out[-2:]
            if (x[1]-y[1])*(p[0]-y[0]) > (y[1]-p[1])*(y[0]-x[0]):
                break
            out.pop()
        out.append(p)
    return out


def curve_digest(points):
    h = hashlib.sha256()
    for b, a, mask in points:
        h.update(f"{b} {a} {mask:x}\n".encode("ascii"))
    return h.hexdigest()


def verify_choice(table, budget, answer):
    if answer is None:
        assert sum(min(x[1], y[1]) for x, y in table) > budget
        return
    val, choices = answer
    assert all(w > 0 for _, w in choices) and sum(w for _, w in choices) == 1
    got = [(evaluate(table, mask), w) for mask, w in choices]
    assert sum(p[1]*w for p, w in got) == val
    assert sum(p[0]*w for p, w in got) <= budget


def summarize(rows, width, emit=False, tick=lambda: None):
    begin = perf_counter()
    table = grouped(rows, width)
    base, shifts = reduce_choices(table)
    end = perf_counter()
    mixed = expected(base, shifts)
    after = perf_counter()
    out = dict(width=width, blocks=len(table), conflicts=len(shifts), mixed_count=len(mixed),
               mixed_sha256=curve_digest(mixed), group_s=end-begin, expected_s=after-end,
               absmax=evaluate(table, 0)[:2], clipped=evaluate(table, (1 << len(table))-1)[:2])
    t = perf_counter()
    try:
        det, info = deterministic(base, shifts, tick=tick)
        out.update(completed=True, count=len(det), expanded=info["expanded"],
                   high_states=max(info["sizes"]), high_pair=max(
                       (x+y for x,y in zip(info["sizes"], info["sizes"][1:])), default=1))
    except ResourceLimit as exc:
        det = None
        out.update(completed=False, refusal=exc.args[0])
    out["deterministic_s"] = perf_counter()-t
    t = perf_counter()
    assert staircase(mixed) and mixed[0] == base
    if det is not None:
        assert staircase(det) and hull(det) == mixed
        out["deterministic_sha256"] = curve_digest(det)
    if emit:
        out["expected"] = [(b, a, format(m, "x")) for b, a, m in mixed]
        if det is not None:
            out["deterministic"] = [(b, a, format(m, "x")) for b, a, m in det]
    # Check both endpoints, a budget just below feasibility, and possible
    # unsupported solutions at the midpoint and at the default budgets.
    budgets = [base[0]-1, base[0], Fraction(base[0]+mixed[-1][0], 2),
               mixed[-1][0], out["absmax"][0], out["clipped"][0]]
    out["probes"] = []
    query = 0.
    for b in budgets:
        tick()
        t0 = perf_counter()
        choices = [at(mixed, b, True)]
        if det is not None:
            choices.append(at(det, b))
        query += perf_counter()-t0
        for answer in choices:
            verify_choice(table, b, answer)
        out["probes"].append([str(b), *[None if c is None else str(c[0]) for c in choices]])
    out.update(queried_s=query, checks_s=perf_counter()-t-query, total_s=perf_counter()-begin)
    return out
