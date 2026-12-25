"""Apply a single work and storage budget to both fixed-weight policies.

The core solver lives in frontier.py. Costs in the input rows are (D1,D2).
Output points are (D2,D1,mask). This module also charges a small exhaustive
control against the same expansion allowance. No capped table is called infeasible.
"""
from fractions import Fraction
from itertools import pairwise
from time import perf_counter

from frontier import (grouped, reduce_choices, expected, evaluate, deterministic,
                      ResourceLimit, curve_digest, at, verify_choice)

RESIDENT = 1_000_000
EXPANSIONS = 50_000_000


def strict(points):
    return all(a < c and b > d for (a,b,_),(c,d,_) in pairwise(points))


def all_assignments(table, tick):
    """A second solver over the same table. No dominance or clipping shortcuts."""
    n = 1 << len(table)
    pairs = []
    for i in range(n):
        if i % 4096 == 0:
            tick()
        pairs.append(evaluate(table,i))
    pairs.sort()
    ans = []
    for p in pairs:
        if not ans or p[1] < ans[-1][1]:
            ans.append(p)
    return ans


def lower_hull_check(points, mix):
    """Every exposed vertex persists, every integer point is above its segment."""
    assert points[0] == mix[0] and points[-1] == mix[-1]
    i = 0
    for p in points:
        if p == mix[i]:
            continue
        assert i+1 < len(mix)
        if p == mix[i+1]:
            i += 1
            continue
        b,a,_ = mix[i]
        y,x,_ = mix[i+1]
        assert b < p[0] < y
        assert (p[1]-a)*(y-b) >= (x-a)*(p[0]-b)
    assert i+1 == len(mix)


def probes(table, mixed, det, default, clipped):
    base = mixed[0][0]
    values = [base-1, base, Fraction(base+mixed[-1][0],2),
              mixed[-1][0], default[0], clipped[0]]
    answers, query_s, checks_s = [], 0., 0.
    for b in values:
        t = perf_counter()
        got = [at(mixed,b,True)]
        if det is not None:
            got.append(at(det,b))
        query_s += perf_counter()-t
        t = perf_counter()
        for answer in got:
            verify_choice(table,b,answer)
        if len(got) == 2 and got[0] is not None:
            assert got[0][0] <= got[1][0]
        checks_s += perf_counter()-t
        answers.append([str(b),*[None if a is None else str(a[0]) for a in got]])
    return dict(probes=answers, queried_s=query_s, witness_s=checks_s)


def solve(rows, width, work, memory, control=False, tick=lambda:None):
    begin = perf_counter()
    table = grouped(rows,width)
    base, shifts = reduce_choices(table)
    # Retain room for the exposed curve, endpoints, current probes, and the
    # scalar control. Both deterministic lists together use at most 3*s
    # during a merge from s points. The hull check below is streamed.
    reserve = len(shifts)+1+64
    if memory < reserve+1:
        raise ValueError("metadata exceeds provision")
    all0 = evaluate(table,0)
    all1 = evaluate(table,(1 << len(table))-1)
    started = perf_counter()
    mixed = expected(base,shifts)
    after = perf_counter()
    record = dict(width=width, blocks=len(table), conflicts=len(shifts),
                  mixed_count=len(mixed), absmax=all0[:2], clipped=all1[:2],
                  group_s=started-begin, expected_s=after-started,
                  first=mixed[0][:2], last=mixed[-1][:2], reserve=reserve,
                  start_work=work, start_slots=memory)
    assert strict(mixed) and mixed[0] == base and len(mixed) <= reserve-64
    n = 1 << len(table) if control else 0
    # Conservative charge for an exhaustive binary prefix tree including
    # the root, even though this control only visits complete assignments.
    control_work = 2*n-1 if control else 0
    if control and (len(table)>16 or 3*n+reserve > memory or control_work > work):
        raise ValueError("exhaustive setup outside budget")
    start = perf_counter()
    try:
        det, info = deterministic(base,shifts,memory-reserve,work-control_work,tick)
        expanded = info["expanded"]
        sizes = info["sizes"]
        record.update(completed=True, count=len(det), high_states=max(sizes),
                      high_pair=max((x+y for x,y in pairwise(sizes)),default=1))
    except ResourceLimit as exc:
        det = None
        info = exc.args[0]
        expanded = info["expanded"]
        record.update(completed=False, refusal=info)
    record.update(expanded=expanded, deterministic_s=perf_counter()-start,
                  control_expanded=control_work)
    tick()
    start = perf_counter()
    record["mixed_sha256"] = curve_digest(mixed)
    if det is not None:
        assert strict(det)
        lower_hull_check(det,mixed)
        record["deterministic_sha256"] = curve_digest(det)
    record["curve_checks_s"] = perf_counter()-start
    if control:
        # det has at most n points. Retain det, all n pairs, and <= n answers.
        assert det is not None and len(det) <= n
        t = perf_counter()
        oracle = all_assignments(table,tick)
        record.update(exhaustive_s=perf_counter()-t, assignments=n)
        t = perf_counter()
        assert len(oracle) == len(det) and all(x[:2] == y[:2] for x,y in zip(oracle,det,strict=True))
        record["compare_s"] = perf_counter()-t
        del oracle
    record.update(probes(table,mixed,det,all0,all1))
    t = perf_counter()
    # The table is always saved. Emit all masks for compact tile staircases.
    # Larger staircases and the row policy are reproduced from those rows.
    emitted = 0
    if width == 64 and det is not None and 2*(len(mixed)+len(det))+64 <= memory and len(det) <= 100_000:
        for key,curve in (("expected",mixed),("deterministic",det)):
            record[key] = [[b,a,format(m,"x")] for b,a,m in curve]
        emitted = len(mixed)+len(det)
    record.update(output_points=emitted, output_s=perf_counter()-t, total_s=perf_counter()-begin)
    return record


def compare(rows, tick=lambda:None, work=EXPANSIONS, memory=RESIDENT):
    """Hold tile output when measuring row policy, charging every live point."""
    start = perf_counter()
    if len(rows) > 100_000 or work < 0 or memory < 2:
        raise ValueError("unsupported workspace size")
    tiled = solve(rows,64,work,memory,len(rows)<=1024,tick)
    used = tiled["expanded"]+tiled["control_expanded"]
    if not 0 <= used <= work:
        raise AssertionError("tile work")
    tick()
    # Leave room too for endpoints, the six budget checks and baseline pairs.
    row = solve(rows,1,work-used,memory-tiled["output_points"]-64,False,tick)
    used += row["expanded"]
    assert used <= work and tiled["absmax"] == row["absmax"] and tiled["clipped"] == row["clipped"]
    assert all(row[k][j] <= tiled[k][j] for k,j in (("first",0),("last",1)))
    return dict(tiled=tiled, row=row, expanded=used, total_s=perf_counter()-start)
