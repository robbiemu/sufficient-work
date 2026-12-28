"""Small exact top-k comparisons and two synthetic receipt failures."""
from fractions import Fraction as F
from itertools import chain, combinations, product, repeat
from math import gcd
from pathlib import Path
from random import Random
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "span"))
import critical
import polytope
import regions
import regions_checked


def oracle(tables, chosen):
    """Project onto radius by Fourier–Motzkin elimination. Ties favor low IDs."""
    rows = {}
    def add(dst, a, strict):
        g = gcd(*a) or 1
        key = tuple(x//g for x in a)
        dst[key] = strict or dst.get(key, False)

    # Eliminate q3 by substitution. Each row dots (q0,q1,q2,r,1).
    for i in range(4):
        add(rows, [4*((i == j)-(i == 3)) for j in range(3)] + [1, 4*(i == 3)-1], False)
    for table, yes in zip(tables, chosen):
        for i, j in product(yes, set(range(len(table)))-set(yes)):
            h = [a-b for a,b in zip(table[i], table[j])]
            add(rows, [x-h[3] for x in h[:3]]+[0, h[3]], i > j)
    for _ in range(3):
        new = {a[1:]: s for a,s in rows.items() if a[0] == 0}
        for a,s in rows.items():
            if a[0] > 0:
                for b,t in rows.items():
                    if b[0] < 0:
                        add(new, [a[0]*y-b[0]*x for x,y in zip(a[1:],b[1:])], s or t)
        rows = new
    lo, hi = (F(0), False), (F(1), False)
    for (a,b), strict in rows.items():
        if a > 0:
            lo = max(lo, (F(-b, a), strict))
        elif a < 0:
            candidate = (F(-b, a), strict)
            if (-candidate[0], candidate[1]) > (-hi[0], hi[1]):
                hi = candidate
        elif b < 0 or (b == 0 and strict):
            return None
    if lo[0] < hi[0] or (lo[0] == hi[0] and not (lo[1] or hi[1])):
        return lo
    return None


def examples():
    a, b = (3,-5,-5,-5), (-5,3,-5,-5)
    zero, low = (0,)*4, (-9,)*4
    def neg(v):
        return tuple(-x for x in v)
    yield 1, ((a, zero), (zero, low))
    yield 1, ((zero, a), (zero, low))
    yield 1, ((zero, a), (zero, a))
    yield 1, ((zero, a, neg(a)), (zero, low, low))
    yield 1, ((zero, a, neg(a)), (zero, (-1,7,-1,-1), (1,-7,1,1)))
    yield 1, ((zero, (0,1,1,1)), (zero, low))
    fan = [tuple(4*(i == j)-1 for j in range(4)) for i in range(4)]
    yield 1, ([zero]+fan, [zero]*5)
    yield 2, ((a, a, b, b), (zero, neg(a), zero, a))
    rng = Random(463)
    for _ in range(8):
        yield 2, [[[rng.randrange(-2,3) for _ in range(4)] for _ in range(4)] for _ in range(2)]


def geometry():
    cases = choices = infeasible = excluded = balls = 0
    for k,tables in examples():
        cases += 1
        expected = {}
        for sets in product(combinations(range(len(tables[0])), k), repeat=2):
            pair = tuple(sum(1<<j for j in s) for s in sets)
            v = oracle(tables, sets)
            choices += 1
            infeasible += v is None
            if v is not None:
                expected[pair] = v
                excluded += v[1]
            got = critical.first(tables, k, lambda p: p != pair, lambda: False, 5000)
            assert got["status"] == "complete"
            w = got["witness"]
            assert (None if not w else (F(got["radius"]), not w["hit"])) == v
            if w:
                assert w["masks"] == pair
        for r in sorted(set(regions.R) | {r for r,s in expected.values() if r}):
            pairs = set()
            def collect(a,p):
                pairs.add(a)
                return True
            result = polytope.walk(tables, r, k, collect, lambda: None, 5000)
            assert result["status"] == "complete"
            assert pairs == {p for p,v in expected.items() if v <= (r,False)}
            balls += 1
    print("Tables, mask pairs, infeasible, open minima, closed balls",
          cases, choices, infeasible, excluded, balls)

    # First open and then attained bad states at the same minimum.
    t = [[(3,-1,-1,-1), (0,)*4], [(0,)*4, (-1,)*4]]
    states = [critical.first(t, 1, lambda p: False, lambda: False, l) for l in (4,5,6)]
    assert [z["status"] for z in states] == ["cap","cap","complete"]
    assert states[0]["witness"] is None and states[1]["radius"] == states[2]["radius"] == "0"
    assert not states[1]["witness"]["hit"] and states[2]["witness"]["hit"]
    assert critical.first(t,1,lambda p: True,lambda: True,100)["status"] == "cap"
    for status, limit in (("cap",0),("witness",1)):
        z = polytope.walk(t, F(1), 1, lambda a,p: False, lambda: None, limit)
        assert z["status"] == status and z["tree"] is None
    print("A cap after an open witness can hide an attained failure at the same radius")


def receipts():
    # Blocks A, B, C have 16 rows each. Head selects A. Full selects B at
    # q3 >= q2 and C otherwise. Only C carries the extra orthogonal component.
    D = 2**51
    v = np.array([1]*48+[-3]*16, dtype=float)
    u = np.zeros(64)
    u[32],u[48] = 1,-1
    g = D*np.eye(68)
    g[:64,:64] += (17*D//64)*np.outer(v,v)+np.outer(u,u)
    a,b,c = [65535<<(16*i) for i in range(3)]
    test = regions.evaluator(regions.paid.positive(g)[0][:64,:64].tolist())
    assert test((a,b)) == (True,0.8) and test((a,c)) == (False,0.8)
    head = [[int(i < 16)]*4 for i in range(64)]
    full = [[-1]*4]*16 + [[0,0,0,1]]*16 + [[0,0,1,0]]*16 + [[-1]*4]*16
    paths = [[[0,False,(a,b)]] + ([[0,True,(a,c)]] if j == 2 else []) for j in range(4)]
    data = dict(subject="synthetic", idx=0, tables=[head,full], paths=paths)

    def run(mod, times):
        with patch.object(mod, "read", return_value=(data,g[None],"synthetic")), \
             patch.object(mod, "perf_counter", side_effect=times):
            return list(mod.one(data, None, 1)["regions"].values())

    old = run(regions, repeat(0))
    assert old[0]["status"] == "witness" and test(old[0]["arg"][0])[0]
    def stop_after_first():
        return chain([0,0,0], repeat(2))
    try:
        run(regions, stop_after_first())
    except AssertionError as exc:
        tb = exc.__traceback__
        while tb.tb_next:
            tb = tb.tb_next
        assert tb.tb_frame.f_code is regions.one.__code__ and tb.tb_lineno == 128
    else:
        raise AssertionError("Frozen timeout failure missing")
    for times in (repeat(0), stop_after_first()):
        assert all(z["status"] == "witness" and z["arg"][0] == (a,c)
                   for z in run(regions_checked, times))
    assert all(z["status"] == "cap" and z["arg"] is None
               for z in run(regions_checked, chain([0],repeat(2))))
    print("Frozen receipts reproduce passing arg and timeout assertion")
    print("Corrected receipts preserve the failing arg, reuse it or report cap")


if __name__ == "__main__":
    assert __debug__
    geometry()
    receipts()
