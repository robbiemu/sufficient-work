#!/usr/bin/env python3
"""Exact directional prefix checks. Run with Python 3.10+ and no dependencies.

X and trial Y are lists of columns. The screen sees only two reverse LDL
factors after setup. Independent feature-space solves check the intervals and
all codes, including a sample-space fallback from the shortest prefix.
"""
from collections import Counter
from fractions import Fraction as F
import json
from random import Random

from exact_tc_c2_independent import outer_sum, solve
from exact_tc_c2_schur import cell_margin, code, dot, eye, mm, mv, ref_keys, ref_path, transpose


def cg(apply, a, steps):
    """At most steps CG iterations per column, starting at zero."""
    y = [F(0)] * len(a)
    r = p = a
    rr = dot(r, r)
    for _ in range(steps):
        if not rr:
            break
        mp = apply(p)
        alpha = rr / dot(p, mp)
        y = [u + alpha*v for u, v in zip(y, p, strict=True)]
        r = [u - alpha*v for u, v in zip(r, mp, strict=True)]
        new = dot(r, r)
        p = [u + new/rr*v for u, v in zip(r, p, strict=True)]
        rr = new
    return y


def bounds(a, y, apply, lam):
    # Recompute R=A-MY from the proposed Y, even after coarse rounding.
    # L = lam (I + A'Y + Y'R), U = L + R'R.
    r = [[x-z for x, z in zip(t, apply(v), strict=True)] for t, v in zip(a, y, strict=True)]
    k = len(a)
    lo = [[lam*((i == j) + dot(a[i], y[j]) + dot(y[i], r[j]))
           for j in range(k)] for i in range(k)]
    hi = [[lo[i][j] + dot(r[i], r[j]) for j in range(k)] for i in range(k)]
    return lo, hi, r


def factor(j):
    """Write the quadratic as sum_i p_i (u_i - key_i @ u[:i])**2."""
    h = [row.copy() for row in j]
    out = []
    for i in reversed(range(len(h))):
        p = h[i][i]
        if i and p <= 0:
            return None  # Need positivity on the suffix after the first code.
        key = [-v/p for v in h[i][:i]]
        out.append((p, key))
        for t in range(i):
            for s in range(t+1):
                h[t][s] += h[i][t]*key[s]
    return out[::-1]


def screen(low, high, w):
    # As in C2, the first code is exact even on a tie, with no suffix solve.
    out = [code(w[0])]
    visits = []
    if low is None:
        return out, visits
    f = [out[0]-w[0]]
    gap = (high[0][0]-low[0][0])*f[0]**2
    for i in range(1, len(low)):
        pl, kl = low[i]
        pu, ku = high[i]
        zl, zu = dot(kl, f), dot(ku, f)
        assert gap >= 0 and pu >= pl > 0
        radius2 = gap*(1/pl-1/pu)/4
        center = w[i] + (zl+zu)/2
        visits.append((center, radius2, zl, zu))
        q = code(center)
        margin = cell_margin(center, q)
        if margin <= 0 or margin**2 <= radius2:
            break
        out.append(q)
        v = q-w[i]
        f.append(v)
        # Both minimized quadratics advance with the SAME frozen residual.
        gap += pu*(v-zu)**2 - pl*(v-zl)**2
    return out, visits


def fallback(x, lam, w, prefix):
    f = [q-w[i] for i, q in enumerate(prefix)]
    residual = mv(transpose(x[:len(f)]), f) if f or not x else [F(0)]*len(x[0])
    out = prefix.copy()
    for i in range(len(f), len(x)):
        m = outer_sum(x[i:], [F(1)]*(len(x)-i), lam)
        q = code(w[i]-dot(x[i], solve(m, residual)))
        out.append(q)
        residual = [v+(q-w[i])*t for v, t in zip(residual, x[i], strict=True)]
    return out


def direct(j, f):
    """Audit an endpoint by solving the free suffix without the LDL recurrence."""
    i = len(f)
    tail = [row[i:] for row in j[i:]]
    free = solve(tail, [-dot(row[:i], f) for row in j[i:]])
    b = solve(tail, [F(1)] + [F(0)]*(len(tail)-1))[0]
    v = f + free
    return free[0], dot(v, mv(j, v)), b


def check(x, weights, k, steps, denominator=None, trial=None):
    """Run one small bank, checking the reduction separately from the screen."""
    d = len(x)
    if not 1 <= k <= d or not x[0] or not weights:
        raise ValueError("empty or incompatible dimensions")
    if steps < 0 or (denominator is not None and denominator < 1):
        raise ValueError("nonnegative iteration count and positive rounding denominator required")
    n = len(x[0])
    for rows, width in ((x, n), (weights, d), (trial or [], n)):
        if any(len(row) != width or any(not isinstance(t, (int, F)) for t in row) for row in rows):
            raise ValueError("rectangular rational inputs required")
    if trial is not None and len(trial) != k:
        raise ValueError("one trial column per leading column required")
    x = [list(map(F, col)) for col in x]
    lam = sum(dot(t, t) for t in x)/(50*d)
    if lam <= 0:
        raise ValueError("positive activation energy required")
    a, b = x[:k], x[k:]

    def apply(v):
        result = [lam*z for z in v]
        for col in b:
            coeff = dot(col, v)
            for i in range(n):
                result[i] += coeff*col[i]
        return result

    y = trial if trial is not None else [cg(apply, col, steps) for col in a]
    if denominator is not None:
        y = [[F(round(t*denominator), denominator) for t in col] for col in y]
    lo, hi, r = bounds(a, y, apply, lam)
    low, high = factor(lo), factor(hi)
    assert high is not None and lo == transpose(lo)

    # Audit only. The exact solutions below never enter the screen.
    m = outer_sum(b, [F(1)]*len(b), lam) if b else eye(n, lam)
    for j in range(k):
        exact, error = solve(m, a[j]), solve(m, r[j])
        for i in range(k):
            target = lam*((i == j)+dot(a[i], exact))
            assert target == lo[i][j]+lam*dot(r[i], error)
    keys = ref_keys(x, lam)
    partial, rows, visits = [], [], []
    for raw in weights:
        step = F(max(map(abs, raw)), 3) or F(1)
        w = [v/step for v in raw]
        prefix, seen = screen(low, high, w)
        partial.append(prefix)
        rows.append(w)
        visits.append(seen)
    start = min(map(len, partial))
    codes, scalars = [], []
    for w, prefix, seen in zip(rows, partial, visits, strict=True):
        result = prefix if len(prefix) == d else fallback(x, lam, w, prefix[:start])
        truth, values = ref_path(keys, w)
        f = [q-w[i] for i, q in enumerate(prefix)]
        for i, (center, r2, zl, zu) in enumerate(seen, 1):
            left, rl, bl = direct(lo, f[:i])
            right, ru, bu = direct(hi, f[:i])
            assert (zl, zu) == (left, right)
            assert r2 == (ru-rl)*(bl-bu)/4
            assert (values[i]-center)**2 <= r2
        assert prefix == truth[:len(prefix)] and result == truth
        codes.append(result)
        scalars.append(values)
    return dict(prefix=list(map(len, partial)), codes=codes, visits=visits, scalars=scalars,
                inexact=lo != hi, invalid_suffix=low is None)


def observations(x):
    # These determine the adjacent tables and the full sample Gram.
    return ([dot(t, t) for t in x], [dot(t, u) for t, u in zip(x[:-1], x[1:], strict=True)],
            mm(transpose(x), x))


def fd_bridge():
    widths = (2, 3, 4, 6)
    decisions = {}
    lam = F(1, 50)
    for r in widths:
        u, v, *rest = eye(2*r)
        h = [a+b for a, b in zip(u, v, strict=True)]
        previous = None
        for s in (-1, 1):
            x = [[s*t for t in u], v, [0]*(2*r), h] + [a for a in rest[:r-1] for _ in range(3)]
            side = observations(x)
            assert previous is None or side == previous
            previous = side
            assert sum(side[0]) == len(x) == 3*r+1
            # The top 2x2 block has eigenvalues 3,1. Another r-1 axes
            # have energy 3. The sole width-r shrink leaves all zeros.
            gram = eye(2*r, F(0))
            gram[0][:2], gram[1][:2] = [2, 1], [1, 2]
            for i in range(2, r+1):
                gram[i][i] = 3
            assert side[2] == gram

            # P = hh'/2. Use Y = ((I-P)/lam + P/2) A.
            y = []
            for a in x[:2]:
                coeff = dot(h, a)/2
                pa = [coeff*t for t in h]
                y.append([(t-p)/lam+p/2 for t, p in zip(a, pa, strict=True)])
            w = [[F(1, 4), F(3, 8), 3] + [0]*(len(x)-3)]
            test = check(x, w, 2, 0, trial=y)
            assert test["inexact"] and test["prefix"] == [2]
            actual = test["scalars"][0][1]
            center, r2, zl, zu = test["visits"][0][0]
            assert actual == F(3, 8)-s*F(625, 2651)
            assert zl == -s*F(9901, 41996) and zu == -s*F(33, 140)
            assert r2 == (zl-zu)**2/4 > 0
            assert test["codes"][0][1] == int(s < 0)
            decisions[str(s)] = dict(value=str(actual), center=str(center), radius2=str(r2),
                                     code=test["codes"][0][1])
    return dict(widths=widths, certified_prefix=2, second=decisions)


def rotated():
    # Fixed adjacent observations and a mixed first column. The trailing
    # matrix M has two distinct eigenvalues. Round the two-step CG trial
    # to integers before recomputing its residual.
    previous = None
    results = []
    for s in (-1, 1):
        x = [[F(3*s, 5), F(4, 5), 0, 0], [F(4, 5), F(-3*s, 5), 0, 0],
             *eye(4)[2:], [0]*4, *eye(4)]
        side = observations(x)
        assert previous is None or side == previous
        previous = side
        w = [[F(1, 4), 0, 0, 0, 3, F(3, 8), 0, 0, 0]]
        coarse = check(x, w, 6, 1)
        fine = check(x, w, 6, 2, denominator=1)
        assert coarse["invalid_suffix"] and coarse["prefix"] == [1]
        assert fine["prefix"] == [6] and fine["inexact"]
        assert fine["codes"][0][:6] == [0, 0, 0, 0, 3, int(s > 0)]
        center, r2, _, _ = fine["visits"][0][-1]
        assert r2 > 0
        results.append(dict(sign=s, cg1=coarse["prefix"][0], rounded_cg2=fine["prefix"][0],
                            sixth_code=fine["codes"][0][5], center=str(center), radius2=str(r2)))
    return results


def edge_cases():
    # Both ordered endpoints predict code 1. The interior D predicts 0.
    x = [[1, 0], [0, 1], [1, 1], [1, 0]]
    w = [F(1, 4), F(9, 16), 3, 0]
    bad = check(x, [w], 2, 0)
    center, r2, zl, zu = bad["visits"][0][0]
    assert zl == zu == 0 and code(center) == 1
    assert bad["prefix"] == [1] and bad["codes"][0][1] == 0
    assert bad["scalars"][0][1] == F(38249, 79376)

    # Singular and indefinite suffixes stop after the exact first code.
    for t in (1, 2):
        bad_pivot = check([[10], [0]], [[1, 3]], 2, 0, trial=[[0], [t]])
        assert bad_pivot["invalid_suffix"] and bad_pivot["prefix"] == [1]
    # A negative first pivot is harmless when the free suffix is positive.
    assert check([[0], [10]], [[1, 3]], 2, 0, trial=[[2], [10]])["prefix"] == [2]
    assert check([[1]], [[0]], 1, 0)["codes"] == [[0]]
    for x_bad, rows, k, trial in (([], [[1]], 1, None), ([[0]], [[1]], 1, None),
                                  ([[1], []], [[1, 3]], 2, None), ([[1]], [[1, 2]], 1, None),
                                  ([[1]], [[1]], 2, None), ([[1]], [[1]], 1, [[1, 2]])):
        try:
            check(x_bad, rows, k, 0, trial=trial)
        except ValueError:
            continue
        raise AssertionError("accepted malformed input")

    eps = F(1, 2**80)
    for t, even in zip((-5, -3, -1, 1, 3, 5), (-2, -2, 0, 0, 2, 2), strict=True):
        bank = [[F(1, 2), F(t, 2)+e, 3] for e in (-eps, 0, eps)]
        tested = check(eye(3), bank, 3, 1)
        assert tested["prefix"] == [3, 1, 3]
        assert [row[1] for row in tested["codes"]] == [t//2, even, t//2+1]
    # Nonzero radius touching a half-integer. A strict test must decline
    # equality even if the tie would round back into the same cell.
    for s in (-1, 1):
        bank = [[s*F(1, 4), s*(F(77, 304)+e), 3] for e in (-eps, 0, eps)]
        bank.append([s*F(1, 4), 3*s, 0])
        tested = check([[1], [1], [0]], bank, 2, 0)
        assert tested["prefix"] == [2, 1, 1, 2]
        assert [row[1] for row in tested["codes"]] == [0, 0, s, 3*s]
        mid, square, _, _ = tested["visits"][1][0]
        assert cell_margin(mid, code(mid))**2 == square > 0

    return dict(endpoint_code=code(center), actual_code=bad["codes"][0][1],
                actual_value=str(bad["scalars"][0][1]),
                center=str(center), radius2=str(r2), strict_prefix=bad["prefix"][0])


def random_checks(seed=1432, trials=64):
    rng = Random(seed)
    counts = Counter()
    for _ in range(trials):
        n, d = rng.randint(1, 4), rng.randint(3, 7)
        k = rng.randint(2, d)
        x = [[F(rng.randint(-3, 3), rng.randint(1, 4)) for _ in range(n)] for _ in range(d)]
        if not any(map(any, x)):
            x[0][0] = F(1)
        w = [[F(rng.randint(-16, 16), rng.randint(1, 5)) for _ in range(d)] for _ in range(3)]
        # The iteration budgets can coincide for n=1,2. Count evaluations.
        for steps, den in ((0, None), (1, None), (2, None), (n, 8), (n, None)):
            audit = check(x, w, k, steps, den)
            if steps == n and den is None:
                assert not audit["inexact"]
            counts.update(banks=1, invalid_suffixes=int(audit["invalid_suffix"]),
                          inexact_banks=int(audit["inexact"]), checked_codes=d*len(w),
                          enclosures=sum(map(len, audit["visits"])),
                          prefix_codes=sum(audit["prefix"]),
                          fallback_codes=(d-min(audit["prefix"]))*sum(p < d for p in audit["prefix"]))
    return dict(seed=seed, trials=trials, **counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    print(json.dumps(dict(fd_bridge=fd_bridge(), rotated=rotated(), endpoint_trap=edge_cases(),
                          random=random_checks()), indent=2))
