#!/usr/bin/env python3
"""Compare the decision proofs' executable definitions to the Python screens."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import nextafter
from pathlib import Path
from random import Random
from struct import Struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from audit_tc_c2_directional import decide as integer_decision
from audit_tc_c2_directional import lattice, propose
from exact_tc_c2_directional import fallback
from exact_tc_c2_schur import ref_keys, ref_path
from replay_tc_c2_packed import HEADER, make_summary, screen, upper_root
from replay_tc_t2_certified import decide, exact_pair


def lean(name, *args):
    cmd = ["lake", "-f", "decision-certificates.toml", "env", "lean", "-DwarningAsError=true",
           "--run", f"DecisionReplay/{name}.lean", *args]
    return subprocess.check_output(cmd, cwd=Path(__file__).resolve().parents[1]/"lean",
                                   text=True, timeout=90)


def check_boundaries():
    records = iter(lean("Boundary").splitlines())
    zs = [-2.**1023, -1., -.25, -2.**-1074, -0., 0., 2.**-1074,
          nextafter(.25, 0.), .25, nextafter(.25, 1.), 1., 2.**1023]
    assert F(zs[7]) == F(1, 4)-F(1, 2**55) and F(zs[9]) == F(1, 4)+F(1, 2**54)
    tcounts = Counter()
    raw = np.array([[np.nan]])
    for t in zs:
        cut = np.array([[t]])
        for l, r in [(None, None), *((a, b) for a in zs for b in zs)]:
            typ, status, off, on = next(records).split()
            lo = None if l is None else np.array([[l]])
            hi = None if r is None else np.array([[r]])
            accept, pending = (a.item() for a in decide(raw, lo, hi, cut))
            expected = "?" if l is None or l > r or l <= t < r else "Y" if l > t else "N"
            assert typ == "T" and status == expected == ("?" if pending else "Y" if accept else "N")
            assert (off == "true") == accept and (on == "true") == (accept or pending)
            tcounts[expected] += 1
        for lo, hi in [(np.nan, t), (t, np.nan), (-np.inf, t), (t, np.inf), (np.inf, -np.inf)]:
            a, p = decide(raw, np.array([[lo]]), np.array([[hi]]), cut)
            assert not a.item() and p.item()
    for t in (-np.inf, np.inf, np.nan):
        try:
            decide(raw, None, None, np.array([[t]]))
        except ValueError:
            continue
        raise AssertionError("accepted nonfinite cutoff")
    assert sum(tcounts.values()) == 1740
    print("T", tcounts, "additional nonfinite reports", 5*len(zs), "nonfinite cutoffs 3")

    ccounts, seen = Counter(), set()
    for line in records:
        typ, aa, nn, ss, qq, gg, pp, bb = line.split()
        a, n, s, q, g = map(int, [aa, nn, ss, qq, gg])
        q2, g2, safe = integer_decision(a, n, s, 1)
        assert typ == "C" and q2 == q and g2 == g and (safe and g2 > 0) == (pp == "true") == (bb == "true")
        c = F(a, n)
        edge = min(abs(c-F(t, 2)) for t in (-5, -3, -1, 1, 3, 5))
        assert edge == F(g, 2*n) and (edge**2 > F(s, n*n)) == (pp == "true")
        assert q == min(3, max(-3, round(c)))
        ccounts["checks"] += 1
        ccounts["passes"] += int(pp == "true")
        ccounts["singleton tie"] += int(g == s == 0)
        ccounts["positive boundary contact"] += int(g > 0 and g*g == 4*s)
        ccounts["saturated"] += int(abs(q) == 3)
        seen.add((a, n, s))
    assert ccounts["checks"] == 4440
    print("C", ccounts, "distinct triples", len(seen))

    w = np.eye(4, 16, dtype=np.float32)
    v = np.zeros(16, np.float32)
    v[[1, 3, 4]] = [-1, -1, 1]
    for shift in (-2.**-10, 0., 2.**-10):
        x = np.zeros(16, np.float32)
        x[1], x[2] = -1+shift, -1
        x[4] = x[1]-1
        vals = [exact_pair(w, x, v, 0, 1, t) for t in zs[7:10]]
        assert vals == [(shift > 0 or (shift == 0 and t < .25), "rational") for t in zs[7:10]]
        print("T rational fallback", shift, vals)


def row(vals):
    return ",".join(map(str, vals)) or "_"


def matrix(rows):
    return ";".join(map(row, rows))


def check_bank(dst, stats, x, raw, k, bits=27, trial=None):
    x = np.array(x, np.float32)
    raw = np.array(raw, np.float32)
    d = x.shape[1]
    a, scale = lattice(x.T)
    integers, _ = lattice(raw)
    energy = sum(v*v for col in a for v in col)
    if trial is None:
        trial = propose(x, F(energy, 50*d*scale**2))
    state = make_summary(x, k, bits, trial=trial)
    visits = []
    pres, read = screen(state, raw, visits)
    cut = min(map(len, pres))
    dim, m, unit, size = HEADER.unpack_from(state)
    assert d == dim and m <= k and unit == bits and size == len(state) and read <= size
    unit = 1 << bits
    plan, witnesses = [[]], [[]]
    offset = HEADER.size
    for j in range(1, m):
        fmt = Struct(f"<{j}iQ")
        *t, e = fmt.unpack_from(state, offset)
        plan.append([e, *t])
        ratios = [float(u).as_integer_ratio() for u in trial[:, j]]
        common = max(b for _, b in ratios)
        denom = common*scale
        h = [v*(common//b) for v, b in ratios]
        lost = sum((denom*v + unit*sum(x*y for x, y in zip(h, col, strict=True)))**2
                   for v, col in zip(t, a[:j], strict=True))
        witnesses.append([denom, upper_root(lost, denom**2), *h])
        offset += fmt.size
    assert offset == size
    cols = [list(map(F, col)) for col in x.T.tolist()]
    lam = sum(u*u for col in cols for u in col)/(50*d)
    keys = ref_keys(cols, lam)
    stats["banks"] += 1
    stats["truncated storage"] += int(m < k)
    stats["visits"] += len(visits)
    stats["packet records"] += m-1
    for i, (b, p) in enumerate(zip(raw.tolist(), pres, strict=True)):
        width = F(max(map(abs, b))) or 1
        w = [3*F(u)/width for u in b]
        truth, vals = ref_path(keys, w)
        assert p == truth[:len(p)] and fallback(cols, lam, w, p[:cut]) == truth
        for start in range(len(p)+1):
            assert fallback(cols, lam, w, p[:start]) == truth
        for h, j, c, s in visits:
            if h == i:
                assert (vals[j]-c)**2 <= s
        stats["rows"] += 1
        stats["solves"] += d
        stats["restart cuts"] += len(p)+1
        stats["complete"] += int(len(p) == d)
        stats["prefix codes"] += len(p)
        stats["restart from earlier cut"] += int(cut < len(p) < d)
        stats["reused above shared cut"] += int(cut < len(p) == d)
        stats["zero row"] += int(not any(w))
        stats["first tie"] += int(w[0].denominator == 2)
        stats["later tie"] += int(any(z.denominator == 2 and abs(z) < 3 for z in vals[1:]))
        stats["clipping beyond 3.5"] += int(any(abs(z) > F(7, 2) for z in vals))
        seen = [[j, c, s] for idx, j, c, s in visits if idx == i]
        width = max(map(abs, integers[i])) or 1
        print(matrix(a), row(integers[i]), width, unit, matrix(plan), matrix(witnesses),
              matrix(keys), cut, row(p), row(truth), row(vals), matrix(seen) or "_", sep="|", file=dst)


def sign_cases(dst):
    """Direct normalized gradients and signed sums, including H=0 and tied label masses."""
    rng, stats = Random(81431), Counter()
    for n in (3, 4, 6, 7):
        for _ in range(10):
            a = [F(rng.randint(1, 18), rng.randint(1, 5)) for _ in range(n)]
            q = [F(rng.randint(1, 18), rng.randint(1, 5)) for _ in range(n)]
            w = [F(rng.randint(2, 4), 2) for _ in range(n)]
            p = [x*y for x, y in zip(a, w, strict=True)]
            order = rng.sample(range(n), n)
            t = order[1]
            m = rng.randint(1, n-2)
            band = sorted([i for i in range(n) if i != t], key=lambda i: (-q[i], i))[:m]
            r = q.copy()
            r[t] -= sum(q)
            s_lo = max(r[i] for i in range(n) if i not in band)
            s_hi = min(r[i] for i in band)
            lo = sum(a[i]*(r[i]-s_lo)*(1 if r[i] >= s_lo else 2) for i in range(n))
            hi = sum(a[i]*(r[i]-s_hi)*(2 if r[i] >= s_hi else 1) for i in range(n))
            for y, h in product(range(n), (-3, 0, 2)):
                score = h*sum((p[i]/sum(p)-int(i == y))*(q[i]/sum(q)-int(i == t))
                              for i in range(n))
                flag = hi < 0 if y in band else lo > 0
                stats["rows"] += 1
                stats["flag hits"] += int(flag)
                stats["zero"] += int(score == 0)
                if flag:
                    assert (score > 0) == (h < 0 if y in band else h > 0)
                print(row(order), row(a), row(q), row(w), y, t, h, s_lo, s_hi, lo, hi, score,
                      sep="|", file=dst)
    assert stats["rows"] == 600
    print("T sign", stats)


def check_rows():
    stats = Counter()
    # Empty-prefix regression. The initial residual lives in sample coordinates.
    assert fallback([[F(1)]], F(1, 50), [F(3)], []) == [3]
    with TemporaryDirectory() as temp:
        path = Path(temp).resolve()/"rows.txt"
        with path.open("w") as dst:
            check_bank(dst, stats, [[3, 1]], [[169, 180], [-169, -180], [0, 0], [100, 180]], 2)
            check_bank(dst, stats, [[1]], [[0], [1], [-1]], 1)
            for k in (1, 2, 3, 4):
                check_bank(dst, stats, np.eye(4), [[.5, 1.5, -1.5, 3], [-2.5, 0, -1.5, 3],
                                                  [.5, 0, 0, 3], [0, 0, 0, 0]], k)
            check_bank(dst, stats, np.eye(3), [[1, 1.5, 3], [2, 0, 3]], 3, 30, np.full((3, 3), 4.))
            rng = Random(78151)
            for run in range(22):
                n, d = 1+run % 3, 3+run % 5
                x = [[rng.randrange(-8, 9) for _ in range(d)] for _ in range(n)]
                raw = [[rng.randrange(-8, 9) for _ in range(d)] for _ in range(4)]
                for bits in (1, 8, 27):
                    check_bank(dst, stats, x, raw, d-run % 2, bits)
        assert stats["rows"] == 289
        print(stats)
        signs = path.with_name("signs.txt")
        with signs.open("w") as dst:
            sign_cases(dst)
        print(lean("Rows", str(path), str(signs)).strip())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_boundaries()
    check_rows()
