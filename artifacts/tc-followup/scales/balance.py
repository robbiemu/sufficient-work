"""Use the validation query alone to balance fixed query/key scale directions."""
from fractions import Fraction
import json
from math import copysign, isqrt, sqrt
from panels import (IDS, Panel, REPORT, TAGS, TASKS, discord, forms, load, order,
                    query, scores, verify)
from path import bits

UNIT = 1 << 128


def radical(num, den):
    assert num > 0 and den > 0
    z = isqrt((UNIT*UNIT*num)//den)
    assert z > 0 and z*z*den <= num*UNIT*UNIT < (z+1)**2*den
    return (z, z+1)


def bounds(coeffs, parts):
    low = high = 0
    for (a, b), c in zip(coeffs, parts, strict=True):
        low += (a if c >= 0 else b)*c
        high += (b if c >= 0 else a)*c
    return low, high


def signed(d, x):
    # Interval for d*|d|/x. Increasing in d for all d.
    a, b = d
    u, v = x
    assert u > 0 and u <= v and a <= b
    return Fraction(a*abs(a), v if a > 0 else u), Fraction(b*abs(b), u if b > 0 else v)


def angle(coeffs, matrices, a, b, center):
    x, y, z = [bounds(coeffs, block) for block in zip(
        *(forms(g, a, b, center) for g in matrices), strict=True)]
    assert x[0] > 0 and y[0] > 0
    lo, hi = signed(z, (x[0]*y[0], x[1]*y[1]))
    assert lo >= -1-Fraction(1, 10**26) and hi <= 1+Fraction(1, 10**26)
    assert hi-lo < Fraction(1, 10**26)
    assert lo >= Fraction(16, 25) or hi < Fraction(16, 25)
    value = (lo+hi)/2
    return round(copysign(sqrt(abs(value)), value), 12), lo >= Fraction(16, 25)


def run(panel, n, separate):
    a = order(panel.head, n)
    coeffs = [(UNIT, UNIT)]
    matrices = [panel.base]
    levels = panel.layers if separate else [(panel.key, panel.query)]
    ratios = []
    for key, qry in levels:
        k, q = query(key, n), query(qry, n)
        assert min(k, q) > 0
        coeffs.extend([radical(q, k), radical(k, q)])
        matrices.extend([key, qry])
        ratios.append(round(sqrt(sqrt(k/q)), 9))
    assert bounds(coeffs, [query(g, n) for g in matrices])[0] > 0
    intervals = []
    for group in zip(*(scores(g, n) for g in matrices), strict=True):
        dot, norm = zip(*group, strict=True)
        intervals.append(signed(bounds(coeffs, dot), bounds(coeffs, norm)))
    b = sorted(IDS, key=lambda i: (-intervals[i][0], i))
    assert all(intervals[i][0] > intervals[j][1] for i, j in zip(b, b[1:]))
    c, dc = angle(coeffs, matrices, a, b, True)
    raw, dr = angle(coeffs, matrices, a, b, False)
    m, h = discord(a, b), len(set(a[:16]) & set(b[:16]))
    return dict(r=ratios, m=m, hits=h, cos=c, raw=raw, flags=bits(m, h, dc, dr), reference=b[:16])


def main():
    from contextlib import redirect_stdout
    import sys
    assert __debug__
    with redirect_stdout(sys.stderr):
        verify()
    report = load(REPORT)
    bank = {}
    for task in TASKS:
        panel = Panel(task, report)
        bank[task] = {tag: {name: run(panel, n, name == "layer") for name in ("common", "layer")}
                      for tag, n in TAGS.items()}
    print(json.dumps(bank, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
