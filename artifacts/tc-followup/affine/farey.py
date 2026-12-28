"""Least denominator of any discrepancy, with verifiable Farey brackets."""
from fractions import Fraction as F
import json
from math import sqrt

from affine import KINDS, load


def minimum(lo, hi):
    """Least reduced denominator strictly inside an interval in [0,1]."""
    assert 0 <= lo < hi <= 1
    a, b, c, d = 0, 1, 1, 1
    while True:
        x = F(a + c, b + d)
        if x <= lo:
            k = (lo * b - a) // (c - lo * d)
            assert k >= 1
            a, b = a + k*c, b + k*d
        elif x >= hi:
            k = (c - hi * d) // (hi * b - a)
            assert k >= 1
            c, d = c + k*a, d + k*b
        else:
            assert F(a, b) <= lo < x < hi <= F(c, d)
            assert b*c - a*d == 1 and x.denominator == b + d
            return x, [a, b, c, d]


def values(panel, req, ray, i, t):
    d = req["dots"]["full"][i][1:]
    z = sqrt(panel["full"]["rows"][i][0])
    w = [(1-t)/4 + (j == ray)*t for j in range(4)]
    return [sum(F(x) * v for x, v in zip(row, w, strict=True))
            for row in ([x/z for x in d], d)]


def find():
    # Rebuild the refinement from exact endpoint sums without the integer bank.
    small = sorted({F(a, b) for b in range(1, 13) for a in range(b + 1)})
    for i, x in enumerate(small):
        for y in small[i+1:]:
            t, _ = minimum(x, y)
            assert all((v.denominator >= t.denominator) for v in small if x < v < y)
    best = None
    differing_roots = intervals = 0
    per_path = []
    for idx in range(26):
        panel, req = load(idx)
        for j in range(4):
            roots = set()
            cross = []
            for i in range(64):
                start = values(panel, req, j, i, F(0))
                stop = values(panel, req, j, i, F(1))
                assert all(start) and all(stop)
                pairs = []
                for a, b in zip(start, stop, strict=True):
                    if a*b < 0:
                        roots.add(a / (a-b))
                    u, v = a.numerator*b.denominator, b.numerator*a.denominator
                    pairs.append((u, v-u))
                cross.append(pairs)
            checkpoints = sorted(roots | {F(0), F(1)})

            def test(t):
                for i, (a, b) in enumerate(cross):
                    if (a[0]*t.denominator + a[1]*t.numerator > 0) != (
                            b[0]*t.denominator + b[1]*t.numerator > 0):
                        return i
                return None

            candidates = []
            for t in checkpoints:
                i = test(t)
                if i is not None:
                    differing_roots += 1
                    candidates.append((t, i, None, t, t))
            for x, y in zip(checkpoints, checkpoints[1:]):
                i = test((x+y)/2)
                if i is not None:
                    intervals += 1
                    t, bracket = minimum(x, y)
                    assert test(t) == i
                    candidates.append((t, i, bracket, x, y))
            t, i, bracket, x, y = min(candidates, key=lambda row: row[0].denominator)
            scores = values(panel, req, j, i, t)
            assert (scores[0] > 0) != (scores[1] > 0)
            row = dict(idx=idx, subject=req["subject"], ray=j, candidate=i, t=str(t),
                       bracket=bracket, lo=str(x), hi=str(y),
                       **dict(zip(KINDS, map(str, scores), strict=True)))
            per_path.append(t.denominator)
            if best is None or t.denominator < F(best["t"]).denominator:
                best = row
    assert differing_roots == intervals == 2304
    assert F(best["t"]) == F(4025267, 6791738) and min(per_path) == 6791738
    return dict(minimum=best, denominators=per_path, differing_roots=differing_roots,
                open_intervals=intervals)


if __name__ == "__main__":
    print(json.dumps(find(), sort_keys=True))
