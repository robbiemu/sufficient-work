"""Run from the project root. All expected values are computed independently."""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

# Black boxes under test. The height oracle and direct loss calculations use
# no code from the submission.
sys.path.insert(0, "artifacts/tc-overnight/shared/theory")
from critical_paths import certificate, layout, witness


def height_oracle():
    """Each bit represents a triple of heights in ninths from 0 to 2."""
    vertices = range(3)
    pairs = tuple(permutations(vertices, 2))
    thirds = (0, 1, 3, 5, 6)
    grid = tuple(product(range(19), repeat=3))
    all_points = (1 << len(grid)) - 1
    ge, gt = {}, {}
    for u, v in pairs:
        for w in thirds:
            ge[u, v, w] = sum(1 << k for k, h in enumerate(grid) if h[v] - h[u] >= 3*w)
            gt[u, v, w] = sum(1 << k for k, h in enumerate(grid) if h[v] - h[u] > 3*w)

    verdicts = Counter()
    for labels in product((None, *thirds), repeat=len(pairs)):
        arcs = [(u, v, w) for (u, v), w in zip(pairs, labels, strict=True) if w is not None]
        increasing = weak = all_points
        for u, v, w in arcs:
            increasing &= gt[u, v, 0]
            weak &= ge[u, v, w]
        feasible = weak & increasing
        reason = ("cycle" if not increasing else "long" if not weak
                  else "strict" if not feasible else "ok")
        edges = [(u, v, F(w, 3)) for u, v, w in arcs]
        result = layout(vertices, edges)
        assert result.get("failure", "ok") == reason, arcs
        verdicts[reason] += 1
        if feasible:
            forced = {i for i, a in enumerate(arcs) if not (feasible & gt[a])}
            assert result["critical"] == forced, arcs
            h = result["height"]
            assert all(0 <= h[u] <= 2 for u in vertices)
            for i, (u, v, w) in enumerate(edges):
                assert h[v] - h[u] >= w and h[v] > h[u]
                assert (h[v] - h[u] == w) == (i in forced)
    parallel = [(2, 0, 0), (2, 0, 1), (0, 1, 1), (2, 1, 1), (2, 1, 2)]
    assert layout(vertices, parallel)["critical"] == {1, 2, 4}
    assert layout(vertices, [(0, 0, 0)])["failure"] == "cycle"
    middle = [(0, 1, F(1, 3)), (1, 2, 0), (2, 3, F(5, 3))]
    assert layout(range(4), middle)["failure"] == "strict"
    print("height grid", len(grid), "directed graphs", verdicts.total(), sorted(verdicts.items()))
    print("parallel arrows, zero loop, internal zero on tight path passed")


def direct(events, u, private, cap):
    for book in [u, *private]:
        assert all(abs(x) <= cap for x in book)
    return tuple(sum(p*(u[ids[0]]*v[ids[t+1]] - z[t])**2 for p, ids, z in events)
                 for t, v in enumerate(private))


def branch():
    # Per task the extra private ID 6 has word zero.
    rows = [
        ((0, 0, 0, 0, 0), (-2, 1, 1, 1)),
        ((1, 1, 1, 1, 1), (-1, 1, 1, 1)),
        ((2, 2, 2, 2, 2), (F(3, 2), 1, 1, 1)),
        ((3, 3, 3, 3, 3), (-5, 3, 1, -1)),
        ((4, 0, 0, 0, 0), (6, -3, -3, -3)),
        ((5, 3, 3, 3, 3), (10, -6, -2, 2)),
    ]
    rows += [(ids, (0,)*4) for ids in [(4, 1, 6, 6, 6)]*4 + [
        (0, 2, 6, 6, 6), (1, 6, 3, 6, 6), (2, 6, 3, 6, 6), (0, 6, 6, 3, 6),
        (4, 3, 6, 6, 6), (0, 6, 6, 6, 3)]]
    rows.append(((0, 6, 6, 6, 3), (0, 0, 0, 2)))
    p = F(1, 17)
    assert len(rows) == 17
    events = [(p, ids, z) for ids, z in rows]
    rates, labels = (2, 2, 4, 0), {(0, 4, 3): 0}
    assert certificate(events, rates)["failure"] == "labels"
    for bad in ({0: 1}, {3: 1}, {1: 0}):
        assert certificate(events, rates, labels, bad)["failure"] == "endpoint"
    assert certificate(events, rates, {(4, 1, 1): 1})["failure"] == "forced label"

    costs = []
    count = 0
    for g, h in [(F(1, 2), F(1, 4)), (F(2), F(1)), (F(8), F(4)), (F(1), F(3))]:
        c = (p*(144/g**2 + 9/h**2), p*36*(g*g + h*h), p*16, p*4)
        gap = p*18*(4*h/g - g/h)
        assert c[0]*c[1] == (p*90)**2 + gap**2
        assert (gap == 0) == (g == 2*h)
        costs.append(c)
        # Moving row 4 alone to the front reverses one root sign.
        moved = [events[4], *events[:4], *events[5:]]
        for ordered, sign in [(events, 1), (events[::-1], 1), (moved, -1)]:
            result = certificate(ordered, rates, labels, {1: g, 2: h})
            assert result["cost"] == c
            for base in (32, 64):
                words, a = witness(result, base)
                assert a == base
                u = [words[0, i] for i in range(6)]
                private = [[words[t, j] if j in (0, 1, 2, 3, 6) else 0 for j in range(7)]
                           for t in range(1, 5)]
                actual = direct(ordered, u, private, a)
                x = -sign*4/a**2
                assert actual == (c[0]/a**2 + p*3600/a**4, c[1]/a**2,
                                  c[2]/a**4, p*(x*x + (x - 2)**2))
                count += 1
    assert all(2*y <= x+z for x, y, z in zip(*costs[:3], strict=True))
    print("signed branch", count, "witnesses, log midpoint, sharp product", (90*p)**2)


def changing_support():
    p = F(1, 3)
    cases = 0
    for a in (F(2), F(5), F(11)):
        for q in (F(0), F(1, 7), F(1, 2), F(6, 7), F(1), a**-4, 1-a**-4):
            events = [(p, (0, 0, 0), (1, 1)), (p, (1, 1, 1), (1, 1))]
            if q:
                events.append((p*q, (0, 2, 1), (-1, 0)))
            if q < 1:
                events.append((p*(1-q), (0, 0, 2), (-1, 0)))
            m = q/(2-q)
            c = (4*p*(1-q)/(2-q), p*q)
            for w in (-1, 0, m, 1):
                raw = p*((w-1)**2 + (1-q)*(w+1)**2)
                assert raw == c[0] + p*(2-q)*(w-m)**2
            assert certificate(events, (0, 4), {(0, 1, 0): m})["cost"] == c
            d, e = direct(events, (1/a, a), ((m*a, 1/a, -a), (a, 1/a, 0)), a)
            assert (d, a**4*e) == c
            if q == 1:
                loose = certificate(events, (0, 2), {(0, 1, 0): m})
                assert loose["cost"] == (0, 0)
                assert d == 0 and a**2*e == p/a**2 > 0
            if q == a**-4:
                d, e = direct(events, (1, 1), ((m, 1, -1), (1, 1, 0)), a)
                assert (d, a**4*e) == (c[0], p)
            cases += 1
    print("support cases", cases, "disappearing event scaled charge", p, "limit graph charge 0")
    print("q=1 and r=(0,2) has zero coefficients with positive second loss")


def five_states():
    p = F(1, 5)
    events = [(p, (i, i, i), (1, 1)) for i in range(3)]
    events.extend([(p, (0, 1, 3), (0, 0)), (p, (1, 3, 2), (0, 0))])
    upper = slack = boundary = 0
    for base in (F(5), F(8)):
        a = base**6
        for n, g in product(range(1, 12), (F(1, 3), F(2), F(4))):
            u = (1/a, g*base**(n-6), a)
            v = (a, 1/u[1], 1/a, 0)
            d, e = direct(events, u, (v, v), a)
            assert (d*base**(2*n), e*base**(24-2*n)) == (p/g**2, p*g**2)
            assert 25*d*e*a**4 == 1
            upper += 1
            if 1 < n < 11:
                assert d*base**(2*n-2) == p/(g**2*base**2)
                assert e*base**(22-2*n) == p*g**2/base**2
                slack += 1
    for a, k in product((F(3), F(7), F(11)), (F(1), F(4, 3), F(7, 2), F(6))):
        u = (1/a, k/a, a)
        v = ((a, a*k/(1+k**2), 1/a, 0), (a, a/k, 1/a, 0))
        d, e = direct(events, u, v, a)
        assert (d, a**4*e) == (p/(1+k**2), p*k**2)
        t = 1-k/a**2
        assert k >= t**2 and d >= p*t**4/(t**4+k**2)
        boundary += 1
    print("five states", upper, "upper edge,", slack, "slack,", boundary, "one-sided")
    u = (F(1, 2), F(16, 31), 2)
    v = ((2, F(1984, 1985), F(1, 2), 0), (2, F(31, 16), F(961, 2050), 0))
    d, e = direct(events, u, v, 2)
    assert (d, e) == (F(961, 9925), F(64, 5125))
    assert d < F(1, 10) and 16*e < p
    print("A=2, b=1/5 feasible losses", d, e, "first strictly below 1/10")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    height_oracle()
    branch()
    changing_support()
    five_states()
