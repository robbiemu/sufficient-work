"""Run python3 -B artifacts/hs-flags/moments_check.py with Python 3.10+.

Exact finite controls for moments.md. The toy graph, two slice witnesses
and one padded list do not test the asymptotic parameters or a flag solver.
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt

from lift_check import check_slice, dot, estimates, peak


def colors():
    # GF(8) modulo t^3+t+1. Evaluate at 0, 1, t, t+1 in that order.
    left, right = [set() for _ in range(64)], [set() for _ in range(32)]
    groups = [[] for _ in range(8)]
    for a, b in product(range(8), repeat=2):
        ta = (a << 1) ^ (0b1011 if a & 4 else 0)
        for x, ax in enumerate((0, a, ta, ta ^ a)):
            i, j = 8*a+b, 8*x+(ax ^ b)
            c = min(set(range(8)) - left[i] - right[j])
            groups[c].append((i, j))
            left[i].add(c)
            right[j].add(c)
    assert all(len(s) == 4 for s in left) and all(len(s) == 8 for s in right)
    return groups


def multiply(a, b):
    columns = list(zip(*b, strict=True))
    return [[dot(row, col) for col in columns] for row in a]


def gram(e):
    return multiply(zip(*e, strict=True), e)


def score(e):
    # Both diagonal blocks of the 14th power have trace tr(G^7).
    g = gram(e)
    g2 = multiply(g, g)
    g3, g4 = multiply(g2, g), multiply(g2, g2)
    return 2*sum(dot(x, y) for x, y in zip(g3, g4, strict=True))


def check_signs():
    e = [[0]*32 for _ in range(64)]
    signs = ""
    for group in colors():
        trials = []
        for sign in (1, -1):
            trial = [row.copy() for row in e]
            for i, j in group:
                trial[i][j] = sign
            trials.append((score(trial), trial))
        minus = trials[1][0] < trials[0][0]
        value, e = trials[minus]
        signs += "+-"[minus]
    assert (signs, value) == ("+++++-+-", 3305111552)

    g = gram(e)
    g2 = multiply(g, g)
    g3 = multiply(g2, g)
    assert all(g3[i][j] == 24*g2[i][j]-128*g[i][j]
               for i, j in product(range(32), repeat=2))
    # Eigenvalues in {0,8,16}. tr(G^2)>8 tr(G) forces 16.
    traces = tuple(sum(m[i][i] for i in range(32)) for m in (g, g2))
    assert traces == (256, 2816)
    # Unsigned Gram has constant row sum 32, attaining its row-sum bound.
    unsigned = gram([list(map(abs, row)) for row in e])
    assert all(sum(row) == 32 for row in unsigned)
    # B=E/4 sends each signed row (or its negative) near the matching axis.
    error = max(abs(F(dot(row, other), 4)-(i == j))
                for i, row in enumerate(e) for j, other in enumerate(e))
    assert error == F(1, 4)
    print("signs, score, traces, squared norms, impulse error",
          signs, value, *traces, 1, 2, error)
    return e


def check_change(e):
    # Toy T=1, L=16. Corrupt one level-zero reading on the first call.
    z = [0]*64
    z[1], z[33] = 1, -1
    v = [F(a, 4) for a in z]
    check_slice(v, z, F(1, 2))
    center, upper = estimates([v, [F(0)]*32], F(1), {(0, 0): 1})
    assert not any(upper) and center[0]+center[32] == -1
    # At radius 1/2 the signed correction recovers v even though center
    # violates the pair equation. Then move a different pair in the slice.
    low = [2*(a-b-F(dot(row, e[0]), 4))
           for a, b, row in zip(v, center, e, strict=True)]
    high = [F(a, 8) for a in e[0]]

    def point():
        return [b+(a+4*dot(row, high))/2
                for a, b, row in zip(low, center, e, strict=True)]

    assert point() == v and peak(low) == F(1, 2)
    low[2] += F(1, 8)
    low[34] -= F(1, 8)
    assert max(peak(low), peak(high)) <= 1
    assert estimates([low, high], F(1), {}) == [low, high]
    changed = point()
    assert changed != v
    check_slice(changed, z, F(1, 2))
    print("changed witness, coefficient peaks", changed != v, peak(low), peak(high))


def check_list():
    d, R, C, L = 16, 64, 158, 8
    D = 2*C*isqrt(R)
    gamma = F(1, 10**9*L*C*C*D)
    motions = [[F(isqrt(R), 4)]*d]*16 + [[0]*d]*(R-16)
    assert all(dot(col, col) == R for col in zip(*motions, strict=True))
    means, total_v, bounds = [], 0, []
    for i in range(d):
        c = [F(C*(-1)**(i & j).bit_count(), 4) for j in range(d)]
        total_z2 = growth = 0
        for w in motions:
            z2 = dot(c, w)**2
            v = sum((a*b)**2 for a, b in zip(c, w, strict=True))
            assert max(z2, v) <= C**2*R <= D**2
            t = gamma**2*(z2-v)/2 + gamma**3*D*v
            assert abs(t) <= gamma**2*D**2 < F(1, 2)
            assert t**2 <= gamma**4*D**2*(z2+v)
            total_z2 += z2
            total_v += v
            growth += t+t**2
        means.append(total_z2/(R*C*C))
        bounds.append(growth/R)
    stats = sum(means)/d, total_v/(d*R*C*C), max(means)
    assert stats == (1, 1, 16)
    # The mean polynomial upper bound fits the budget. The first alone fails.
    assert sum(bounds)/d <= F(4, 10**8)*gamma**2/L < bounds[0]
    print("joint Z^2, joint V, largest test mean Z^2 in units of C^2", *stats)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_change(check_signs())
    check_list()
