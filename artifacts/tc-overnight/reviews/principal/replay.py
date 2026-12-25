"""Independent review checks. Run with Python 3.11 and a path to the theory directory."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import atan, atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path
from random import Random
import subprocess
import sys


PINS = {
    'principal-angles.md': '50cdb619eedd793f5bd60b3ec9319e25dcbc32884952280cdf022e44e5799cbb',
    'compression-obstruction.md': '3bd8302eb75d3faed0103bf88ee9767a1302b82ba10a2ab5dfa69fa4773ddfa0',
    'nuclear-axes.md': '2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f',
    'verify.py': 'd451e7c3d7fcf0451fd4f62a2b9ca0f80021a0c09718c8b3351d5ff9e834b1b7',
    'verify.txt': '93d1c7f76bf26cbdb168015b95e5e8986888a8c5da50fd8d9721ede97d09d266',
}


def replay(src):
    for name, digest in PINS.items():
        assert sha256((src/name).read_bytes()).hexdigest() == digest, name
    out = subprocess.check_output([sys.executable, '-B', 'verify.py'], cwd=src)
    assert out == (src/'verify.txt').read_bytes()
    print("Five pins matched. Original replay matched verify.txt byte for byte.")


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def tr(a):
    return [list(col) for col in zip(*a, strict=True)]


def mm(a, b):
    return [[dot(x, y) for y in tr(b)] for x in a]


def turn(a, i, j, c, s):
    x, y = a[i], a[j]
    a[i] = [c*u - s*v for u, v in zip(x, y)]
    a[j] = [s*u + c*v for u, v in zip(x, y)]


def hyperplane():
    # Sorted integer columns suffice by permutation symmetry. Include both
    # extremal ray types explicitly. The hardest nonpivot is second-largest.
    total = tight = 0
    for y in list(combinations_with_replacement(range(-4, 5), 9)) + [(-8,)+(1,)*8]:
        if sum(y) or not any(y):
            continue
        a = sorted(map(abs, y))[-2]
        d = sum((2*i-8)*t for i, t in enumerate(y))
        q = dot(y, y)
        assert d*d >= 72*q and 5*d-24*a > 0
        excess = (5*d-24*a)**2 - 2*28**2*q
        assert excess >= 0
        tight += excess == 0
        total += 1
    # A different reflection from the supplied verifier. Row 9 is unused.
    b = [[F(int(i == j))-F(1, 12) for j in range(8)] for i in range(8)]
    b += [[-F(1, 3)]*8]
    assert mm(tr(b), b) == eye(8) and all(sum(v) == 0 for v in tr(b))
    diffs = [[a-c for a, c in zip(x, y)] for x, y in combinations(b, 2)]
    assert sum(sum(map(abs, v)) for v in diffs) == 80
    assert mm(tr(diffs), diffs) == [[9*t for t in r] for r in eye(8)]
    tetra = [[F(t, 2) for t in v] for v in product((-1, 1), repeat=3)
             if v[0]*v[1]*v[2] == 1]
    assert mm(tr(tetra), tetra) == eye(3)
    four = 0
    for v in product(range(-3, 4), repeat=4):
        if sum(v) == 0:
            assert sum(abs(dot(r, v)) for r in tr(tetra)) <= sum(map(abs, v))
            four += 1
    print(f"Hyperplane: {total} columns, {tight} tight refinements, basis sum 80, {four} tetrahedron inputs.")


P = F(4, 5), F(3, 5)
Q = F(12, 13), F(5, 13)
ZERO = F(1), F(0)


def exact_mode(p2, a, b):
    # A has rank 6, a nonzero kernel row in each input and a common active
    # commuting direction. Both larger singular values of task 1 are retained.
    d = [2, 3, 4, 5, 6, 7, 0]
    w = d[:6] + [F(1, 32)]
    A = [[v*t for t in r] for v, r in zip(d, eye(7))]
    L = eye(7)
    turn(L, 0, 1, *a)
    turn(L, 2, 3, b[0], -b[1])
    G = [[F(t, v) for t in r] for v, r in zip(w, tr(L))]
    inv = [[t*v for t, v in zip(r, w)] for r in L]
    X = mm(mm(L, A), G)
    assert mm(G, inv) == eye(7) and X == eye(7)[:6]+[[0]*7]
    e = eye(7)
    u = [[t*F(1, 2) for t in r] for r in (e[0], e[2])]
    u += [[t*F(3, 4) for t in e[4]], [t*F(5, 6) for t in e[5]]]
    v = [[t*F(2, 3) for t in r] for r in
         ([P[1], P[0], 0, 0, 0, 0, 0], [0, 0, *p2, 0, 0, 0])]
    v += [[t*F(7, 8) for t in e[4]]]
    tasks = []
    cuts = {F(0), F(1)}
    for cols, rot in ((u, P), (v, Q)):
        R = eye(len(cols))
        turn(R, 0, 1, *rot)
        C = mm(tr(cols), R)
        B = [[F(t, z) for t in r] for r, z in zip(C[:6], w)]
        B += [[13*(-1)**i for i in range(len(cols))]]
        assert mm(A, B) == C
        Y = mm(mm(inv, B), tr(R))
        T = mm(mm(L, C), tr(R))
        assert mm(X, Y) == T and any(Y[6])
        tasks.append((Y, T))
        cuts.update(abs(t) for r in Y for t in r)
    assert max(cuts) == 1
    cuts = sorted(cuts)
    costs = []
    for Y, T in tasks:
        loss = F(0)
        mean = [[F(0) for _ in r] for r in T]
        for lo, hi in zip(cuts, cuts[1:]):
            V = [[(1 if t > 0 else -1) * int(abs(t) >= hi) for t in r] for r in Y]
            Z = mm(X, V)
            for i, row in enumerate(T):
                for j, target in enumerate(row):
                    mean[i][j] += (hi-lo)*Z[i][j]
                    loss += (hi-lo)*(Z[i][j]-target)**2
        assert mean == T
        costs.append(loss)
    return (costs[0]-F(119, 144))*2, (costs[1]-F(319, 576))*F(3, 2)


def budgets():
    first, last = exact_mode(P, P, P), exact_mode(P, ZERO, ZERO)
    assert first == (F(4, 5), 0) and last == (0, F(4, 5))
    inside = exact_mode(P, ZERO, (F(63, 65), F(16, 65)))
    assert inside == (F(14, 65), F(46, 65))
    prob = F(23, 26)
    assert tuple((1-prob)*x+prob*y for x, y in zip(first, last)) == (F(6, 65), inside[1])
    assert exact_mode(Q, P, Q) == (F(46, 65), 0)
    assert exact_mode(Q, ZERO, ZERO) == (0, F(46, 65))
    print("Five exact modes with unequal ranks and scales. Normalized interior losses 14/65 and 46/65, mixture 6/65 and 46/65.")


ELL, EPS = pi/4, 1e-7


def subtract(x, y):
    return [u-v for u, v in zip(x, y)]


def project(x, frame):
    if not frame:
        return [0]*len(x)
    weights = [dot(x, y) for y in frame]
    return [dot(row, weights) for row in tr(frame)]


def angles(S, T):
    # One-sided Jacobi rotations diagonalize the projected frame. Use the
    # residual as well as the projection to compute angles near 0 and pi/2.
    u, p = S[:], [project(x, T) for x in S]
    for _ in range(40):
        changed = False
        for i, j in combinations(range(len(p)), 2):
            a, b, d = dot(p[i], p[i]), dot(p[j], p[j]), dot(p[i], p[j])
            if abs(d) <= 1e-14*max(1e-12, sqrt(a*b)):
                continue
            t = atan2(2*d, b-a)/2
            t = t-pi/2 if t > ELL else t+pi/2 if t < -ELL else t
            for z in (u, p):
                turn(z, i, j, cos(t), sin(t))
            changed = True
        if not changed:
            break
    assert all(abs(dot(x, y)) < 1e-11 for x, y in combinations(p, 2))
    return [atan2(hypot(*subtract(x, y)), hypot(*y)) for x, y in zip(u, p)]


def clipped(S, T, c):
    return sum(min(c, t, pi/2-t) for t in angles(S, T))


def task(S, R, sigmas):
    scaled = [[t*k for t in x] for x, k in zip(S, sigmas)]
    columns = []
    for x, y in zip(tr(mm(tr(scaled), R)), tr(mm(tr(S), R))):
        q = dot(y, y)
        delta = sum(map(abs, x)) - dot(x, y)
        assert 0 <= q <= 1+EPS and delta > -EPS
        a = min(sqrt(2), 1+max(0, delta))
        b = sqrt(max(0, 2-a*a))
        beta = atan2(a-b, a+b)
        columns.append((x, q, beta, delta))
    assert abs(sum(v[1] for v in columns)-len(S)) < EPS
    return S, columns


def graph(S, columns, c, counts):
    groups = {}
    for x, q, beta, _ in columns:
        if c*q <= beta + 1e-10:
            continue
        i = max(range(len(x)), key=lambda j: abs(x[j]))
        a = abs(x[i])
        theta = atan((sum(map(abs, x))-a)/a)
        assert theta < ELL and theta <= beta+EPS
        groups.setdefault(i, []).append((theta, x, q, beta))
    basis, axes = [], []
    cap = 0
    for i, group in groups.items():
        theta, x, _, _ = min(group, key=lambda item: item[0])
        assert len(group) <= 2
        assert sum(c*q-b for _, _, q, b in group) <= c-theta+EPS
        if len(group) == 2 and 1e-8 < theta < ELL*(sum(v[2] for v in group)-1):
            counts['pair'] += 1
        cap += theta
        v = subtract(x, project(x, basis))
        v = subtract(v, project(v, basis))
        basis.append([t/hypot(*v) for t in v])
        axes.append(eye(len(x))[i])
    cost = sum(angles(basis, axes))
    assert cost <= cap+EPS
    assert c*(len(S)-len(basis))+cost <= sum(min(c*q, b) for _, q, b, _ in columns)+EPS
    return basis, axes, cost


def check(left, right, counts, known=None):
    S, a = left
    T, b = right
    phi = [min(t, pi/2-t) for t in angles(S, T)]
    if known is not None:
        assert len(phi) == len(known)
        assert all(abs(u-v) < EPS for u, v in zip(sorted(phi), sorted(known)))
    knots = [0, ELL/2, ELL] + phi + [min(ELL, t/q) if q else 0 for _, q, t, _ in a+b]
    for c in knots:
        lhs = sum(min(c, t) for t in phi)
        assert lhs <= sum(min(c*q, t) for _, q, t, _ in a+b)+EPS
        assert abs(lhs-clipped(T, S, c)) < EPS
        other = T
        for frame, cols in (left, right):
            sub, axes, cost = graph(frame, cols, c, counts)
            old, mid, new = [clipped(x, other, c) for x in (frame, sub, axes)]
            assert abs(old-mid) <= c*(len(frame)-len(sub))+EPS
            assert abs(mid-new) <= cost+EPS
            other = axes
        assert new < EPS
        counts['tests'] += 1
    assert sum(cos(t)+sin(t)-1 for t in phi) <= sum(v[-1] for v in a+b)+EPS
    counts['pairs'] += 1


def grid():
    # Enumerate the attainable family (2), including all branch boundaries.
    h, n = 4, 12
    cases = 0
    for p in (.03, atan(3/4), ELL):
        f = [cos(p*i/n)+sin(p*i/n)-1 for i in range(n+1)]
        costs = [(sum(f[n-i] for i in x), sum(f[i] for i in x))
                 for x in combinations_with_replacement(range(n+1), h)]
        for j in range(h*n+1):
            whole, part = divmod(j, n)
            budget = whole*f[n]+f[part]
            expected = (h-whole)*f[n] if not part else (h-whole-1)*f[n]+f[n-part]
            best = min(d1 for d1, d2 in costs if d2 <= budget+1e-12)
            assert abs(best-expected) < 1e-12
            diff = best+budget-h*f[n]
            assert diff > 1e-12 if part else abs(diff) < 1e-12
            cases += 1
    print(f"Four-plane grid: {cases} budgets, including endpoints and partial trades.")


def numerics():
    counts = dict(tests=0, pair=0, pairs=0)
    # Two kept columns share a pivot with 0 < theta < T0. Rotate left by
    # a small positive angle so the minimum pivot angle is strictly positive.
    c, s, h, t = 21/29, 20/29, 1599/1601, 80/1601
    frame = eye(3)
    turn(frame, 0, 1, cos(.0002), sin(.0002))
    turn(frame, 1, 2, cos(.001), sin(.001))
    check(task(frame[:2], [[c, s*h, s*t], [0, t, -h]], [1, 1]),
          task([eye(3)[1]], [[1]], [1]), counts)
    assert counts['pair'] > 0
    # Repeated, complementary, coincident, orthogonal and halfway lines.
    p = atan(3/4)
    frame = eye(10)
    for i, angle in enumerate((p, pi/2-p, 0, pi/2, ELL)):
        turn(frame, i, i+5, cos(angle), sin(angle))
    check(task(eye(10)[:5], eye(5), [1]*5), task(frame[:5], eye(5), [1]*5),
          counts, [p, p, 0, 0, ELL])
    rng = Random(834013)

    def random_frame(n, r):
        frame = eye(n)
        if n > 1:
            for _ in range(rng.randrange(1, 3*n)):
                i, j = rng.sample(range(n), 2)
                angle = rng.uniform(-1, 1)*rng.choice((.025, .24, 1.4))
                turn(frame, i, j, cos(angle), sin(angle))
        return frame[:r]

    for _ in range(128):
        m = rng.randrange(2, 8)
        pair = []
        for _ in range(2):
            r = rng.randrange(1, m+1)
            S = random_frame(m, r)
            R = random_frame(r+rng.randrange(4), r)
            pair.append(task(S, R, [1]+[rng.choice((1, 1.03, 2, 7)) for _ in range(r-1)]))
        check(*pair, counts)
    print(f"Subspaces: {counts['pairs']} pairs, {counts['tests']} thresholds, positive-angle duplicate pivot confirmed.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    replay(Path(sys.argv[1]))
    hyperplane()
    budgets()
    numerics()
    grid()
