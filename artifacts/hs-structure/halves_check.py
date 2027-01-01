"""Run python3 -B artifacts/hs-structure/halves_check.py.

Exact finite Walsh checks. The slice and random experiments use illustrative m
and K=4. The counts charge products up to the first success, excluding the
extra verification and the second sparse test if the first already passed.
Reports give products, tight inputs, near inputs, near scaled outputs and
squared norm. Near means absolute value at least 1/2 on (v, sqrt(2) Hv).
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import ceil, log
from random import Random


def walsh(v):
    b = list(v)
    w = 1
    while w < len(b):
        for i in range(0, len(b), 2 * w):
            for j in range(i, i + w):
                b[j], b[j + w] = b[j] + b[j + w], b[j] - b[j + w]
        w *= 2
    return b


def mul(v, w):
    return [x * y for x, y in zip(v, w)]


def norm(v):
    return sum(x * x for x in v)


def unit(d, j):
    return [int(i == j) for i in range(d)]


def apply(D, v):
    # d C v. Two products, since raw Walsh is symmetric.
    return walsh(mul(D, walsh(v)))


class Trial:
    def __init__(self, D, J, v):
        d = len(v)
        assert all(not x or i in J for i, x in enumerate(v))
        b = walsh(v)
        self.v = v
        self.b = b
        self.energy = norm(v)
        self.score = sum(s * x * x for s, x in zip(D, b))  # d v^T C v
        assert norm(b) == d * self.energy
        assert self.score == d * self.energy - 2 * sum(x*x for s, x in zip(D, b) if s < 0)
        self.box = max(d * max(map(abs, v))**2, 2 * max(map(abs, b))**2)  # d M²

    def report(self, scale, products):
        # Return v / sqrt(scale/d). Count near faces on the scaled graph.
        d = len(self.v)
        assert 0 < self.box <= scale
        faces = sum(d * x*x == scale for x in self.v)
        near = sum(4*d * x*x >= scale for x in self.v)
        outputs = sum(8 * x*x >= scale for x in self.b)
        return products, faces, near, outputs, Fraction(d * self.energy, scale)


def replay(J, R, m, inspect=False):
    d = 2 * len(J)
    k = d // 2
    assert len(R) == k and 1 <= m <= k // 2
    D = [1 - 2 * (i in R) for i in range(d)]
    N = 16 * 10**16 * ceil(log(128*d*d))**3  # 1/nu in motion.md
    inputs = [i for i in range(d) if i in J]
    left = sum(i < k for i in inputs)
    side = inputs[:left] if left >= k // 2 else inputs[left:]
    v, w = [0]*d, [0]*d
    for a, i in enumerate(inputs[:m]):
        v[i] = D[2*a] * D[2*a+1]
    for i in side[:m]:
        w[i] = 2 * ((i ^ k) in J) - 1
    sparse = [Trial(D, J, u) for u in (v, w)]
    passes = []
    for t in sparse:
        assert t.energy == m
        passes.append(t.box <= d and N * t.score >= -m*d)
    if not inspect and any(passes):
        i = passes.index(True)
        return tuple(passes), sparse[i].report(d, i+1)

    j, q = inputs[0], next(i for i in range(d) if i not in J)
    pair = []
    for i in (j, q):
        c = apply(D, unit(d, i))
        assert c[i] == 0 and norm(c) == d*d
        pair.append(Trial(D, J, [x if a in J else 0 for a, x in enumerate(c)]))
    # Columns are d times the stated vectors, so s is in units 1/(N d³).
    scores = [N * t.score + d * t.energy for t in pair]
    best = pair[scores.index(max(scores))]
    answer = None
    if 2 * sum(scores) >= d**3 and best.box <= 4**2 * d**2:
        assert 4 * max(scores) >= d**3 and best.score * N >= -d * best.energy
        answer = best.report(best.box, 8)
        assert answer[-1] >= Fraction(d, 8 * N * 4**2)
    if inspect:
        return sparse, pair, answer
    return tuple(passes), answer


J16 = {0, 1, 2, 3, 4, 6, 8, 9}
R16 = {0, 1, 2, 3, 4, 5, 8, 10}


def examples():
    sparse, (x, y), answer = replay(J16, R16, 2, True)
    for t in sparse:
        assert t.v == [1, 1] + [0]*14 and t.b == [2, 0]*8
        assert t.score == -8 and t.box == 16
    assert x.v == [4*i for i in (0, -1, -1, 0, -2, 0, 1, 0, -2, 1, 0, 0, 0, 0, 0, 0)]
    assert y.v == [4*i for i in (-1, -2, 0, 1, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0)]
    assert (x.energy, y.energy, x.score, y.score) == (192, 128, 512, -512)
    assert x.box == 16**3 // 2 and answer[-1] == Fraction(3, 2)
    print("d=16 columns", answer)

    # A two-eigenvalue instance with B² = I/2. Check every source.
    J, R = {0, 3, 1, 4}, {0, 1, 2, 4}
    D = [1 - 2 * (i in R) for i in range(8)]
    for i in range(8):
        c = apply(D, unit(8, i))
        t = Trial(D, J, [a if j in J else 0 for j, a in enumerate(c)])
        assert t.energy == 32 and t.score == 0
        if i in J:
            assert [a if j in J else 0 for j, a in enumerate(apply(D, t.v))] == [
                32*x for x in unit(8, i)]

    J = set(range(64))
    sparse, (x, y), answer = replay(J, J, 16, True)
    assert all(t.box == 2 * 16**2 > 128 for t in sparse)
    assert x.energy == 0 and y.v == [-128] + [0]*127 and answer is None
    q = [(-1)**((a & b).bit_count()) for a in range(8) for b in range(8)]
    alt = Trial([-1]*64 + [1]*64, J, q + [0]*64)
    assert alt.box == 128 and alt.energy == 64 and alt.score == 0
    d = 2**19
    m = d // (40 * ceil(log(2*d)))  # prescribed h=1, first-half DC peak
    assert 2*m*m > d
    print("first halves d=128 column energy after scaling", y.report(y.box, 8)[-1],
          "alternative", alt.energy, "d=2^19 prescribed m", m)


def signs(s):
    # Act by K separately on successive pairs of bits.
    q, r = [], []
    for a in range(1 << s):
        for b in range(1 << s):
            kb = sum((0, 2, 3, 1)[(b >> i) & 3] << i for i in range(0, s, 2))
            q.append((-1)**((a & b).bit_count()))
            r.append((-1)**((a & kb).bit_count()))
    return q, r


def powers(D, E):
    d = len(D)
    assert d in (16, 32)
    for j in range(d):
        e = unit(d, j)
        v = e
        fifth = e if d == 16 else e[16:] + [-x for x in e[:16]]
        tenth = e if d == 16 else [-x for x in e]
        for h in range(1, 11):
            v = mul(E, apply(D, v))
            if h == 5:
                assert v == [d**5 * x for x in fifth]
        assert v == [d**10 * x for x in tenth]


def mixed(s):
    q, r = signs(s)
    n, a = len(q), 1 << s
    d = 2*n
    D, E = q + [-x for x in q], r + [-x for x in r]
    J = {i for i in range(d) if E[i] == 1}
    R = {i for i in range(d) if D[i] == -1}
    assert all(set(map(abs, walsh(v))) == {a} for v in (q, r, mul(q, r)))
    if s == 2:
        powers(q, r)
        powers(D, E)
    # Walsh convolution gives every row of H P_J H^T by translation.
    assert sum(map(abs, walsh([int(i in J) for i in range(d)]))) == d*(1+a)//2

    def column(v):
        # d P_J C v, acting as d B on inputs supported on J.
        return [x if i in J else 0 for i, x in enumerate(apply(D, v))]

    tr2 = tr4 = 0
    for i in range(d):
        v = column(unit(d, i))
        t = Trial(D, J, v)
        assert t.score == 0 and t.box == 2*d*d
        assert t.report(t.box, 3)[1] == (n - a if i < n else n + a)//2
        if i in J:
            u = column(v)
            tr2 += norm(v)
            tr4 += norm(u)
            w = column(u)
            # 16 B^5 - 20 B^3 + 5 B, clearing all denominators.
            assert all(16*h - 20*d*d*g + 5*d**4*f == 0
                       for h, g, f in zip(column(column(w)), w, v))
    assert 2*tr2 == (n-1)*d**2 and 8*tr4 == 3*(n-1)*d**4

    _, pair, answer = replay(J, R, a, True)
    # P_range = (20 B² - 16 B⁴)/5. Each column is on a single side
    # of the off-diagonal B, splitting range mass equally between signs.
    leakage = []
    for t in pair:
        u = column(t.v)
        leakage.append(Fraction(20*d*d*norm(u) - 16*norm(column(u)), 10*d**4*t.energy))
    assert leakage == [Fraction(1, 2), Fraction(3*(a+1), 10*(a-1))]
    assert answer[1] == answer[-1] == (n-a)//2
    flags, first = replay(J, R, a)
    print("mixed d", d, "m", a, "sparse", flags, "first", first,
          "pair after both", answer, "relative squared leakage", *leakage)


def modulation():
    # The review's alternate list, not the public primes. Raw block signs.
    q, r = signs(2)
    words = []
    for c in range(16):
        y = mul(q, walsh(unit(16, c)))
        u = walsh(y) + walsh(mul(r, y))
        assert set(u) == {-4, 4}
        words.append([x//4 for x in u])
        for sign in (1, -1):
            left = walsh(words[-1][:16])
            right = mul(r, walsh([sign*x for x in words[-1][16:]]))
            b = [x+y for x, y in zip(left, right)] + [x-y for x, y in zip(left, right)]
            target = [8*z for z in y]
            assert b == (target + [0]*16 if sign == 1 else [0]*16 + target)
            # Lift to one input copy and two copies of R at width 64.
            assert norm(b+b) == 64*32 and 2*norm(b[16:]) == (0 if sign == 1 else 64*32)
    for i, row in enumerate(zip(*words)):
        for j, col in enumerate(zip(*words)):
            dot = sum(mul(row, col))
            if i//16 == j//16:
                assert dot == (16 if i == j else 0)
            else:
                assert abs(dot) == 4
    print("alternate list d=32 words", len(words), "peak² 2, outside fraction 0 -> 1")


def experiment(name, cases, m, expected):
    passes, results = Counter(), []
    for J, R in cases:
        flags, answer = replay(J, R, m)
        passes[flags] += 1
        if answer:
            results.append(answer)
    counts = Counter(t[0] for t in results)
    misses = sum(passes.values()) - len(results)
    assert (counts[1], counts[2], counts[8], misses) == expected
    print(name, "m", m, "sparse TT/TF/FT/FF",
          [passes[i, j] for i in (True, False) for j in (True, False)],
          "accepted at 1/2/8 products", [counts[i] for i in (1, 2, 8)],
          "misses", misses,
          "min faces/near input/near output/energy", *map(min, list(zip(*results))[1:]))


def random_cases(rng, forced):
    for _ in range(128):
        if forced:
            # Pin only a prefix and its partners. Both rules then give
            # constant signs on [0,16), irrespective of the irregular bulk.
            J = set(range(16)) | set(rng.sample(range(16, 128), 54))
            J.update(rng.sample(range(144, 256), 58))
            R = {2*i+b for i in rng.sample(range(16), 8) for b in (0, 1)}
            R.update(rng.sample(range(32, 256), 112))
        else:
            J, R = (set(rng.sample(range(256), 128)) for _ in range(2))
        for half in (J, R):
            assert all(any((i ^ shift) not in half for i in half) for shift in range(1, 256))
        yield J, R


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    examples()
    mixed(2)
    mixed(4)
    modulation()
    experiment("fixed J16", ((J16, set(R)) for R in combinations(range(16), 8)),
               2, (8885, 1968, 1457, 560))
    experiment("fixed R16", ((set(J), R16) for J in combinations(range(16), 8)),
               2, (4368, 4759, 2495, 1248))
    experiment("random d=256", random_cases(Random(37), False), 16, (49, 37, 24, 18))
    experiment("forced d=256", random_cases(Random(37), True), 16, (0, 0, 62, 66))
