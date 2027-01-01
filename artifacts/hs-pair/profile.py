"""Run python3 -B artifacts/hs-pair/profile.py (Python 3.10+).

Raw peaks are sums of d signs. Divide by d for normalized outputs.
All product and peak checks are integral. Walsh shift scores use floats.
We simulate product calls densely and check their outputs separately. No
timing claim or fast implementation of arbitrary Hadamard products.
"""

from itertools import product
from math import cosh, log, prod, sqrt
from random import Random


def W(i, j):
    return (-1)**(i & j).bit_count()


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def signs(rng, n):
    return rng.choices((-1, 1), k=n)


def private(rng, t):
    # Independent permutations, signs, and optional switch of a rectangle.
    rows, cols = (rng.sample(range(t), t) for _ in range(2))
    left, right = signs(rng, t), signs(rng, t)
    switch = t >= 16 and rng.randrange(2)
    A = [[left[i]*right[j]*W(i, j)*(-1 if switch and i % 4 == 0 and j < t//4 else 1)
          for j in cols] for i in rows]
    packed = [sum(1 << j for j, s in enumerate(row) if s < 0) for row in A]
    assert all((x ^ y).bit_count() == t//2 for i, x in enumerate(packed) for y in packed[:i])
    return A


def tree(row, scale):
    levels = [[cosh(scale*x) for x in row]]
    while len(levels[-1]) > 1:
        a = levels[-1]
        levels.append([(x+y)/2 for x, y in zip(a[::2], a[1::2])])
    return levels[::-1]


def shared(C):
    """MSB-first conditional shifts from deterministic-walsh-sign-selection.tex."""
    m, B = len(C), len(C[0])
    rate = sqrt(2*log(2*m*B))
    scale = [rate/sqrt(dot(c, c)) if any(c) else 0 for c in C]
    G = [prod(cosh(s*x) for x in c) if s else 0 for c, s in zip(C, scale)]
    spectra = [c[:] for c in C]
    v = [1]*B
    h = 1
    while h < B:
        for p in range(0, B, 2*h):
            q = p+h
            pairs = [(tree(c[p:q], s), tree(c[q:q+h], s)) for c, s in zip(spectra, scale)]
            weights = [g/(L[0][0]*R[0][0]) for g, (L, R) in zip(G, pairs)]
            shift = 0
            for depth in range(1, h.bit_length()):
                def score(b):
                    return sum(w*sum(x*R[depth][j ^ b] for j, x in enumerate(L[depth]))
                               for w, (L, R) in zip(weights, pairs))
                shift = min((2*shift, 2*shift+1), key=score)
            for j in range(h):
                v[q+j] *= W(shift, j)
            old = sum(G)
            for i, c in enumerate(spectra):
                L, R = pairs[i]
                G[i] = weights[i]*sum(x*R[-1][j ^ shift] for j, x in enumerate(L[-1]))/h
                u, w = c[p:q], c[q:q+h]
                c[p:q+h] = [x+s*w[j ^ shift] for s in (1, -1) for j, x in enumerate(u)]
            assert sum(G) <= old*(1+1e-12)
        h *= 2
    return v, spectra


def coefficients(t, ratio, read, multiply):
    copies, columns = [], []
    for b, r in enumerate(ratio):
        y = b % t
        word = [read(b, y, j) for j in range(t)]
        copies.append(word)
        eps = -1 if sum(r) < 0 else 1
        u = [x if s != eps else 0 for x, s in zip(word, r)]
        z = multiply(b, u) if any(u) else [0]*t
        first = [t*(i == y) for i in range(t)]
        columns.append(first + [eps*(a-2*c) for a, c in zip(first, z)])
    return copies, list(map(list, zip(*columns)))


def replay(t, sizes, seed):
    rng = Random(seed)
    B, d = len(sizes), t*len(sizes)
    assert B >= t and B.bit_count() == t.bit_count() == 1
    A = [private(rng, t) for _ in range(B)]
    sigma = [signs(rng, t) for _ in range(B)]
    x = [signs(rng, t) for _ in range(B)]
    ratio = [rng.sample([-1]*k+[1]*(t-k), t) for k in sizes]
    z = [[a*s for a, s in zip(row, r)] for row, r in zip(x, ratio)]
    g = [min(k, t-k) for k in sizes]

    def observed(b, y, j):
        return sigma[0][y]*A[b][y][j]

    # Two alternative access accounts. The full products use column
    # signings agreeing on the support and cancelling off it.
    def run(full):
        reads = calls = 0

        def read(b, y, j):
            nonlocal reads
            reads += 1
            return observed(b, y, j)

        def oracle(b, u):
            nonlocal calls
            calls += 1
            assert not full or all(abs(s) == 1 for s in u)
            return [sum(observed(b, y, j)*s for j, s in enumerate(u) if s) for y in range(t)]

        def multiply(b, u):
            assert sum(map(abs, u)) == g[b]
            if not full:
                return oracle(b, u)
            a, c = (oracle(b, [x or s for x in u]) for s in (1, -1))
            return [(p+q)//2 for p, q in zip(a, c)]

        result = coefficients(t, ratio, read, multiply)
        assert reads == d and calls == (1+full)*sum(bool(k) for k in g)
        return result

    copies, C = run(False)
    assert (copies, C) == run(True)
    excess = 4*dot(g, g)
    assert all(dot(c, c) == d for c in C[:t])
    assert max(dot(c, c) for c in C[t:]) <= d+excess
    v, spectra = shared(C)
    mask = [[a*s*w for a, s in zip(row, copy)] for row, copy, w in zip(x, copies, v)]
    assert all(abs(s) == 1 for row in mask for s in row)
    outer = [[W(a, b) for b in range(B)] for a in range(B)]
    peaks = []
    for k, bank in enumerate((x, z)):
        signed = [[s*u for s, u in zip(row, values)] for row, values in zip(mask, bank)]
        peak = 0
        for y in range(t):
            c, transformed = C[k*t+y], spectra[k*t+y]
            dense = [dot(block[y], word) for block, word in zip(A, signed)]
            assert dense == [sigma[0][y]*a*w for a, w in zip(c, v)]
            for a, w in enumerate(outer):
                value = sigma[a][y]*dot(w, dense)
                assert value == sigma[a][y]*sigma[0][y]*transformed[a]
                if t <= 8:
                    assert value == sum(sigma[a][y]*W(a, b)*A[b][y][j]*signed[b][j]
                                        for b in range(B) for j in range(t))
                peak = max(peak, abs(value))
            # 2/3 < ln 2 < 1 certifies the logarithmic comparisons by integers.
            assert 3*max(map(abs, transformed))**2 <= 4*((4*d).bit_length()-1)*dot(c, c)
        peaks.append(peak)
    if t == 128:
        assert excess*((4*d).bit_length()-1) == d
        assert -1 in v
    assert 3*max(peaks)**2 <= 4*((8*d).bit_length()-1)*d
    print("B,t", B, t, "reads", d, "subset calls", B-g.count(0),
          "max energy", max(dot(c, c) for c in C), "raw peaks", peaks)


def obstruction():
    t, d = 32, 32**2
    I = range(t)
    A = [[W(i, j) for j in I] for i in I]
    q = [[W(b ^ int(b == 0), j) for j in I] for b in I]
    assert all(sum(r) == 0 for r in q)

    def images(schedule):
        return [[dot(A[y], [W(schedule[b], j)*s for j, s in enumerate(r)])
                 for b, r in enumerate(bank)] for bank in ([[1]*t]*t, q) for y in I]

    bad = images(I)[t]
    assert bad == [0]+[t]*(t-1)
    # Parseval gives this mean square for every outer signing.
    energy = dot(bad, bad)
    assert energy > 2*d*((8*d).bit_length()-1)
    alternate = [(2*b % t) ^ (3 if b >= t//2 else 0) for b in I]
    assert sorted(alternate) == list(I)
    peak = max(abs(dot(row, c)) for c in images(alternate) for row in A)
    assert peak == 2*t and 3*peak**2 < 4*d*((8*d).bit_length()-1)
    print("cyclic mean square", energy, "alternate peak", peak)


def digits():
    """Exhaust all sign choices at each reachable state, merging equal states."""
    rng = Random(77)
    r, t = 4, 8
    A = private(rng, r)
    P = rng.sample(range(r), r)
    D = [A[P[y]]+[s*W(y, j) for j in range(r)] for s in (1, -1) for y in range(r)]
    assert all(dot(row, col) == t*(i == j) for i, row in enumerate(D) for j, col in enumerate(D))
    checks = 0
    for target in ((0, -3, 0, 0), (2, 0, -3, 0), (-3, 2, 0, 1)):
        g = sum(map(bool, target))
        bound = g*max(map(abs, target))
        steps = (2*bound).bit_length()
        E = rng.sample(range(t), g)
        for eps in (1, -1):
            q = [-eps if j in E else eps for j in range(t)]
            assert q.count(-1) == (g if eps == 1 else t-g)
            states = {(target, (0,)*r)}
            supports = set()
            for k in range(steps):
                new = set()
                for v, accum in states:
                    active = [j for j, x in enumerate(v) if x % 2]
                    supports.add(tuple(active))
                    selected = active + list(range(r, r+g-len(active)))
                    rest = [j for j in range(t) if j not in selected]
                    # Physical to logical permutation. Only the layout changes.
                    order = E + [j for j in range(t) if j not in E]
                    pi = dict(zip(order, selected+rest))
                    rows = [[row[pi[j]] for j in range(t)] for row in D]
                    for word in product((-1, 1), repeat=t):
                        other = [s*a for s, a in zip(word, q)]
                        diffs = [dot(row, word)-eps*dot(row, other) for row in rows]
                        u = [0]*r
                        for j in E:
                            if pi[j] < r:
                                u[pi[j]] = word[j]
                        recovered = [0]*r
                        for i, y in enumerate(P):
                            filler = sum(W(i, pi[j]-r)*word[j] for j in E if pi[j] >= r)
                            assert diffs[i] == 2*(dot(A[y], u)+filler)
                            assert diffs[i]+diffs[i+r] == 4*dot(A[y], u)
                            recovered[y] = (diffs[i]+diffs[i+r])//4
                        nxt = tuple((x-s)//2 for x, s in zip(v, u))
                        sums = tuple(a+(b << k) for a, b in zip(accum, recovered))
                        new.add((nxt, sums))
                        checks += 1
                states = new
            assert len(supports) > 1
            for _, sums in states:
                decoded = [(x+bound) % (1 << steps)-bound for x in sums]
                assert decoded == [dot(row, target) for row in A]
    print("signed-digit transitions", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay(1, [0, 1, 1, 0], 5)
    replay(4, [0, 1, 2, 3, 4, 2, 1, 0], 6)
    replay(8, list(range(9))+[4]*7, 7)
    replay(128, [1, 127]*46+[2, 126]*16+[3, 125]*2, 8)
    obstruction()
    digits()
