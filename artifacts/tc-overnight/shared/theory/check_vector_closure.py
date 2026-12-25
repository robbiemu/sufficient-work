"""Exact fixtures for vector-closure.md. Python standard library only."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import gcd


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def times(a, x):
    return a * x[0], a * x[1]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def norm2(x):
    return x[0] ** 2 + x[1] ** 2


def err(x, y):
    return norm2(add(x, times(-1, y)))


def mat(a, b, c, d):
    """Read in row order and store as two columns."""
    return (a, c), (b, d)


def mv(M, x):
    return add(times(x[0], M[0]), times(x[1], M[1]))


def mm(M, N):
    return mv(M, N[0]), mv(M, N[1])


def inv(M):
    (a, c), (b, d) = M
    tau = F(1, det(*M))
    return mat(d * tau, -b * tau, -c * tau, a * tau)


def positive(M):
    return all(x > 0 for v in M for x in v)


E1, E2 = (1, 0), (0, 1)


def check_budgets():
    d1, d2 = F(1, 12), F(1, 12)
    w1, w2 = F(1, 6), F(1, 3)
    a, b = d1 / w1, d2 / w2
    theta = a / (a + b)
    eta = a / theta
    assert eta == b / (1 - theta) == F(3, 4)
    assert (F(1, 8) / w1, d2 / w2) == (F(3, 4), F(1, 4))
    c = ((1, 1), (2, 1), (F(3, 2), 1))
    assert sum(err(v, c[2]) for v in c[:2]) * w1 == d1
    single = (d1 / w1 / norm2(c[1]), d1 / w2 / norm2(c[2]))
    assert single == (F(1, 10), F(1, 13))
    T = mat(1, 1, 0, 1)
    y = (F(-2, 5), F(4, 5))
    # Check the normal equation for y and the resulting cost.
    residual = add(mv(T, y), times(-1, E2))
    assert add(add(y, times(-1, E2)), mv(mat(1, 0, 1, 1), residual)) == (0, 0)
    cost = (err(y, E2) + norm2(residual)) * w2
    assert cost == F(2, 15) > d2
    print(f"budget: theta={theta}, eta={eta}, singleton eta={single[0]},{single[1]}")
    print(f"budget: incumbent={d1}, lower bound on D2 when D1=0 is {cost}")


MATS = (
    mat(3, 7, 2, 6), mat(7, 5, 11, 9), mat(5, 5, 11, 14), mat(5, 4, 17, 19)
)
CORE = ((13, 37), (11, 7), (59, 17))
FINE = ((17, 23), (43, 31))
SIDE = times(F(1, 200), add(FINE[0], times(2, FINE[1])))
A_IDX = (0, 1, 0)
DRAWS = tuple((f"F{i}", f"C{i}{j}") for i in range(1, 4) for j in range(1, 4))
DRAWS += (("G1", "Z"), ("G2", "Z"))


def check_source():
    E = mat(1, F(1, 10), F(1, 10), 1)
    sources = tuple(mm(M, inv(E)) for M in MATS)
    assert len(set(sources)) == 4
    assert all(positive(X) and det(*X) != 0 for X in sources)
    h = tuple(times(FINE[l][0], E1) for l in A_IDX)
    assert len(set(h + FINE)) == 4
    assert len(set(CORE + (SIDE,))) == 4
    assert positive(tuple(mv(E, y) for y in h + FINE + CORE + (SIDE,)))
    labels = {}
    for i in range(3):
        labels[f"F{i+1}"] = mv(sources[i], mv(E, h[i]))
        for j, c in enumerate(CORE, 1):
            labels[f"C{i+1}{j}"] = mv(sources[i], mv(E, c))
    for l, v in enumerate(FINE, 1):
        labels[f"G{l}"] = mv(sources[3], mv(E, v))
    labels["Z"] = mv(sources[3], mv(E, SIDE))
    assert set(labels) == {label for pair in DRAWS for label in pair}
    assert len(labels) == 15
    wedges = [abs(det(x, y)) for x, y in combinations(labels.values(), 2)]
    assert min(wedges) > 0
    print(f"source: {len(DRAWS)} draws, {len(labels)} labels, {len(wedges)} nonzero pair determinants")
    print(f"source: minimum absolute pair determinant={min(wedges)}")
    # Reallocate the same five bits to field sizes (8, 1, 4).
    rows = [MATS[0], MATS[2]]
    for f, c in DRAWS:
        if f in ("F1", "F3"):
            U = MATS[0] if f == "F1" else MATS[2]
            w = CORE[int(c[-1]) - 1]
        else:
            w = CORE[0]
            U = mm((labels[f], labels[c]), inv((h[0], w)))
            rows.append(U)
        assert (mv(U, h[0]), mv(U, w)) == (labels[f], labels[c])
    assert len(rows) == 7
    print("reallocated fields: (8,1,4), seven rows give both losses zero")
    return labels


def check_codes(labels):
    coefficient = 3 * sum(FINE[l][1] ** 2 * norm2(MATS[i][1]) for i, l in enumerate(A_IDX))
    assert coefficient == 791220
    for root in (4, 16):
        eps = F(1, root * root)
        D = mat(1, 0, 0, eps)
        V = mm(D, FINE)
        W = CORE + (mv(D, SIDE),)
        U = MATS[:3] + (mm(MATS[3], inv(D)),)
        assert positive(V) and positive(W) and all(positive(M) for M in U)
        cap = 59 * root
        assert max(z * root for v in V + W for z in v) <= cap
        assert max(F(z, root) for M in U for v in M for z in v) <= cap
        corrected = tuple(
            mm(U[i], mat(1, 0, -eps * FINE[l][1] / FINE[l][0], 1))
            for i, l in enumerate(A_IDX)
        ) + (U[3],)
        assert all(positive(M) for M in corrected)
        indices = tuple((i, l, j) for i, l in enumerate(A_IDX) for j in range(3))
        indices += ((3, 0, 3), (3, 1, 3))
        losses = []
        for rows in (U, corrected):
            first = second = F(0)
            for (i, l, j), (x, y) in zip(indices, DRAWS, strict=True):
                first += err(mv(rows[i], V[l]), labels[x])
                second += err(mv(rows[i], W[j]), labels[y])
            losses.append((first / 11, second / 11))
        assert losses[0] == (coefficient * eps * eps / 11, 0)
        assert losses[1][0] == 0 and losses[1][1] > 0
        print(f"code: cap={cap}, D1={losses[0][0]} at D2=0, corrected D2={losses[1][1]} at D1=0")


def check_relations(labels):
    # Use a common integer scale and primitive ordered relations up to sign.
    vectors = {label: times(200, v) for label, v in labels.items()}
    assert all(z.denominator == 1 for v in vectors.values() for z in v)
    vectors = {label: tuple(map(int, v)) for label, v in vectors.items()}
    relations = {}
    classes = {}
    for tri in permutations(labels, 3):
        x, y, z = (vectors[j] for j in tri)
        a, b, c = det(y, z), det(z, x), det(x, y)
        scale = gcd(a, b, c) * (1 if a > 0 else -1)
        sig = (a // scale, b // scale, c // scale)
        assert len(set(sig)) == 3
        relations[tri] = sig
        classes.setdefault(sig, set()).add(tri)
    expected = [tuple(tuple(f"C{i}{j}" for j in range(1, 4)) for i in range(1, 4))]
    for j, k in combinations(range(1, 4), 2):
        expected.append(tuple((f"F{i}", f"C{i}{j}", f"C{i}{k}") for i in (1, 3)))
    all_matches = {
        frozenset(tuple(tri[i] for i in perm) for tri in family)
        for family in expected for perm in permutations(range(3))
    }
    actual = {frozenset(group) for group in classes.values() if len(group) > 1}
    assert actual == all_matches
    assert len(relations) == 2730 and len(classes) == 2700
    print(f"relations: {len(relations)} ordered triples, {len(classes)} signatures")
    print(f"relations: {len(relations)//6} unordered triples, {len(classes)//6} signatures")
    return relations


def check_partitions(relations):
    """A necessary condition using only the minimum numbers of shared slots."""
    @cache
    def row(draw_ids):
        first = tuple(sorted({DRAWS[i][0] for i in draw_ids}))
        second = tuple(sorted({DRAWS[i][1] for i in draw_ids}))
        return first, second

    @cache
    def compatible(left, right):
        n, m = (max(0, len(a) + len(b) - capacity)
                for a, b, capacity in zip(left, right, (2, 4), strict=True))
        if n + m < 3:
            return True
        triples = tuple(combinations(range(n + m), 3))
        for u in combinations(left[0], n):
            for v in combinations(left[1], m):
                src = u + v
                for x in permutations(right[0], n):
                    for y in permutations(right[1], m):
                        dst = x + y
                        if all(relations[tuple(src[i] for i in t)] ==
                               relations[tuple(dst[i] for i in t)] for t in triples):
                            return True
        return False

    def partitions(index, blocks):
        if index == len(DRAWS):
            yield blocks
            return
        for j, block in enumerate(blocks):
            extended = block + (index,)
            a, b = row(extended)
            if len(a) <= 2 and len(b) <= 4:
                yield from partitions(index + 1, blocks[:j] + (extended,) + blocks[j+1:])
        if len(blocks) < 4:
            yield from partitions(index + 1, blocks + ((index,),))

    count = 0
    surviving = []
    for blocks in partitions(0, ()):
        count += 1
        if all(compatible(row(a), row(b)) for a, b in combinations(blocks, 2)):
            surviving.append(blocks)
    assert count == 4567
    assert surviving == [((0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10))]
    print(f"partitions: {count} respecting capacities, {len(surviving)} passes pairwise tests")


def check_side():
    pairs = tuple(permutations(CORE, 2))
    assert min(abs(det(*pair)) for pair in pairs) == 226
    assert max(c[1] for c in CORE) == 37
    threshold = F(43 * 37**2, 100 * 226)
    assert threshold < min(c[1] for c in CORE)
    count = 0
    for x in pairs:
        for y in pairs:
            P = mm(x, inv(y))
            L = (times(17, E1), times(43, mv(P, E1)))
            R = (times(17, mv(inv(P), E1)), times(43, E1))
            for f in permutations(FINE):
                w = mv(inv(f), SIDE)
                assert sorted(w) == [F(1, 200), F(1, 100)]
                assert all(abs(mv(T, w)[1]) <= threshold for T in (L, R))
                count += 1
    print(f"side slot: {count} ordered cases, bound={threshold}<7")


def gram(M):
    (a, c), (b, d) = M
    return mm(mat(a, c, b, d), M)


def check_transition(labels):
    first, second, third = (gram(M) for M in MATS[:3])
    S = tuple(add(x, y) for x, y in zip(first, third, strict=True)), second
    directions = tuple(mv(inv(M), E2) for M in S)
    h1, h2 = (x[1] for x in directions)
    assert (h1, h2) == (F(3, 70), F(85, 32))
    r = F(43, 17)
    sigma = r * r * h1 + h2
    nu = h1 + h2
    q = -F(sum(x * y for x, y in CORE), sum(y * y for x, y in CORE))
    kappa = sum((x + q * y) ** 2 for x, y in CORE)
    assert q == -F(1561, 1707) and kappa == 3771 - F(1561**2, 1707)
    Y = labels["G1"], labels["G2"]
    forward, backward = (
        F(37, 2) * max(map(abs, add(v, times(-r, u)))) for u, v in permutations(Y)
    )
    R = forward
    assert R == F(162393, 17) < backward
    a2 = 11 * sigma / 3
    b2 = 43**2 * 11 * nu / kappa
    print(f"transition: R={R}, a^2={a2}, b^2={b2}")
    print(f"transition: first constant at B=0 is {R**2 / a2}")
    print(f"transition: sum constant={R**2 / (a2+b2)}, scaled zero-first cutoff={R**2 / b2}")
    count = 0
    for root in (100, 1000):
        cap = root * root
        L = cap - root
        D = mat(1, F(L, 37), -1, F(L, 37))
        for frac in (F(0), F(1, 3), F(1, 2), b2 / (a2 + b2), F(1)):
            t = R * frac
            s = R - t
            row_factors, x = [], []
            for j in range(2):
                p = times((s / sigma) * (-r, 1)[j], directions[j])
                u = times((t / (43 * nu)) * (1, -1)[j], directions[j])
                B = tuple(add(e, times(y / L**2, u)) for e, y in zip((E1, E2), (F(1), q), strict=True))
                row_factors.append(B)
                x.append(mv(inv(B), add(times(FINE[j][0], E1), times(F(1, L**2), p))))
            V = mm(D, x)
            W = tuple(mv(D, c) for c in CORE) + (times(F(1, 200), add(V[0], times(2, V[1]))),)
            U = tuple(mm(mm(MATS[i], row_factors[j]), inv(D)) for i, j in enumerate(A_IDX))
            U += (mm(Y, inv(V)),)
            assert max(abs(z) for v in V + W for z in v) <= cap
            assert max(abs(z) for M in U for v in M for z in v) <= cap
            indices = tuple((i, l, j) for i, l in enumerate(A_IDX) for j in range(3))
            indices += ((3, 0, 3), (3, 1, 3))
            first_sum = second_sum = F(0)
            for (i, l, j), (f, c) in zip(indices, DRAWS, strict=True):
                first_sum += err(mv(U[i], V[l]), labels[f])
                second_sum += err(mv(U[i], W[j]), labels[c])
            assert first_sum / 11 == s**2 / (L**4 * a2)
            assert second_sum / 11 == t**2 / (L**4 * b2)
            if frac == b2 / (a2 + b2):
                assert (first_sum + second_sum) * L**4 / 11 == R**2 / (a2+b2)
            count += 1
    print(f"transition: {count} exact cap and two-loss evaluations")


def check_hidden_pair():
    a = (1, 1)
    for t in (F(1, 2), F(1, 100)):
        slopes = (0, 1, F(1, 2), F(1, 2) + t / 4)
        words = tuple(times(amp, (1, z)) for amp, z in zip((1, 1, 2, 2), slopes, strict=True))
        Y = inv(words[:2])
        Z = inv(words[2:])
        assert det(*words[2:]) == t
        assert mm(Y, words[:2]) == mm(Z, words[2:]) == (E1, E2)
        assert mv(Y, words[2]) == a
        assert err(mv(Y, words[3]), a) == t * t / 2
    # Rows 1,2 prescribe identity bases, making slots 3 and 4 coincide.
    hidden_words = (a, a)
    assert det(*hidden_words) == 0 and det(E1, E2) == 1
    print("tree: two hidden labels, determinant=t, squared observed error=t^2/2")


if __name__ == "__main__":
    check_budgets()
    table = check_source()
    check_codes(table)
    signatures = check_relations(table)
    check_partitions(signatures)
    check_side()
    check_transition(table)
    check_hidden_pair()

