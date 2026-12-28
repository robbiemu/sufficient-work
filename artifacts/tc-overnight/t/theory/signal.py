"""Exact replay of the exchange bound and the tied softmax examples."""
from fractions import Fraction as Q
from math import comb, isqrt


def inner(x, y):
    if len(x) > len(y):
        x, y = y, x
    return sum((a * y[i] for i, a in x.items() if i in y), Q(0))


def linear(terms):
    out = {}
    for a, x in terms:
        for i, b in x.items():
            out[i] = out.get(i, 0) + a * b
    return {i: a for i, a in out.items() if a}


def outer(block, x, y):
    return {(block, i, j): a * b for i, a in x.items() for j, b in y.items() if a and b}


def product(mat, x):
    return {i: t for i, row in mat.items() if (t := inner(row, x))}


def pullback(mat, y):
    return linear((a, mat[i]) for i, a in y.items() if i in mat)


def norm2(x):
    return inner(x, x)


def signed2(x, y):
    xy = inner(x, y)
    return xy * abs(xy) / (norm2(x) * norm2(y))


def ranking(scores):
    return sorted(scores, key=lambda i: (-scores[i], i))


def direction(g, pool, ids):
    return linear((Q(int(i in ids), len(ids)) - Q(1, len(pool)), g[i]) for i in pool)


def check_extremizers():
    ntests = 0
    for n in range(3, 11):
        pool = range(n)
        for m in range(1, n):
            for k in range(1, m + 1):
                h = min(k, m - k)
                S, F = set(range(k)), set(range(h, h + k))
                for a in [Q(1, 2), Q(1), Q(2), Q(3)]:
                    # q = first axis. Project onto the axis (1,1,0) and the last axis.
                    g = {i: {0: a if i < m else -m * a / (n - m),
                             1: 2 + int(i in S) - int(i in F), 2: 1} for i in pool}
                    assert set(ranking({i: x[0] + x[1] for i, x in g.items()})[:k]) == S
                    assert set(ranking({i: signed2(x, {0: 1}) for i, x in g.items()})[:k]) == F
                    t = Q(h * h, k * k)  # sigma^2 = 2h
                    c = (a*a - t) / (a*a + t)
                    exact = signed2(direction(g, pool, S), direction(g, pool, F))
                    assert exact == c * abs(c)
                    assert (exact >= Q(16, 25)) == (a*a >= 9*t)
                    ntests += 1
    print(f"projected head and actual full cutoff, sharp examples = {ntests}")


# Vocabulary rows 0 (query), 1..N (candidates), -1 and -2 (answer tokens).
K = 16
N = 4*K
M = N + 1
sources = range(M)
pool = range(1, M)
e, b, v, f, z = "ebvfz"
d = {-1: Q(-1, 2), -2: Q(1, 2)}
sign = {i: 1 if i <= 2*K else -1 for i in sources}
den = 2*M + 5
beta, c = Q(2*M + 2, den), Q(2, den)
r = {**dict.fromkeys(sources, c), -1: Q(-M, den), -2: Q(-M, den)}
R = norm2(r)
W = R/4 + Q(9, 2) * beta**2
B = R + Q(33, 8) * beta**2
sigma2 = Q(15, 2) * beta**2
assert R - beta**2/2 == Q(-2, den**2)
assert (W - sigma2/(2*K)) / (W + sigma2/(2*K)) > Q(91, 101)


def run(reversed_order, hidden):
    # Real weights. Use the common temperature multiplier log(2), divide all
    # gradients by that multiplier. Every remaining number is rational.
    E, C = {}, {f: {e: 1}, v: {b: Q(-1, 2), f: Q(1, 2)}}
    widths = {}
    for i in sources:
        eta = Q(i, 10*M)
        a, t = 1 + eta, 1 - eta if reversed_order else Q(1)
        x, y = ("x", i), ("y", i)
        widths[i] = a, t
        E[i] = {e: 1, b: sign[i], x: t}
        if hidden and i:
            E[i][z] = 16 * (sign[i] if hidden == "common" else (-1)**((i - 1)//K))
        C[y] = {x: a/t}
    avg = linear((Q(1, M), E[i]) for i in sources)
    assert z not in avg
    E[-1], E[-2] = {**avg, v: -2}, {**avg, v: 2}

    # Arbitrary test tangent to both uses of E and the middle map C.
    dE = {i: {e: i % 5 - 2, f: i % 3, v: 1} for i in E}
    dC = {f: {e: -1, b: 2}, v: {e: 1, b: 3, z: -1}}
    tangent = {("E", i, j): a for i, row in dE.items() for j, a in row.items()}
    tangent.update({("C", i, j): a for i, row in dC.items() for j, a in row.items()})
    center = linear([(1, outer("E", r, {f: 1})), (-beta/2, outer("E", d, {v: 1})),
                     (2*beta, outer("C", {v: 1}, {b: 1}))])
    axis = linear([(beta, outer("E", d, {f: 1})), (Q(-1, 2), outer("E", r, {v: 1})),
                   (2*beta, outer("C", {v: 1}, {e: 1}))])
    assert (norm2(center), norm2(axis), inner(center, axis)) == (B, W, 0)
    heads, full, values, residuals = {}, {}, {}, []
    for i in sources:
        s = sign[i]
        a, t = widths[i]
        h = product(C, E[i])
        logits = product(E, h)
        values[i] = h, logits
        label = -1 if s > 0 else -2
        assert logits == {-1: s, -2: -s} and max(logits, key=logits.get) == label
        mass = {j: Q(2)**int(logits.get(j, 0)) for j in E}
        total = sum(mass.values())
        err = {j: w/total - int(j == label) for j, w in mass.items()}
        assert err == linear([(1, r), (s*beta, d)])
        dh = pullback(E, err)
        heads[i] = outer("E", err, h)
        lookup = outer("E", {i: 1}, pullback(C, dh))
        middle = outer("C", dh, E[i])
        full[i] = linear([(1, heads[i]), (1, lookup), (1, middle)])
        # Independent forward differential of the logits, using E twice.
        hd = linear([(1, product(dC, E[i])), (1, product(C, dE[i]))])
        ld = linear([(1, product(dE, h)), (1, product(E, hd))])
        assert inner(full[i], tangent) == inner(err, ld)
        assert inner(heads[i], lookup) == s*beta*c != 0
        extra = 2*s*beta*E[i].get(z, 0)
        u = linear([(1, full[i]), (-1, center), (-s, axis), (-extra, {("C", v, z): 1})])
        D = (R + beta**2/2)*a*a + beta**2*(2+4*t*t)
        assert norm2(u) == D < sigma2
        assert inner(u, center) == s*beta*c and inner(u, axis) == 0
        assert all(inner(u, w) == 0 for w in residuals)
        residuals.append(u)
        assert norm2(full[i]) == B + W + D + 2*s*beta*c + extra**2
        if i:
            assert inner(full[0], full[i]) == B + s*W + (1+s)*beta*c

    def order(g):
        scores = {i: signed2(g[i], g[0]) for i in pool}
        assert len(set(scores.values())) == N
        assert all(sign[i]*scores[i] > 0 for i in pool)
        return ranking(scores)

    H, F = order(heads), order(full)
    S, T = set(H[:K]), set(F[:K])
    assert H == list(range(1, 2*K+1)) + list(range(N, 2*K, -1))
    if reversed_order:
        assert F == list(range(2*K, 0, -1)) + list(range(2*K+1, N+1))
        assert not S.intersection(T)
    else:
        assert F == H
    pos = {j: i for i, j in enumerate(F)}
    discord = sum(pos[x] > pos[y] for i, x in enumerate(H) for y in H[i+1:])
    tau = 1 - Q(2 * discord, comb(N, 2))
    assert tau == (Q(1, 63) if reversed_order else 1)
    score = signed2(direction(full, pool, S), direction(full, pool, T))
    if hidden == "split":
        assert score < -Q(99, 100)**2
    else:
        assert score > Q(91, 101)**2
    # The displayed cosine magnitude is truncated. All tests above are exact.
    trunc = isqrt(abs(score.numerator)*10**12 // score.denominator)
    label = hidden or ("reverse" if reversed_order else "agree")
    print(f"{label}: overlap {len(S&T)}/{K}, tau {tau}, cosine x 1e6 toward zero "
          f"{trunc if score > 0 else -trunc}")
    common = (heads, values, full[0], [inner(full[i], full[0]) for i in pool])
    return common, [norm2(full[i]) for i in pool], score


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_extremizers()
    same = run(False, None)
    reverse = run(True, None)
    common = run(True, "common")
    split = run(True, "split")
    assert same[0] == reverse[0] == common[0] == split[0]
    assert common[1] == split[1]
    assert reverse[2] == common[2]
    print("tied observations and boundary checks passed")
