"""Exact checks for minimax.md. Standard library, Python 3.10+, assertions on."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

K, L, R, A = 16, 48, 5, F(1, 20)  # L here counts outsiders.


@cache
def pmf(n, h, s, i):
    if not 0 <= i <= s:
        return F(0)
    return F(comb(h, i)*comb(n-h, s-i), comb(n, s))


@cache
def tail(n, h, s, i):
    return sum(pmf(n, h, s, j) for j in range(i+1))


def splits(k, n, b):
    return [(s, b-s) for s in range(max(0, b-n), min(k, b)+1)]


def risk(k, n, r, s, t, i=0, j=0):
    return 1-(1-tail(k, r, s, i))*(1-tail(n, r, t, j))


def perfect():
    def best(b, r=R):
        return min((risk(K, L, r, s, t), s, t) for s, t in splits(K, L, b))

    print("r  first budget and (risk, s, t)   half budget (risk, s, t)  coverage")
    for r in range(1, 7):
        b = next(b for b in range(65) if best(b, r)[0] <= A)
        q, s, t = best(b, r)
        p, u, v = best(32, r)
        print(r, b, q, s, t, "  ", p, u, v, min(1, A/p))
    q, p = best(30)[0], best(31)[0]
    assert A/q == F(32994, 33485)
    clean = risk(K, L, R, 10, 22)
    frozen = clean+pmf(K, R, 10, 1)*pmf(L, R, 22, 1)
    assert frozen == F(1189, 25662)
    assert frozen*comb(K, 10)*comb(L, 22) == 10161049974090048
    print("b=30, optimum coverage", A/q, "frozen split clean risk", clean, "one inversion", frozen)
    mix = (A-p)/(q-p)
    intercept = 33-p/(q-p)
    assert intercept >= 0
    assert all(64-b <= intercept+best(b)[0]/(q-p) for b in range(65))
    assert 33+mix == intercept+A/(q-p)
    print("weight on b=30", mix, "maximum expected savings", 33+mix)


def rectangular_upper(g, u, v, penalty):
    # Bellman recursion with reverse deletion probabilities, zero = no visible cross.
    @cache
    def value(s, t, x, y):
        if x > R or y > R:
            return F(0)
        if s+t == 32:
            def probability(a, b):
                if x == 0:
                    return 1-(1-pmf(K, a, s, 0))*(1-pmf(L, b, t, 0))
                return pmf(K, a, s, x)*pmf(L, b, t, y)
            return max(F(0), u*probability(g, R)+v*probability(R, g)-penalty*probability(R, R))
        options = []
        if s < K:
            z = ((x+1)*value(s+1, t, x+1, y) if x else
                 sum(value(s+1, t, 1, j) for j in range(1, min(R, t)+1)))
            options.append(((s+1-x)*value(s+1, t, x, y)+z)/(s+1))
        if t < L:
            z = ((y+1)*value(s, t+1, x, y+1) if y else
                 sum(value(s, t+1, i, 1) for i in range(1, min(R, s)+1)))
            options.append(((t+1-y)*value(s, t+1, x, y)+z)/(t+1))
        return max(options)
    return (value(0, 0, 0, 0)+penalty*A)/(u+v)


def imperfect():
    print("g  monotone optimum  (s,t,i,j)  adaptive upper   decimal interval   full-power budgets")
    weights = [(13, 987, 11484), (19, 981, 7127), (16, 984, 3602), (0, 1000, 1879)]
    for g, w in enumerate(weights, 1):
        def point(s, t, i, j):
            q = risk(K, L, R, s, t, i, j)
            p = tail(K, g, s, i)*tail(L, g, t, j)
            return p/q, (s, t, i, j), q
        ratio, arg, q = max(point(s, t, i, j) for s, t in splits(K, L, 32)
                            for i, j in product(range(s), range(t)))
        assert q >= A and ratio >= 1  # thinning this point attains the slope bound
        upper = rectangular_upper(g, *w)
        lo = next(b for b in range(65)
                  if sum(F(comb(i-1, g)*comb(K-i, R-g-1), comb(K, R)) *
                         (1-tail(L, R, min(L, b-i), g))
                         for i in range(g+1, min(K, b)+1)) >= 1-A)
        hi = next(b for b in range(65) if any(risk(K, L, R, s, t, g, g) <= A
                                               for s, t in splits(K, L, b)))
        print(g, ratio*A, arg, upper, f"{float(ratio*A):.7f} {float(upper):.7f}", lo, hi)


def words(k, n):
    for idx in combinations(range(k+n), k):
        yield "".join("I" if i in idx else "O" for i in range(k+n))


def ranks(w, c):
    return tuple(i for i, x in enumerate(w) if x == c)


def three(w):
    # First I and O, then c. Record the full order of the three arrival labels.
    out = Counter()
    for i, o, c in product(ranks(w, "I"), ranks(w, "O"), "IO"):
        for z in set(ranks(w, c))-{i, o}:
            pi = tuple(sorted(range(3), key=(i, o, z).__getitem__))
            out[c, i < o, pi] += F(1, 12*(w.count(c)-1))
    return out


def seven():
    for s, t in ((1, 2), (2, 1)):
        for i, j in product(range(s), range(t)):
            q = risk(3, 4, 3, s, t, i, j)
            p = tail(3, 2, s, i)*tail(4, 2, t, j)
            assert p <= F(1, 18)+F(10, 9)*q
    tested = {w: three(w) for w in words(3, 4)}
    lo = {}
    for w, tab in tested.items():
        a = b = c = d = e = F(0)
        for (side, io, pi), p in tab.items():
            word = "".join(("IO"+side)[i] for i in pi)
            if side == "O":
                a += p*(word == "IOO")
                d += p*(io and word == "IOO")
                e += p*io
            else:
                b += p*(word != "OII")
                c += p*(word == "IOI")
                d += p*(not io and word == "IOI")
                e += p*(not io and word == "IOI")
        lo[w] = ((4*a+b)/5, (31*a+6*b+3*c)/40, (14*a+3*d+3*e)/20)
    for j, target in enumerate((F(1, 9), F(17, 144), F(11, 90))):
        assert min(v[j] for w, v in lo.items() if w[:3] != "OOO") == target
        assert max(v[j] for w, v in lo.items() if w[:3] == "OOO") <= A

    for adaptive, (u, v, z) in enumerate(((5, 7, 15), (2, 1, 4))):
        score = Counter()
        for w, weight in zip(("OOIOIIO", "OOIOOII", "OOOIIOI"), (u, v, -z)):
            for (side, io, pi), p in tested[w].items():
                score[side, io, pi] += weight*p
        gain = Counter()
        for (side, io, _), x in score.items():
            gain[side, io] += max(0, x)
        if adaptive:
            opt = sum(max(gain[c, io] for c in "IO") for io in (0, 1))
        else:
            opt = max(sum(gain[c, io] for io in (0, 1)) for c in "IO")
        assert opt/(u+v) == F(1, 18)
        assert (opt+z*A)/(u+v) == (F(17, 144), F(11, 90))[adaptive]
    print("N=7 35 orders, exact monotone/nonadaptive/adaptive", F(1, 9), F(17, 144), F(11, 90))


def eight():
    worst = F(0)
    for w in words(4, 4):
        if w[:4].count("O") < 3:
            continue
        fail = Counter()
        for a, b in product(*(combinations(ranks(w, c), 2) for c in "IO")):
            sample = a+b
            pilot = "".join(w[i] for i in sorted(sample))
            for c in "IO":
                for z in set(ranks(w, c))-set(sample):
                    v = "".join(w[i] for i in sorted(sample+(z,)))
                    fail[pilot, c] += F(v[:v.count("I")].count("O") < 2, 72)
        controls = set(p for p, _ in fail)
        policy = sum(fail[p, "I"] if p == "IOOI" else fail[p, "O"] if p == "OIIO"
                     else (fail[p, "I"]+fail[p, "O"])/2 for p in controls)
        worst = max(worst, policy)
        if w == "OIOOIIOI":
            assert sum(min(fail[p, c] for c in "IO") for p in controls) == F(5, 12)
    assert worst == F(5, 12)
    print("N=8 full coverage, minimum adaptive risk", worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    perfect()
    imperfect()
    seven()
    eight()
