"""Exact finite checks of the two-order pre-ranking bounds. No model input."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def kendall(N, K, b):
    if b < 2:
        return F(1)
    edges = C(N, 2)-K
    a = max(i for i in range(1, N+1) if C(i, 2) <= edges)
    c = edges-C(a, 2)
    return F(C(a, b)+C(c, b-1), C(N, b))


def ordered(N, r, b):
    return F(2*C(N-r, b)-C(N-2*r, b), C(N, b))


def hit(N, k, r, g, b):
    u = N-b
    n = N-k
    lower = max(0, u-r+g+1)
    rejected = sum(C(k-r, a)*C(n-r, d)*C(2*r, u-a-d)
                   for a in range(lower, min(k-r,u)+1)
                   for d in range(lower, min(n-r,u-a)+1))
    return 1-F(rejected, C(N, u))


def restrict(seq, sample):
    """Induced permutation on the sampled H positions."""
    pos = {x:i for i, x in enumerate(sample)}
    return tuple(pos[i] for i in seq if i in pos)


def diff(order, k):
    return sum(i >= k for i in order[:k])


def best_extension(order, N, k):
    b = len(order)
    return min(diff(order, j) for j in range(max(0,k+b-N), min(b,k)+1))


def exhaustive(N):
    M = C(N, 2)
    pop = tuple(range(N))
    full = list(permutations(pop))
    inversions = {p:sum(x > y for x, y in combinations(p, 2)) for p in full}
    size = 0
    for b in range(N+1):
        choices = list(combinations(pop, b))
        seen = {p:[restrict(p, s) for s in choices] for p in full}
        identity = tuple(range(b))
        clean = {p:F(rows.count(identity), len(choices)) for p, rows in seen.items()}
        for K in range(1, M+1):
            worst = max(clean[p] for p in full if inversions[p] >= K)
            assert kendall(N, K, b) == worst
            size += 1
        for k in range(1, N):
            max_r = min(k, N-k)
            exact = {}
            misses = {p:diff(p, k) for p in full}
            for p, rows in seen.items():
                for w in rows:
                    exact[w] = min(exact.get(w, N), misses[p])
            for w, value in exact.items():
                assert value == best_extension(w, N, k)
            for r in range(1, max_r+1):
                bad = [p for p in full if misses[p] >= r]
                assert max(clean[p] for p in bad) == ordered(N, r, b)
                size += 1
                for g in range(r):
                    worst = max(sum(exact[w] <= g for w in seen[p]) for p in bad)
                    assert hit(N, k, r, g, b) == F(worst, len(choices))
                    size += 1
    return size


def edge(name, risk):
    b = next(b for b in range(65) if risk(b) <= F(1,20))
    print(name, b, risk(b-1), risk(b))
    return b


if __name__ == "__main__":
    print("small worst-case checks", sum(exhaustive(n) for n in range(2,7)))
    assert edge("Kendall, identical orders", lambda b:kendall(64,505,b)) == 17
    assert kendall(64,505,32) == F(975,957334)
    for r in (5,1):
        assert edge(f"r={r}, identical orders", lambda b:ordered(64,r,b)) == {5:33,1:63}[r]
    for g in range(5):
        assert edge(f"r=5, at most {g} misses", lambda b:hit(64,16,5,g,b)) == 60+g
    assert edge("r=1, identical sets", lambda b:hit(64,16,1,0,b)) == 64
