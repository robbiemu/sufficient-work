"""Independent exact checks for prehead.md. Only the standard library is used."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt


def misses(order, k):
    return len(set(range(k)).difference(order[:k]))


def extend(order, N, k):
    return min(misses(order, s)
               for s in range(max(0, k+len(order)-N), min(k, len(order))+1))


def classes(N, k, r):
    """Count all restrictions of the adjacent block witness by retained sizes."""
    sizes = (k-r, r, r, N-k-r)
    histogram = [Counter() for _ in range(N+1)]
    for A, X, Y, D in product(*(range(m+1) for m in sizes)):
        weight = comb(k-r, A)*comb(r, X)*comb(r, Y)*comb(N-k-r, D)
        b = A+X+Y+D
        order = (list(range(A)) + list(range(A+X, A+X+Y))
                 + list(range(A, A+X)) + list(range(A+X+Y, b)))
        e = extend(order, N, k)
        assert e == max(0, r-(N-b)+min(k-r-A, N-k-r-D))
        histogram[b][e] += weight
    assert all(sum(row.values()) == comb(N, b) for b, row in enumerate(histogram))
    return histogram


def deletion_test(N=7):
    """Project minima downwards, then count ordered deletions upwards."""
    children = [{} for _ in range(N+1)]
    for m in range(1, N+1):
        smaller = {p: i for i, p in enumerate(permutations(range(m-1)))}
        for p in permutations(range(m)):
            children[m][p] = [smaller[tuple(x-(x>y) for x in p if x != y)]
                              for y in range(m)]
    checks = 0
    for k in range(1, N):
        h = [misses(p, k) for p in children[N]]
        minima = [None]*N+[h]
        for m in range(N, 0, -1):
            low = [N]*factorial(m-1)
            for value, row in zip(minima[m], children[m].values(), strict=True):
                for j in row:
                    low[j] = min(low[j], value)
            assert low == [extend(p, N, k) for p in permutations(range(m-1))]
            minima[m-1] = low
        for r in range(1, min(k, N-k)+1):
            counts = classes(N, k, r)
            for g in range(r):
                for b in range(N+1):
                    v = [int(e <= g) for e in minima[b]]
                    for m in range(b+1, N+1):
                        v = [sum(v[j] for j in row) for row in children[m].values()]
                    worst = max(x for x, err in zip(v, h, strict=True) if err >= r)
                    assert worst == factorial(N-b)*sum(counts[b][e] for e in range(g+1))
                    checks += 1
    print("deletion propagation", factorial(N), "orders", checks, "worst risks")


def graph_test(N=6):
    edges = list(combinations(range(N), 2))
    masks = {s: sum(1 << i for i, (a, b) in enumerate(edges) if a in s and b in s)
             for size in range(2, N+1) for s in combinations(range(N), size)}
    for b in range(2, N+1):
        needed = [mask for s, mask in masks.items() if len(s) == b]
        best = [0]*(len(edges)+1)
        for graph in range(1 << len(edges)):
            m = graph.bit_count()
            best[m] = max(best[m], sum(graph & x == x for x in needed))
        for m, count in enumerate(best):
            a = isqrt(8*m+1)
            a = (1+a)//2
            assert count == comb(a, b)+comb(m-comb(a, 2), b-1)
    print("clique counts", 1 << len(edges), "graphs", (N-1)*len(best), "maxima")


def increasing(p):
    """Count clean suborders ending at each position, separated by length."""
    end = []
    for i, x in enumerate(p):
        row = [0, 1]+[0]*(len(p)-1)
        for j in range(i):
            if p[j] < x:
                for length in range(1, j+2):
                    row[length+1] += end[j][length]
        end.append(row)
    return [Fraction(1)]+[Fraction(sum(c), comb(len(p), b))
                          for b, c in enumerate(zip(*end)) if b]


def boundary(name, risks, expected):
    cap = next(b for b, q in enumerate(risks) if 20*q <= 1)
    assert all(x >= y for x, y in zip(risks, risks[1:]))
    assert cap == expected
    print(name, cap, risks[cap-1], risks[cap])


def thresholds():
    ids = list(range(64))
    p = ids[:55:-1]+ids[:26]+[55]+ids[26:55]
    assert sum(x > y for x, y in combinations(p, 2)) == 505
    clean = increasing(p)
    boundary("Kendall", clean, 17)
    assert clean[32] == Fraction(975, 957334)
    rev = ids[15::-1]+ids[:15:-1]
    assert misses(rev, 16) == 0 and sum(x > y for x, y in combinations(rev, 2)) == 1248
    for r in (5, 1):
        p = ids[:16-r]+ids[16:16+r]+ids[16-r:16]+ids[16+r:]
        boundary(f"clean r={r}", increasing(p), 33 if r == 5 else 63)
        hist = classes(64, 16, r)
        for g in range(r):
            risks = [Fraction(sum(row[e] for e in range(g+1)), comb(64, b))
                     for b, row in enumerate(hist)]
            boundary(f"hits r={r} g={g}", risks, 65-r+g)
        # The separate game with all head ranks supplied before probing.
        known = [Fraction(1)]*65
        for s, t in product(range(17), range(49)):
            both = (comb(16, s)-comb(16-r, s))*(comb(48, t)-comb(48-r, t))
            known[s+t] = min(known[s+t], 1-Fraction(both, comb(16, s)*comb(48, t)))
        boundary(f"known head r={r}", known, 31 if r == 5 else 62)


def directions():
    N, k = 64, 16
    ids = list(range(N))
    Q = 80*10**7
    delta = Q//80  # All coordinates in units of 1/Q. rho = 4/5.
    head = [(delta if i < k else 0)-2*i for i in ids]
    full = [-2*i for i in ids]
    full[15], full[16] = full[16], full[15]

    def rows(a, tau):
        assert len(set(a)) == len(set(tau)) == N
        answer = []
        for i, (x, t) in enumerate(zip(a, tau)):
            assert -delta < x < 2*delta and abs(t) < delta
            rad = Q**2-delta**2-x**2-(t-x)**2
            assert rad > 0
            # A signed square root, on one of two orthogonal hidden axes.
            sign = (-1)**i
            axis = 4+2*(i >= k)
            answer.append(((0, x, delta, t-x, 0, 0, 0, 0), axis, sign, rad))
        return answer

    def update(selected, centered):
        lo, hi = [0]*8, [0]*8
        for i, (base, axis, sign, rad) in enumerate(original):
            c = N*(i in selected)-k if centered else int(i in selected)
            for j, value in enumerate(base):
                lo[j] += c*value
                hi[j] += c*value
            root = isqrt(rad)
            x, y = c*sign*root, c*sign*(root+1)
            lo[axis] += min(x, y)
            hi[axis] += max(x, y)
        norm2 = sum(0 if x <= 0 <= y else min(x*x, y*y) for x, y in zip(lo, hi))
        assert norm2 > 0
        return list(zip(lo, hi)), norm2

    def rank(values):
        return sorted(ids, key=values.__getitem__, reverse=True)

    original = rows(head, full)
    H, F = rank(head), rank(full)
    assert H == ids and F == ids[:15]+[16, 15]+ids[17:]
    for centered in (False, True):
        R, u = update(H[:k], centered)
        S, v = update(F[:k], centered)
        terms = [[x*y for x in X for y in Y] for X, Y in zip(R, S)]
        bound = max(abs(sum(map(min, terms))), abs(sum(map(max, terms))))
        assert 25*bound**2 < 16*u*v
        print("centered" if centered else "raw", "abs cosine below",
              Fraction(1+isqrt(10**12*bound**2//(u*v)), 10**6))

    for i in ids:
        a, t = head.copy(), full.copy()
        if i < 15:
            a[i], t[i] = min(a)-2, min(t)-2
        elif i > 16:
            a[i], t[i] = max(a)+2, max(t)+2
        else:
            t[i] = -2*i+(1 if i == 15 else -1)
            assert rank(a) == rank(t)
        realized = rows(a, t)
        assert all(realized[j] == original[j] for j in ids if i != j)
        winners = set(rank(a)[:k])
        assert winners == set(rank(t)[:k])
        assert k*delta > 0 and N*sum(a[j] for j in winners) > k*sum(a)
    print("strict completions preserving all 63 observed vectors", N, "sets, 2 orders")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    graph_test()
    deletion_test()
    thresholds()
    directions()

