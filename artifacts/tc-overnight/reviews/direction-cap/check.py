"""Independent rational checks for the update-direction cap. No data files."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import comb


def population():
    # Count samples missing all marks on at least one side, by inclusion-exclusion.
    k, n = 16, 48
    for r in (1, 5):
        best = [Q(1)] * (k + n + 1)
        for s in range(k + 1):
            for t in range(n + 1):
                x, y = comb(k, s), comb(n, t)
                a, b = comb(k - r, s), comb(n - r, t)
                risk = Q(a*y + b*x - a*b, x*y)
                best[s+t] = min(best[s+t], risk)
        first = next(i for i, risk in enumerate(best) if risk <= Q(1, 20))
        assert all(x >= y for x, y in zip(best, best[1:]))
        assert best[0] == best[1] == 1 and best[-1] == 0
        assert first == (62 if r == 1 else 31)
        if r == 1:
            assert (best[32], best[61], best[62]) == (Q(2, 3), Q(1, 16), Q(1, 24))
        print("marks", r, "unit coverage from", first, "adjacent risks",
              best[first-1], best[first], "coverage at 32", min(1, Q(1, 20)/best[32]))


def crossing():
    # Test every labeled history, not just a fixed unordered pair of subsets.
    k, n = 3, 2
    ids = tuple(range(k+n))
    pairs = []
    for left in permutations(ids[:k]):
        for right in permutations(ids[k:]):
            good = left + right
            bad = left[:-1] + right[:1] + left[-1:] + right[1:]
            pairs.append((good, bad))
    histories = 0
    for length in range(k+n+1):
        for prefix in permutations(ids, length):
            s = sum(i < k for i in prefix)
            t = length - s
            total, changed = Counter(), Counter()
            for good, bad in pairs:
                seen = tuple(i for i in good if i in prefix)
                other = tuple(i for i in bad if i in prefix)
                total[seen] += 1
                changed[seen] += int(seen != other)
            for seen, count in total.items():
                assert changed[seen]*k*n == count*s*t
                histories += 1
    print("3+2 labeled comparison histories checked", histories)


def small_strata():
    # At the zero-key limit the two orthogonal regular polygons of size <=3
    # have rational Gram matrices. Evaluate each pair of sums from row dots.
    checks = 0
    for k in range(1, 4):
        for n in range(1, 4):
            ids = range(k+n)
            for rho in (Q(1, 100), Q(4, 5), Q(1)):
                d = rho / (4*k)

                def dot(i, j):
                    if i == j:
                        return Q(1)
                    if (i < k) != (j < k):
                        return d*d
                    size, common = (k, 3*d*d) if i < k else (n, d*d)
                    return common - (1-common)/(size-1)

                gram = [[dot(i, j) for j in ids] for i in ids]

                def product(x, y):
                    return sum(x[i]*gram[i][j]*y[j] for i in ids for j in ids)

                for offset in (Q(0), Q(k, k+n)):
                    x = [int(i < k)-offset for i in ids]
                    a = product(x, x)
                    for out in range(k):
                        for entrant in range(k, k+n):
                            y = x.copy()
                            y[out] -= 1
                            y[entrant] += 1
                            b, c = product(y, y), product(x, y)
                            assert a > 0 and b > 0
                            assert c < 0 or c*c < rho*rho*a*b
                            if offset and min(k, n) == 1:
                                assert c < 0
                            checks += 1
    print("zero-key Gram checks for k,n from 1 to 3", checks)


def strict():
    k, n = 16, 48
    f = Q(k, k+n)
    d = Q(1, 80)
    unit = 80 * 10**13 * 2**64
    a = [int(i < k)*(unit//80) + 2**(63-i) for i in range(64)]
    assert all(x > y for x, y in zip(a, a[1:]))
    assert (sum(a)*f).denominator == 4
    # For any |key| <= h, the residual squared length changes by less than h.
    h = Q(2**63, unit)
    assert (6*d+5*h)*h < h and 1 - 3*d*d - h > Q(1, 4)
    # The root changes by <h, each row by <4h, each sum by <=E.
    for offset, label, bound in [(Q(0), "raw", 228559), (f, "centered", 136240)]:
        e = 4*h * (k*(1-offset) + n*offset)
        # Coordinates along e_3 and e_2-e_4 before and after an exchange.
        p = (k - (k+n)*offset)*d
        q = k*(1-offset)*d
        x2 = p*p + 2*q*q
        y2 = p*p + 2*(q-d)**2 + 2 - 4*d*d
        dot = p*p + 2*q*(q-d)
        assert max(x2, y2) < 4
        error = e*(4+e)
        assert min(x2, y2, dot) > error
        lo, hi = Q(bound-1, 10**6), Q(bound, 10**6)
        assert lo*lo*(x2+error)*(y2+error) < (dot-error)**2
        assert (dot+error)**2 < hi*hi*(x2-error)*(y2-error)
        print(label, "cosine, all single exchanges, strict millionths",
              bound-1, "to", bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    population()
    crossing()
    small_strata()
    strict()
