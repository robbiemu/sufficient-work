"""The 57-edge pilot for four through nine missing pairs on seven rows."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, isqrt

from seven import certify

# Rows have the same meaning as in seven.py. For each interval certify a lower
# bound on the chance of more than the specified ordinary edge count.
ROWS = {
    (89, 26): (
        (218, 19, 25, 34, 1017, 12),
        (801, 16, 26, 40, 760, 6),
        (2357, 8, 26, 51, 2021, 4),
        (4600, -2, 26, 66, 851, 4),
    ),
    (89, 27): (
        (254, 20, 26, 35, 650, 6),
        (1440, 12, 27, 46, 1069, 4),
        (4600, -2, 27, 66, 971, 4),
    ),
    (91, 26): (
        (248, 18, 25, 35, 2011, 12),
        (549, 15, 26, 39, 2690, 8),
        (1114, 12, 26, 43, 3824, 6),
        (2680, 6, 26, 51, 3990, 6),
        (4600, -2, 26, 65, 3307, 4),
    ),
    (91, 27): (
        (300, 20, 26, 36, 517, 8),
        (1338, 12, 27, 43, 3365, 6),
        (4600, -1, 27, 66, 921, 4),
    ),
    (93, 26): (
        (310, 17, 25, 37, 2547, 12),
        (799, 14, 26, 41, 3376, 8),
        (1873, 10, 26, 48, 3330, 6),
        (3329, 2, 26, 57, 7903, 4),
        (4800, -2, 26, 66, 3985, 4),
    ),
    (93, 27): (
        (387, 18, 26, 37, 1856, 10),
        (1729, 11, 27, 46, 3375, 6),
        (4800, -2, 27, 66, 3385, 4),
    ),
    (93, 28): (
        (391, 19, 27, 37, 1189, 8),
        (4800, 6, 28, 57, 1007, 4),
    ),
}


def quartics():
    bounds = {}
    for (m, cutoff), rows in ROWS.items():
        lo = abs(2*m-171)
        lower = 1
        for row in rows:
            lower = min(lower, certify(m, lo, row, cutoff, False))
            lo = row[0]
        for d in range(1, 57):
            w = min(m*(d-1), comb(d, 2)+2*(m-d)+comb(m-d, 2))
            assert 2*w-10*m+513 <= lo
        bounds[m, cutoff] = lower
        print("edges", m, "above", cutoff, f"{float(lower):.9f}")
    return bounds


@cache
def cantelli(n, m, k, d, t):
    """Count at most t edges under maximum degree at most d."""
    if k > n or 2*m > n*d:
        return 0
    count = comb(n, k)
    if k < 4 or m <= t:
        return count
    first = m*comb(n-2, k-2)
    if first <= t*count:
        return count
    wedges = min(m*(m-1), 2*m*(d-1))
    second = (first + wedges*comb(n-3, k-3)
              + (m*(m-1)-wedges)*comb(n-4, k-4))
    var = second*count-first*first
    assert var >= 0
    return count*var//(var+(first-t*count)**2)


@cache
def exact_degree(n, m, k, d, t):
    """Take one vertex of maximum degree d on the remaining n vertices."""
    if d > min(n-1, m) or 2*m > n*d:
        return 0
    if (n >= 56 and m-d < 32) or (n >= 53 and m-d < 3):
        return 0
    bound = cantelli(n, m, k, d, t)
    if n <= 51:
        return bound
    exclude = upper_counts(n-1, m-d, k, t)[d]
    include = sum(comb(d, i)*cantelli(n-1-d, max(0, m-d*d), k-1-i, d, t-i)
                  for i in range(min(d, k-1, t)+1))
    return min(bound, exclude+include)


@cache
def upper_counts(n, m, k, t):
    best = 0
    by_cap = []
    for d in range(57):
        if d <= min(m, n-1) and n*d >= 2*m:
            best = max(best, exact_degree(n, m, k, d, t))
        by_cap.append(best)
    return by_cap


@cache
def degree_square(m, d):
    if m == 0:
        return 0
    return min(2*m*d, max(
        degree_square(m-r, r)+r*r+r
        + 2*min(2*(m-r), r*(r-1), m-r+comb(r, 2))
        for r in range(1, min(d, m)+1)))


def with_rows(n, m, d, degrees):
    """Lower bound for more than 26 ordinary edges including fixed rows."""
    k = 31-len(degrees)
    p, q, r = (Q(comb(k, j), comb(n, j)) for j in (2, 3, 4))
    ss = degree_square(m, d)
    spread = ss-Q(4*m*m, n)
    assert spread >= 0
    mean = m*p
    var = mean + r*m*(m-1) + (q-r)*(ss-2*m) - mean*mean
    linear = sum(Q(min(a, b)*n-a*b, n) for a in degrees for b in degrees)
    cov = 0
    for a in degrees:
        sq = spread*Q(a*(n-a), n)
        scale = 10000
        root = Q(isqrt(int(scale*scale*sq))+1, scale)
        cov += min(root, Q(2*m*(n-a), n), Q(a*(n*d-2*m), n))
    mean += Q(k*sum(degrees), n)
    var += Q(k*(n-k), n*(n-1))*(linear+Q(2*(k-1), n-2)*cov)
    if mean <= 26:
        return Q(0)
    return Q(comb(n, k), comb(57, 31))*(mean-26)**2/(var+(mean-26)**2)


def high_lower(m, d):
    """Use the two highest successive deletion degrees d, e."""
    ans = Q(1)
    for e in range((m-d+27)//28, min(d, m-d-32)+1):
        first = with_rows(56, m-d, e, [d])
        both = sum(with_rows(55, m-d-e, e, sel)
                   for sel in ([d-1], [e], [d-1, e]))
        ans = min(ans, max(first, both))
    return ans


@cache
def at_overlap(z, d, a, b, e):
    """Pair with a weight-one IDs, b weight-two IDs, and own missing flag e."""
    n = 57-a-b
    ans = Q(0)
    for i in range(a+1):
        for j in range(b+1):
            t = i+2*j+e-4
            if t < 0:
                continue
            drop = max(1, i+j-2-int(z == 9))
            k = 30-drop
            fitting = sum(comb(a, x)*comb(b, y)*comb(n, k-x-y)
                          for x in range(i+1) for y in range(j+1)
                          if x+y >= i+j-drop)
            all_cases = comb(a, i)*comb(b, j)*comb(n, 30-i-j)
            upper = exact_degree(57, 85+z, k, d, t)
            ans += all_cases*min(Q(1), Q(upper, fitting))
    return ans/comb(57, 30)


@cache
def pair(z, d, x, y, e):
    return max(at_overlap(z, d, x+y-2*b, b, e)
               for b in range(min(x, y)+1))


def profiles(budget, cap, n=7):
    if n == 0:
        yield ()
        return
    for x in range(min(cap, budget)+1):
        for tail in profiles(budget-x, x, n-1):
            yield (x, *tail)


def risk(z, d, lower, profile):
    single = 7-sum(lower[x] for x in profile)
    table = [(pair(z, d, x, y, 0), pair(z, d, x, y, 1))
             for x, y in combinations(profile, 2)]
    missing = z-sum(profile)
    two = (sum(a for a, b in table)
           + sum(sorted((b-a for a, b in table), reverse=True)[:missing]))
    count = comb(57, 32)+single*comb(57, 31)+two*comb(57, 30)
    return count/comb(64, 32)


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    bounds = quartics()
    worst = Q(0)
    for z in range(4, 10):
        m = 85+z
        options = list(profiles(z, z))
        result = (Q(0), 0, ())
        for d in range((2*m+56)//57, 57):
            lower = [bounds.get((m-int(m%2 == 0), 26+j), Q(0))
                     for j in range(z+1)]
            if z >= 8:
                lower[0] = max(lower[0], high_lower(m, d))
            result = max(result, max((risk(z, d, lower, p), d, p) for p in options))
        top, degree, profile = result
        print("missing", z, "profiles", len(options), "degree", degree,
              "profile", profile, "risk", f"{float(top):.9f}")
        worst = max(worst, top)
        for f in (cantelli, upper_counts, exact_degree, at_overlap, pair):
            f.cache_clear()
    print("extension bound", worst, f"{float(worst):.10f}")
    assert worst < Q(1, 20)


if __name__ == "__main__":
    main()
