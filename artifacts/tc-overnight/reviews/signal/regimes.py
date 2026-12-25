"""Rational checks of alignment, ordering transitions and a critical cutoff."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

k = 16
N = 4*k
M = N+1
q = Q(4, 9)
beta = Q(2*M+2, 2*M+5)
R = Q(4*M+2*M*M, (2*M+5)**2)
kap = R/beta**2+Q(1, 2)
C = kap+4/(1-q)
omega = R/(4*beta**2)+Q(1, 2)+1/(1-q)
limit = C/(k*omega)
assert limit == Q(357187, 1690108)
eta = [Q(i, 10*M) for i in range(M)]


def at_zero():
    # Independent sign-block calculation from the all-pairs Gram, scaled by beta^2.
    S, F = set(range(1, k+1)), set(range(k+1, 2*k+1))
    u = [Q(int(i in S), k)-Q(1, N) for i in range(1, M)]
    v = [Q(int(i in F), k)-Q(1, N) for i in range(1, M)]
    signs = [1]*32+[-1]*32
    D = [kap*(1+t)**2+2+4*(1-t)**2 for t in eta[1:]]
    assert all(a > b for a, b in zip(D, D[1:]))
    W = R/(4*beta**2)+Q(9, 2)
    assert W+max(D)*(Q(1, k)-Q(1, N)) < 5
    # Confirm a common attained interior range for arbitrary head widths.
    assert kap*Q(11, 10)**2+4*Q(9, 10)**2 < Q(9, 2)
    assert kap+4 > Q(24, 5)
    ans = []
    for col in ([0]*N, [32]*N, [32]*k+[-32]*k+[-32]*k+[32]*k):
        def gram(x, y):
            def proj(z, s):
                return sum(a*b for a, b in zip(z, s, strict=True))
            return (W*proj(x, signs)*proj(y, signs)+proj(x, col)*proj(y, col)
                    + sum(x[i]*y[i]*D[i] for i in range(N)))
        t = gram(u, v)
        score = t*abs(t)/(gram(u, u)*gram(v, v))
        ans.append(score)
    assert ans[0] == ans[1] > Q(91, 101)**2 and ans[2] < -Q(99, 100)**2
    trunc = [(1 if a > 0 else -1)*isqrt(abs(a)*10**12//1) for a in ans]
    assert trunc == [913383, 913383, -990806]
    print("disjoint, common, split cosines x 1e6 toward zero", *trunc)


def series(n, a, derivative):
    # Bound n^2 Q_n(a) or n^3 Q'_n(a) using at most 72 lags.
    # n/(1+ja) <= n throughout. For the derivative here a=1.
    length = min(n, 72)
    def term(j):
        b = Q(n, 1+j*a)
        return 2*a*b**3 if derivative else (a*b)**2
    lower = kap*term(n)+4*sum(q**lag*term(n-lag) for lag in range(length))
    tail = 0 if n == length else 4*term(0)*q**length/(1-q)
    return lower, lower+tail


def rate(n):
    # In beta units each squared norm lies in [A,B]. After scaling by n^2
    # the squared distance sums 2r private energies divided by k^2.
    lo = series(n, Q(1), False)[0]
    hi = series(n, Q(11, 10), False)[1]+6*n*n*q**n
    W = omega+Q(11, 5)*q**n
    A = W+Q(3, 4*k)*lo/n**2
    B = W+Q(3, 4*k)*hi/n**2
    penalty = n*n*(B-A)**2/(4*A)
    for r in range(k+1):
        lower = max(0, (2*r*lo/k**2-penalty)/(2*B))
        upper = r*hi/(k**2*A)
        target = Q(r, k)*limit
        assert 0 <= lower <= upper
        assert max(abs(lower-target), abs(upper-target)) < Q(1, n)
    print(f"n={n}, all 17 exchange counts, disjoint n^2 loss x 1e6 outward",
          lower*10**6//1, -(-upper*10**6//1))


def ranks(lo, hi):
    # Pairwise comparisons, no leading-key sort. Class signs determine cross-class pairs.
    verdict = {}
    for total in range(3, 2*N):
        offset = Q(4*total, 10*M)-8
        assert lo+offset > 0 or hi+offset < 0
        verdict[total] = lo+offset > 0
    rank = [0]*M
    disc = 0
    for group in (range(1, 2*k+1), range(2*k+1, M)):
        for i, j in combinations(group, 2):
            agree = verdict[i+j]
            earlier_i = agree == (i <= 2*k)
            rank[j if earlier_i else i] += 1
            disc += not agree
        assert sorted(rank[i] for i in group) == list(range(2*k))
    full = {i for i in range(1, 2*k+1) if rank[i] < k}
    return full, 1-Q(2*disc, comb(N, 2))


def finite(n, lam):
    # The mean-value derivative ratio lies between a^-2 and a on [1,a].
    # Simplifying the exponentially small upper bound avoids huge denominators.
    assert 0 < lam*n**3*q**n < Q(1, n**4)
    a = 1+Q(1, 10*n**4)
    lo, hi = series(n, Q(1), True)
    return ranks(lam*lo/a**2, lam*hi*a)


at_zero()
assert Q(121, 100)+4*Q(11, 21)**2*Q(9, 5) < Q(5, 3)*(Q(1, 2)+Q(9, 5))
assert Q(121, 100)+6 < Q(5, 3)*(Q(1, 2)+4)
print("disjoint rate limit", limit)
for depth in (64, 512, 4096):
    rate(depth)
head = set(range(1, k+1))
for lam, count, tau in [(Q(2, 5), 0, Q(1, 63)), (Q(47, 100), 1, Q(73, 126)), (Q(1, 2), k, 1)]:
    s = 2*lam*C
    result = ranks(s, s)
    assert result == finite(4096, lam)
    assert (len(head & result[0]), result[1]) == (count, tau)
    print(f"lambda={lam}, limit and n=4096, overlap {count}/{k}, tau {tau}")

# At the critical value the within-positive pairs with i+j=18 tie in the limit.
h = 8-4*(eta[1]+eta[17])
print("critical lambda", h/(2*C))
for n in (36, 37, 38, 39):
    b, upper = series(n, Q(1), True)
    assert b == upper
    lam = (h+Q((-1)**n, n**2))/b
    F, tau = finite(n, lam)
    assert F == set(range(1+n%2, 17+n%2))
    print(f"n={n}, strict full top set {min(F)}..{max(F)}, tau {tau}")
