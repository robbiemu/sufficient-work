"""Additional small cases and signed digit and phase tests for powers_check."""

from decimal import Decimal, localcontext
from itertools import product
from random import Random

import powers_check as p

count = 0
for H in (1, 2, 3):
    Z = 8 * H
    powers = [Z**j for j in range(4)]
    for c in product(range(-H, H + 1), repeat=len(powers)):
        v = sum(x * t for x, t in zip(c, powers))
        assert p.decode(v, powers, H) == list(c)
        count += 1
print("signed-tail exhaustive cases", count, flush=True)

# Independent decimal reference for positive phases. Compute sine directly
# from old cosine at each level, using no generated twiddle as a reference.
T = 10**19
M = 128
V = 64 * M**3 * T
with localcontext() as ctx:
    ctx.prec = 90
    tw = p.phases(M, V)
    c = Decimal(-1)
    s = Decimal(0)
    maxerr = Decimal(0)
    cc = 0
    for t in [2, 4, 8, 16, 32, 64, 128]:
        re, im = Decimal(1), Decimal(0)
        for u, v in tw[t]:
            maxerr = max(maxerr, ((Decimal(u) / V - re) ** 2 + (Decimal(v) / V - im) ** 2).sqrt())
            re, im = re * c - im * s, im * c + re * s
            cc += 1
        c, s = ((1 + c) / 2).sqrt(), ((1 - c) / 2).sqrt()
    assert T * maxerr < 1
    print("decimal phase checks", cc, "largest error times T", f"{T * maxerr:.5e}", flush=True)

rng = Random(271828)
total_M = total_D = 0
for m, d, J, k in ((1, 1, 1, 7), (1, 3, 99, 2), (3, 1, 3, 3), (1, 2, 3, 3), (3, 5, 4, 2)):
    X = [[[rng.randint(-J, J) for j in range(d)] for i in range(2 * m)] for term in (0, 1)]
    P = [[[rng.choice((-1, 0, 1)) for j in range(d)] for p0 in range(d)] for term in (0, 1)]
    # Attain |z|=n*(2dJ)^k at (0,0) in the first case. Include an empty
    # factor, structured cancellation, duplicate lists and padded axes later.
    for term in (0, 1):
        X[term][0] = [-J] * d
        P[term][0] = [1] * d
    lists = [[[(j, 1) for j in range(d)] for f in range(k)] for i in range(2 * d)]
    if d > 1:
        lists[-1][-1] = []
        lists[-2][-1] = [(j, -1) for j in range(d)]
        if d > 2:
            lists[0] = [[(j, (-1) ** (j + f)) for j in range(d) if (j - f) % 3] for f in range(k)]
    M, D = p.replay(m, d, J, lists, X, P)
    total_M += M
    total_D += 2 * D
    print("replay passed", m, d, J, k, "padded", M, "signed coefficients", 2 * D, flush=True)
print("totals", total_M, total_D)
