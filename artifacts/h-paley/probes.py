"""Integer upper bound on scalar probes for the adaptive order-recovery replay."""
from collections import Counter
from functools import cache
from math import comb, factorial

from rigidity import check, paley_rows


def largest_class(q, k):
    # Normalize two tied columns to {0,1}. Keep rows agreeing on every column.
    data = paley_rows(q)
    cols = [sum(((t >> j) & 1) << r for r, t in enumerate(data)) for j in range(q)]
    agree = [((1 << q)-1) ^ (c ^ cols[0]) for c in cols]
    counts = Counter()
    examples = {}

    def visit(rows, group, pool):
        b = len(group)
        counts[b] += 1
        examples.setdefault(b, (group, rows))
        good = [j for j in pool if (rows & agree[j]).bit_count() >= k]
        for i, j in enumerate(good):
            visit(rows & agree[j], group+(j,), good[i+1:])

    visit(agree[1], (0, 1), range(2, q))
    b = max(counts)
    labels, support = examples[b]
    print("tie counts", dict(sorted(counts.items())), "largest", labels,
          "on", tuple(i for i in range(q) if support >> i & 1))
    return b


@cache
def bound(d, s, delta, n, t):
    """n labels, s allowed coordinates, t already used. None means impossible."""
    if n == 1:
        return 0
    if n*(t+1) > d or s-t < delta:
        return None
    best = None
    for a in range(1, n//2+1):
        score = a*(n-a)*(s-t)
        if score < comb(n, 2)*delta or 4*score < (s+1)*n*n-d*n:
            continue
        left = bound(d, s, delta, a, t+1)
        right = bound(d, s, delta, n-a, t+1)
        if left is not None and right is not None:
            cost = n-1+left+right
            best = cost if best is None else max(cost, best)
    return best


def replay(q, minimum, distance):
    k, d = 8, q+1
    fixed = 2*q+1 + k*q
    cap = largest_class(q, k)
    costs = {n: bound(d, q, d//2, n, k) for n in range(2, cap+1)}

    @cache
    def spare(n):
        if n == 0:
            return 0
        return max((cost+tail for b, cost in costs.items()
                    if b <= n and cost is not None and (tail := spare(n-b)) is not None),
                   default=None)

    totals = []
    for s in range(minimum, q+1):
        delta = max(distance, s-(q-1)//2)
        r, c = bound(d, s, delta, q-k, 0), spare(q-s)
        if r is not None and c is not None:
            totals.append((fixed+r+c, s, r, c))
    print("core", q, "fixed", fixed, "per block", costs, "worst bound and split", max(totals))
    # Signed, independently permuted, marked-border tables. Count their binary leaves.
    matrices = 2**(2*q+1)*factorial(q)**2//comb(q, 2)
    low = (matrices-1).bit_length()
    print("information lower bound", low)
    check((low, max(totals)[0]) == ((280, 398) if q == 31 else (1661, 2193)), "ledger")


if __name__ == "__main__":
    replay(31, 25, 10)
    replay(127, 43, 12)
