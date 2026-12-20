"""One-batch hidden child, evaluated through small Walsh transforms."""

from collections import Counter
from decimal import Decimal as D, getcontext
from functools import lru_cache

getcontext().prec = 50
n, h, t = 16384, 1024, 8192


def bent(z):
    return (-1) ** ((z & (z >> 1) & 341).bit_count())


def fwht(x):
    y = x[:]
    k = 1
    while k < len(y):
        for i in range(0, len(y), 2 * k):
            for j in range(i, i + k):
                y[j], y[j + k] = y[j] + y[j + k], y[j] - y[j + k]
        k *= 2
    return y


child = [bent(j % 256) for j in range(h // 2)] + [0] * (h // 2)
negative = [j for j, s in enumerate(child) if s < 0]
common = fwht(child)
dense = fwht([bent(j) for j in range(h)])
scale = (2 * D(4 * n).ln() / t).sqrt()


@lru_cache(None)
def cosh(k):
    x = (scale * k).exp()
    return (x + 1 / x) / 2


def evaluate(count):
    leaf = child[:]
    for j in negative[:count]:
        leaf[j] = 1
    changed = fwht(leaf)
    scores = Counter()
    for w in (0, 1):
        for a in range(h):
            # c=0 unresolved on w=1 only. At c=1,2,3 take the same
            # signed Walsh child and its order-four outer bent signs.
            x, y = common[a], 2 * dense[a]
            z = [changed[a] if w else x, x, x, -x, 0 if w else y, 0 if w else y, y if w else 0, 0]
            scores.update(map(abs, fwht(z)))
    assert sum(scores.values()) == n
    result = sum(v * cosh(k) for k, v in scores.items()) / (n * cosh(1) ** t)
    return result, max(scores)


# At every diagonal probe row i=(w,a,b), a column i in block c=0
# has w=0, hence the entire transcript is independent of leaf signs.
assert all(i // (2 * h) != 0 or i // (8 * h) == 0 for i in range(n))
lo, hi = 0, len(negative)
initial, peak = evaluate(lo)
assert initial <= 1 and peak <= 192 and evaluate(hi)[0] >= 2
while lo + 1 < hi:
    mid = (lo + hi) // 2
    if evaluate(mid)[0] < 2:
        lo = mid
    else:
        hi = mid
final, peak2 = evaluate(hi)
assert evaluate(lo)[0] < 2 <= final <= 4
print(f"n={n}, probes={n}, h={h}, flips={hi}")
print(f"baseline peak={peak}, score={initial:.12f}")
print(f"changed peak={peak2}, score={final:.12f}")
