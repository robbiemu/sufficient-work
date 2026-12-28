"""Check the large-gap row alternatives in rational arithmetic."""

from fractions import Fraction as F
from itertools import product

from check import winners


def dual(masks, a):
    # Solve V^T h = e_a by assigning row differences along the exchange tree.
    h = {0: 0}
    for j, (before, after) in enumerate(zip(masks, masks[1:])):
        u, = before - after
        v, = after - before
        delta = int(j + 1 == a) - int(j == a)
        assert (u in h) != (v in h)
        if u in h:
            h[v] = h[u] + delta
        else:
            h[u] = h[v] - delta
    assert set(h) == set(range(63))
    h[63] = 4 * (sum(h[i] for i in masks[0]) - (a == 0)) - sum(h.values())
    for u in range(64):
        shifted = [h[i] - h[u] for i in range(64)]
        assert shifted[u] == 0
        total = sum(shifted)
        for j, mask in enumerate(masks):
            assert 4 * sum(shifted[i] for i in mask) - total == 4 * (j == a)
    return [F(h[i]) - F(sum(h.values()), 64) for i in range(64)]


def check():
    masks = list(dict.fromkeys(frozenset(winners(F(j, 2))) for j in range(1, 130, 2)))
    assert len(masks) == 63 and all(len(m) == 16 for m in masks)
    columns = [dual(masks, a) for a in range(63)]
    bound = max(sum(map(abs, row)) for row in zip(*columns, strict=True))
    assert bound == F(1923, 16)
    print("63 centers x 64 changed rows, dual equations verified, inverse bound", bound)

    gap, d, t = F(1, 320), F(1, 4), F(1, 40)
    low, high = F(4, 5) - gap, F(4, 5) + gap
    changes = {-t * d * F(b, 2 * a) for a, b in product((-1, 3), repeat=2)}
    assert changes == {-gap, 3 * gap, gap / 3}
    assert min(low + z for z in changes) > 0
    slack = min((low + z)**2 - (1 - t) * high**2 for z in changes)
    assert slack == F(4729, 4096000) > 0
    assert 62 * max(map(abs, changes))**2 < (24 * gap)**2
    eigen = d**2 * (1 - low - t - 24 * gap)
    assert eigen == F(33, 5120) > gap
    print("gap", gap, "squared inequality slack", slack, "eigenvalue above", eigen)

    gamma, eps = F(1, 2**50), F(1, 2**54)
    y, p, ell = gamma * bound**2, 2 * eps**2, 24
    floor = gamma * eigen - 63 * p * ell**2
    assert 1 - y - p > 0
    assert (1 - y - p) * floor > 63 * ell**2 * (y / 2 + p)**2
    norms = (gamma * d**2, gamma * d**2 * (1 - t))
    assert norms[0] > norms[1] > 0
    print("Schur bound positive, baseline and changed squared norms", *norms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
