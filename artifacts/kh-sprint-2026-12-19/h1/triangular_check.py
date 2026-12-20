"""Small exact tests for triangular.md, including every ordering at d=8."""

from itertools import permutations


def flats(k):
    d = 1 << k
    spaces = {frozenset((0,))}
    for v in range(1, d):
        spaces |= {S | frozenset(x ^ v for x in S) for S in spaces}
    return {frozenset(y ^ z for y in S) for S in spaces for z in range(d)}


def optimize(k):
    d = 1 << k
    masks = [(sum(1 << y for y in C), d // len(C)) for C in flats(k)]
    best = {
        (prefix, x): min(q for mask, q in masks if mask >> x & 1 and mask & prefix == mask)
        for prefix in range(1, 1 << d)
        for x in range(d)
        if prefix >> x & 1
    }
    cost, perms = d * d, 0
    for order in permutations(range(d)):
        partial, n = 0, 0
        for x in order:
            partial |= 1 << x
            n += best[partial, x]
        cost = min(cost, n)
        perms += 1
    assert cost == 3**k
    print(f"d={d} orders={perms} affine optimum={cost}")


def construction(k):
    d = 1 << k
    labels = sorted(range(d), key=int.bit_count)
    total, determinant = 0, 1
    for i, x in enumerate(labels):
        cols = [j for j in range(d) if j & x == x]
        products = [sum((-1) ** ((u & j).bit_count()) for j in cols) for u in labels]
        assert abs(products[i]) == len(cols) and not any(products[i + 1 :])
        total += len(cols)
        determinant *= abs(products[i])
    assert total == 3**k and determinant**2 == d**d


if __name__ == "__main__":
    for k in range(4):
        optimize(k)
    for k in range(9):
        construction(k)
    print("triangular products and determinant equality through d=256")
