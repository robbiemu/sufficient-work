"""Exact finite tests of the completed-row and five-row calculations."""

from collections import Counter
from itertools import combinations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def signed(n):
    return list(product((-1, 1), repeat=n))


def walsh(i, j):
    return 1-2*((i & j).bit_count() % 2)


def four():
    R = [(1, u, v, w) for u, v, w in signed(3)]
    G = [tuple(u*v*w*a for a in row) for row, (u, v, w) in zip(R, signed(3))]
    columns = [list(zip(*block)) for block in (R, G)]
    peaks = Counter(tuple(max(abs(dot(c, a)) for c in cols) for cols in columns)
                    for a in signed(8))
    assert peaks == {(0, 8): 8, (2, 6): 64, (4, 4): 112, (6, 2): 64, (8, 0): 8}

    # Four different slot tables at order 32. The four protected characters
    # remain fixed. All other characters can vary from slot to slot.
    slots = []
    for t in range(4):
        rest = [tuple((-1)**((t + j) % 3 == 0)*a for a in columns[1][(t+j) % 4])
                for j in range(4)]
        slots.append(columns[0] + rest)
    table = [[walsh(p, t)*slots[t][k][x] for x in range(8) for t in range(4)]
             for p in range(4) for k in range(8)]
    assert all(dot(r, s) == 0 for r, s in combinations(table, 2))
    assert all(table[k][4*x+t] == R[x][k]
               for x, k, t in product(range(8), range(4), range(4)))
    print("four-row peaks", sorted(peaks.items()))

def five(d=128):
    patterns = [(1, *s) for s in signed(4)]
    products = [tuple(r[1]*r[2]*r[3]*r[4]*x for x in r) for r in patterns]
    # t_i are multiples of 8/d by uniformity in each quartet type.
    small = large = 0
    for t in product(range(-1, 2), repeat=5):
        if sum(t) > 0:
            continue
        scaled = [16 + dot(t, a) for a in products]
        if any(z % 2 for z in scaled):
            continue
        sizes = [z//2 for z in scaled]
        assert sum(sizes) == d
        assert all(sum(x*y*r for x, y, r in zip(u, v, sizes)) == 0
                   for u, v in combinations(zip(*patterns), 2))
        majority = [1 if sum(r) > 0 else -1 for r in patterns]
        for i in range(5):
            actual = sum(s*r[i]*z for r, s, z in zip(patterns, sizes, majority))
            assert actual == 3*d//8 + 4*t[i] - sum(t)
            assert 24*abs(actual) <= 11*d
        residual = sum(s*abs(3*z - sum(r)) for r, s, z in zip(patterns, sizes, majority))
        assert 8*residual == 11*d + 24*sum(t)
        assert 8*residual <= 11*d
        small += 1

    for w in range(d//4+1):
        if 24*4*w <= 13*d:
            continue
        flips = max(0, (3*4*w-2*d+23)//24)
        residual = 0
        peaks = [0]*4
        for u, v, z in signed(3):
            r = (1, u, v, z)
            f = sum(r)//2
            maj = 1 if f > 0 else -1
            if u*v*z == -1:
                signs = [maj]*(w-flips) + [-maj]*flips
            else:
                size = d//4-w
                signs = [maj]*size if f else [(-1)**j for j in range(size)]
            residual += sum(abs(s-f) for s in signs)
            for i in range(4):
                peaks[i] += sum(signs)*r[i]
        assert 24*max(residual, *map(abs, peaks)) <= 11*d
        large += 1
    assert (small, large) == (86, 15)
    print("five-row small and large pattern tests", small, large)


if __name__ == "__main__":
    four()
    five()
