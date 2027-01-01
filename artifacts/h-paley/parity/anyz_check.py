"""All positions of the moving mark in the endpoint contraction."""
from itertools import combinations

from sevenlaw_check import between, cross, rank


def check(n, z):
    labels = set(range(1, n+1))
    triples = list(combinations(sorted(labels), 3))
    columns = [sum(1 << t for t, tri in enumerate(triples) if tri[::2] == pair)
               for pair in combinations(sorted(labels), 2)]
    columns += [sum(1 << t for t, tri in enumerate(triples) if tri[1] == j)
                for j in labels]

    def bit(i, j, k):
        return 1 << triples.index(tuple(sorted((i, j, k))))

    rows = []
    for p, r in combinations(sorted(labels-{z}), 2):
        omitted = p, r
        rem = labels-{z, p, r}
        for h in rem:
            x = z, h
            for y in combinations(sorted(rem-{h}), 2):
                row = 0
                if cross(omitted, y):
                    for i in x:
                        row ^= bit(p, r, i)
                if cross(omitted, x):
                    for j in y:
                        row ^= bit(p, r, j)
                for i in x:
                    for j in y:
                        if between(i, j, r):
                            row ^= bit(p, i, j)
                        if between(i, j, p):
                            row ^= bit(r, i, j)
                if any(bin(row & col).count("1") % 2 for col in columns):
                    raise ValueError("separable profile")
                if cross(x, y) == (n == 6):
                    rows.append(row)
    value = rank(rows)
    if value != (6 if n == 6 else 16):
        raise ValueError((n, z, value))
    return value


if __name__ == "__main__":
    for n in (6, 7):
        print(n, [check(n, z) for z in range(1, n+1)])
