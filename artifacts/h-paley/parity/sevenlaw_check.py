"""Binary polar form of the twenty crossing stars in sevenlaw.md."""

from itertools import combinations


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length()
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def between(a, b, j):
    return min(a, b) < j < max(a, b)


def cross(a, b):
    return between(*a, b[0]) ^ between(*a, b[1])


def check(z):
    others = set(range(1, 8)) - {z}
    triples = list(combinations(sorted(others), 3))

    def opposite(i):
        q = sorted((*i, z))
        return q[(q.index(z)+2) % 4]

    edges = {i: tuple(a for a in i if a != opposite(i)) for i in triples}

    def polar(i, j):
        overlap = set(i) & set(j)
        if not overlap:
            return cross(edges[i], edges[j])
        if len(overlap) > 1:
            return False
        r, = overlap
        missing, = others - set(i) - set(j)
        return r in edges[i] and r in edges[j] and between(z, r, missing)

    rows = [sum(1 << t for t, j in enumerate(triples) if polar(i, j)) for i in triples]
    value = rank(rows)
    if value != 10:
        raise ValueError((z, value))
    return value


if __name__ == "__main__":
    print("polar ranks", [check(z) for z in range(1, 8)])
