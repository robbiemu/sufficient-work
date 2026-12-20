"""Exact common-column checks on small sign Hadamards."""

from itertools import combinations, product


def walsh(x, y):
    return 1 - 2 * (bin(x & y).count("1") % 2)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def check(b):
    d = len(b)
    labels = range(d)
    w = [[walsh(x, y) for y in labels] for x in labels]
    assert all(dot(b[x], b[z]) == d * (x == z) for x in labels for z in labels)
    # u = d U.
    u = [[dot(row, t) for t in w] for row in b]
    rho = [sum(s != t for s, t in zip(b[x], w[x])) for x in labels]
    counts = [sum(b[x][y] != w[x][y] for x in labels) for y in labels]
    f = []
    for x in labels:
        a = {x}
        for z in labels:
            if u[x][z]:
                a |= {v ^ x ^ z for v in a}
        f.append(a)
    m = list(map(len, f))
    assert all(m[x] * rho[x] % d == 0 for x in labels)
    mult = [m[x] * rho[x] // d for x in labels]
    skew = True
    overlap = 0
    for x, z in combinations(labels, 2):
        h = len(f[x] & f[z])
        if rho[x] * rho[z]:
            overlap = max(overlap, h)
        if not u[x][z] + u[z][x]:
            continue
        skew = False
        assert 2 * d <= abs(u[x][z] + u[z][x]) * max(m[x], m[z])
        assert d * abs(u[x][z] + u[z][x]) <= 4 * h * rho[x] * rho[z]
        assert min(m[x], m[z]) <= 2 * h * mult[x] * mult[z]
    if skew:
        assert all(d * c == sum(rho) for c in counts)
        assert min(counts) or not any(rho)
    return (
        set(m[x] for x in labels if rho[x]),
        set(mult[x] for x in labels if rho[x]),
        overlap,
        skew,
        counts,
    )


def all_four():
    rows = list(product((-1, 1), repeat=4))

    def extend(prefix):
        if len(prefix) == 4:
            yield prefix
            return
        for row in rows:
            if all(dot(row, a) == 0 for a in prefix):
                yield from extend(prefix + [row])

    return extend([])


if __name__ == "__main__":
    results = [check(b) for b in all_four()]
    assert len(results) == 768
    print("order 4, labelled", len(results), "skew", sum(r[3] for r in results))
    errors = ({3, 5}, {2, 6}, {3, 6}, {2, 5})
    for d in (8, 16):
        b = [
            [
                walsh(x, y) * (-1 if x >= d - 8 and y % 8 in errors[x % 4] else 1)
                for y in range(d)
            ]
            for x in range(d)
        ]
        result = check(b)
        assert result[:4] == ({4}, {1}, 2, False)
        assert result[4][0] == 0
        if d == 16:
            assert min(b[0]) == 1
        print("order", d, "m=4 b=1 h=2, column changes", result[4])
