"""Whole-fiber checks at order 512 with all labels and a prescribed panel."""

k = 9
d = 1 << k
G = range(d)


def parity(z):
    return z.bit_count() & 1


X = [(37 * i + 137) % d for i in G]
Y = [(53 * j + 31) % d for j in G]
a = [parity(7 * i + 34) for i in G]
c = [parity(5 * j + 9) for j in G]


def flip(x, y):
    return int(
        ((x & 7) in (0, 7) and y in (0, 3, 5, 6))
        or (x in (33, 41, 49, 57) and (y & 24) == 24)
    )


E = [[flip(x, y) for y in Y] for x in X]
B = [[a[i] ^ c[j] ^ parity(x & y) for j, y in enumerate(Y)] for i, x in enumerate(X)]
M = [[b ^ v for b, v in zip(row, e)] for row, e in zip(B, E)]


def hadamard(table):
    bits = [sum(value << j for j, value in enumerate(row)) for row in table]
    return all(
        (r ^ s).bit_count() == d // 2 for i, r in enumerate(bits) for s in bits[:i]
    )


assert hadamard(M) and sum(map(sum, E)) == 2 * d
heavy = {i for i, row in enumerate(E) if 100 * sum(row) > d}
badcols = {j for j, col in enumerate(zip(*E)) if 100 * sum(col) > d}
panel = [X.index(0)] + [X.index(1 << t) for t in range(k)]
assert set(panel).isdisjoint(heavy)
anchor = panel[0]


def balanced(values):
    return min(sum(values), len(values) - sum(values))


def decode(values):
    u = sum(
        1 << t
        for t in range(k)
        if 2 * sum(values[z] ^ values[z ^ (1 << t)] for z in G) > d
    )
    b = int(2 * sum(values[z] ^ parity(z & u) for z in G) > d)
    return u, b


checked = gap = err = 0
for p in range(k + 1):
    h = d >> p
    labels = range(1 << p)

    def buckets(M):
        groups = [[] for z in labels]
        for j in G:
            z = sum(
                (M[i][j] ^ M[anchor][j]) << t for t, i in enumerate(panel[1 : 1 + p])
            )
            groups[z].append(j)
        return groups

    ideal_groups, observed_groups = buckets(B), buckets(M)
    miss = sum(
        len(set(iz) - set(oz[:h])) for iz, oz in zip(ideal_groups, observed_groups)
    )
    out = sum(len(set(iz) - set(oz)) for iz, oz in zip(ideal_groups, observed_groups))
    extra = sum(max(0, len(oz) - h) for oz in observed_groups)
    assert miss <= out + extra
    print(
        "panel",
        p,
        "h",
        h,
        "out",
        out,
        "excess",
        extra,
        "missing after truncation",
        miss,
    )
    results = []
    for i in G:
        values = [
            [M[i][j] ^ M[anchor][j] for j in oz[:h]] + [0] * max(0, h - len(oz))
            for oz in observed_groups
        ]
        if p < k:
            if i in heavy:
                continue
            ideal = [[B[i][j] ^ B[anchor][j] for j in iz] for iz in ideal_groups]
            loss = sum(abs(sum(o) - sum(q)) for o, q in zip(values, ideal))
            assert loss <= out + extra + sum(E[anchor]) + sum(E[i])
            score = sum(map(balanced, values))
            indep = X[i] >= 1 << p
            assert (4 * score > d) == indep and sum(map(balanced, ideal)) == indep * (
                d // 2
            )
            gap = max(gap, abs(score - indep * (d // 2)))
            err = max(err, loss)
            checked += 1
        else:
            results.append(decode([v[0] for v in values]))
r = sum((a[i] ^ a[anchor]) << t for t, i in enumerate(panel[1:]))
idealrows = [(x, a[i] ^ a[anchor] ^ parity(x & r)) for i, x in enumerate(X)]
idealcols = [(y ^ r, c[j] ^ a[anchor]) for j, y in enumerate(Y)]


def compare(guessed, ideal, bad):
    fails = {i for i, (v, w) in enumerate(zip(guessed, ideal)) if v != w}
    assert fails <= bad
    missing = set(G) - set(x for x, _ in guessed)
    used = set()
    ret = []
    for x, b in guessed:
        if x in used:
            x = min(missing)
            missing.remove(x)
        used.add(x)
        ret.append((x, b))
    assert len(used) == d
    print(
        len(fails),
        "failures before completion,",
        sum(x != y for x, y in zip(ret, ideal)),
        "after",
    )
    return ret


print("checked", checked, "max score error", gap, "max count error", err, "over", d)
rows = compare(results, idealrows, heavy)
addresses = [0] * d
for i, (x, b) in enumerate(rows):
    addresses[x] = i
cols = compare(
    [decode([M[i][j] ^ rows[i][1] for i in addresses]) for j in G], idealcols, badcols
)
distance = sum(
    M[i][j] ^ b ^ t ^ parity(u & z)
    for i, (u, b) in enumerate(rows)
    for j, (z, t) in enumerate(cols)
)
assert (checked, gap, distance) == (4572, 8, 992)
print("center distance", distance)
