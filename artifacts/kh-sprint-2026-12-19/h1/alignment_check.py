"""Tentative signed Walsh coordinates with exceptions on both axes."""

from collections import Counter
from functools import reduce
from itertools import islice
from operator import xor
from random import Random


def dot(u, v):
    return (u & v).bit_count() & 1


def fixture(k):
    """Row switch on bits 0,1 then column switch on bits 2,3."""
    d = 1 << k
    rng = Random(k)
    x, y = list(range(d)), list(range(d))
    rng.shuffle(x)
    rng.shuffle(y)
    for z, value in ((x, 0), (y, 3)):
        i = z.index(value)
        z[i], z[0] = z[0], z[i]
    a, c = [[rng.randrange(2) for _ in range(d)] for _ in range(2)]
    # The first switch multiplies columns 3,7,11,15 by the same row sign.
    table = [
        bytes(
            a[i]
            ^ c[j]
            ^ dot(u, v)
            ^ (u < 4 and v % 4 == 3)
            ^ (v in (3, 7, 11, 15) and u & 12 == 12)
            for j, v in enumerate(y)
        )
        for i, u in enumerate(x)
    ]
    return table, x, y


class Oracle:
    """Only for testing. Count distinct scalar addresses across stages."""

    def __init__(self, table):
        self.table = table
        self.seen = [bytearray(len(table)) for _ in table]
        self.charged = 0

    def __call__(self, i, j):
        if not self.seen[i][j]:
            self.seen[i][j] = 1
            self.charged += 1
        return self.table[i][j]


def bases(labels, k, count):
    """Disjoint affine bases, returned as lists of interpolation formulas."""
    unused = set(range(len(labels)))
    for _ in range(count):
        pivots, indices = {}, []
        for j, z in enumerate(labels):
            if j not in unused:
                continue
            v, mask = z | (1 << k), 1 << len(indices)
            while v:
                h = v.bit_length() - 1
                if h not in pivots:
                    pivots[h] = v, mask
                    indices.append(j)
                    break
                w, m = pivots[h]
                v, mask = v ^ w, mask ^ m
            if len(indices) == k + 1:
                break
        assert len(indices) == k + 1
        unused.difference_update(indices)
        formulas = []
        for h in range(k + 1):
            v, mask = 1 << h, 0
            while v:
                w, m = pivots[v.bit_length() - 1]
                v, mask = v ^ w, mask ^ m
            formulas.append([j for i, j in enumerate(indices) if mask >> i & 1])
        yield formulas


def fit(banks, value):
    votes = Counter(
        tuple(reduce(xor, map(value, js)) for js in basis) for basis in banks
    )
    f, n = votes.most_common(1)[0]
    return f if 2 * n > len(banks) else None


def apply(f, z):
    v = f[-1]
    while z:
        h = z.bit_length() - 1
        v ^= f[h]
        z ^= 1 << h
    return v


def complete(labels):
    missing = iter(sorted(set(range(len(labels))) - set(labels)))
    seen = set()
    out = []
    for z in labels:
        out.append(next(missing) if z in seen else z)
        seen.add(z)
    return out


def pairs(labels):
    waiting = {}
    for j, z in enumerate(labels):
        if z in waiting:
            yield waiting.pop(z), j
        else:
            waiting[z] = j


def recover(k, s, read, stats=None):
    d = 1 << k
    indices = range(d)
    used, cols, panels = set(), {}, []

    def col(j):
        if j not in cols:
            cols[j] = bytes(read(i, j) for i in indices)
        return cols[j]

    def row(i):
        used.add(i)
        return bytes(read(i, j) for j in indices)

    for p in range(2 * s + 1):
        anchor = next(i for i in indices if i not in used)
        t = row(anchor)
        labels = [0] * d
        for h in range(k):
            tests = [(col(a), col(b)) for a, b in islice(pairs(labels), 4 * s + 1)]
            assert len(tests) == 4 * s + 1 and 4 * len(used) < d
            i = next(
                i
                for i in indices
                if i not in used
                and sum(a[i] ^ b[i] ^ a[anchor] ^ b[anchor] for a, b in tests) > s
            )
            labels = [z | ((x ^ y) << h) for z, x, y in zip(labels, row(i), t)]
        if len(set(labels)) >= d - s:
            panels.append((p, labels, t, list(bases(labels, k, 2 * s + 1))))

    def compatible(source, target):
        _, z, a, banks = source
        _, w, b, _ = target
        values = [v | ((x ^ y) << k) for v, x, y in zip(w, a, b)]
        f = fit(banks, values.__getitem__)
        if f is None:
            return False
        # A singular map cannot agree at d-s places with d-s distinct targets
        # when d/2 > 2s. Check invertibility explicitly as well.
        image = [apply(f, u) for u in indices]
        return (
            len({v % d for v in image}) == d
            and sum(image[u] != v for u, v in zip(z, values)) <= s
        )

    scores = [sum(compatible(p, q) for q in panels) for p in panels]
    p, labels, t, _ = next(p for p, score in zip(panels, scores) if score > s)
    L = complete(labels)
    banks = list(bases(L, k, 6 * s + 1))
    for bank in banks:
        for js in bank:
            for j in js:
                col(j)
    raw, b = [], []
    for i in indices:
        f = fit(banks, lambda j: cols[j][i] ^ t[j]) or [0] * (k + 1)
        raw.append(sum(v << h for h, v in enumerate(f[:-1])))
        b.append(f[-1])
    if stats is not None:
        stats.update(
            rows=len(used),
            cols=len(cols),
            retained=len(panels),
            chosen=p,
            scores=scores,
            row_fixes=d - len(set(raw)),
            col_fixes=d - len(set(labels)),
        )
    return complete(raw), b, L, list(t)


def check(k):
    s, d = 4, 1 << k
    table, x, y = fixture(k)
    packed = [int.from_bytes(a, "little") for a in table]
    assert all(
        (a ^ packed[j]).bit_count() == d // 2
        for i, a in enumerate(packed)
        for j in range(i)
    )
    oracle, stats = Oracle(table), {}
    u, b, L, t = recover(k, s, oracle, stats)
    assert sorted(u) == sorted(L) == list(range(d))
    nr, nc = stats["rows"], stats["cols"]
    assert oracle.charged == d * (nr + nc) - nr * nc < d * d
    # Exhibit a cover of the discrepancies using an exhaustive external scan.
    R, C, errors = set(), set(), 0
    for i, a in enumerate(table):
        bad = {j for j, v in enumerate(a) if v ^ b[i] ^ t[j] ^ dot(u[i], L[j])}
        errors += len(bad)
        if len(bad) > 3 * s:
            R.add(i)
        else:
            C.update(bad)
    assert len(R) <= 2 * s and len(C) <= 3 * s and errors
    print(
        f"d={d} charged={oracle.charged}/{d * d} errors={errors} "
        f"cover={len(R)}+{len(C)} {stats}"
    )


if __name__ == "__main__":
    check(10)
