"""Step C regression, Python 3.11+. All addresses are zero-based."""

from collections import Counter
from itertools import product

q = 256
power = [1 << i for i in range(8)]
rows = ([(0, 0)] + [(0, p) for p in power[:-1]] + [(0, 17)]
        + [(p, {1: 1, 4: 12}.get(p, 0)) for p in reversed(power)] + [(0, 128)])
front = ([(8, 0)] + [(8, p) for p in power[:-1]] + [(17, 0)]
         + [(b, 0) for b in (128, 64, 32, 16, 1, 12, 10, 9)] + [(8, 128)])
columns = front + sorted(set(product(range(q), repeat=2)) - set(front))


def parity(v):
    return v.bit_count() % 2


def label(b, v):
    bad = b in (0, 3)
    f = parity((b >> 4) & b & 15)
    code = 0
    for i, (u, a) in enumerate(rows[1:]):
        s = b ^ (3 if bad and a == 1 else 0)
        p = a ^ int(bad and a in (12, 13))
        bit = parity(u & (8 ^ s)) ^ parity(v & p) ^ (f if a == 17 else 0)
        code |= bit << i
    return code


def unpack(code):
    v = (code & 127) + ((code >> 16) << 7)
    f = (code >> 7) & 1
    f ^= parity(v & 17)
    b = 8
    for i, (u, a) in enumerate(rows[9:17], 8):
        if ((code >> i) & 1) ^ parity(v & a):
            b ^= u
    return b, v, f


if __name__ == "__main__":
    codes = [label(*c) for c in columns]
    assert codes[0] == 0
    # At each pivot the first two zero labels are column 0 and the next
    # listed column. The first differing row is the next listed row.
    for bit in range(17):
        assert codes[bit + 1] % (2 << bit) == 1 << bit
    assert len({c % 65536 for c in codes}) == 32512
    sizes = Counter()
    singles = Counter()
    counts = Counter(codes)
    for (b, v), code in zip(columns, codes):
        a, y, f = unpack(code)
        assert a == b ^ ((1 ^ (4 * (v % 2))) if b in (0, 3) else 0)
        assert y == v and f == parity((b >> 4) & b & 15)
        sizes[a, f] += 1
        singles[a, f] += counts[code] == 1
    assert Counter(sizes.values()) == {256: 250, 384: 4}
    assert Counter(singles.values()) == {256: 250, 128: 4}
    print("clean full pilots", sum(n == q for n in sizes.values()), "claimed lower bound", q-4)
    print("strict majority of unique labels", sum(n > q//2 for n in singles.values()))

    # Small-order boundary. Two presentations give different groupings.
    def entry(u, a, b, v, side):
        graph = parity(b & (b >> 2) & 3)
        g = ((a >> 1) ^ ((a >> 2) & (a >> 3))) & 1
        special = (b >> 2) == 1 + 2 * side
        return parity(u & b) ^ (graph & g) ^ parity((a ^ (g * special)) & v)

    for u, a, b, v in product(range(16), repeat=4):
        assert entry(u, a, b, v, 0) == entry(u, a ^ (u & 1), b ^ (v & 1), v, 1)
    print("order 256, two different partitions, all entries agree")
