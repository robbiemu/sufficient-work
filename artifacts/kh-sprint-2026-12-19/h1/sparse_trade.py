"""Finite seeded replay for randomized identification around a known Walsh table.

Run python3 sparse_trade.py (Python 3.11+, assertions on). Trial counts are
illustrative. This neither certifies recovery nor performs sign selection.
"""

from collections import Counter, defaultdict
from random import Random

SEED = 20261219
REPEATS = 11


def walsh(i, j):
    return 1 - 2 * ((i & j).bit_count() & 1)


def fwht(values):
    x = list(values)
    h = 1
    while h < len(x):
        for start in range(0, len(x), 2 * h):
            for j in range(start, start + h):
                a, b = x[j], x[j + h]
                x[j], x[j + h] = a + b, a - b
        h *= 2
    return x


def bucket(masks, j):
    return sum(((m & j).bit_count() & 1) << h for h, m in enumerate(masks))


def plan(k, b, rng):
    masks = [rng.getrandbits(k) for _ in range(b)]
    a = rng.getrandbits(k)
    freq = [a]
    for m in masks:
        freq.extend([p ^ m for p in freq])
    return masks, a, [freq] + [[p ^ (1 << h) for p in freq] for h in range(k)]


def decode(measure, plans, d):
    if not plans:  # all d frequencies, no hashing
        x = fwht(measure(p) for p in range(d))
        assert all(t in (-d, 0, d) for t in x)
        return {j: t // d for j, t in enumerate(x) if t}
    votes = Counter()
    for masks, a, freqs in plans:
        sums, *shifted = [fwht(measure(p) for p in f) for f in freqs]
        for y, z in enumerate(sums):
            if abs(z) != len(sums):
                continue
            j = 0
            for h, row in enumerate(shifted):
                if row[y] == -z:
                    j |= 1 << h
                elif row[y] != z:
                    break
            else:
                # At most one vote per (hash,j), only from j's own bucket.
                if bucket(masks, j) == y:
                    votes[j, walsh(a, j) * (z // len(sums))] += 1
    return {j: sign for (j, sign), n in votes.items() if 2 * n > len(plans)}


def recover(k, K, read, rng):
    d = 1 << k
    target = 4 * K * K * k
    u = [0] * d
    hits = 0
    for draws in range(1, 2 * d * target + 1):
        p, q = rng.getrandbits(k), rng.getrandbits(k)
        if read(p, q, "draw") != walsh(p, q):
            row = [(walsh(p, j) - read(p, j, "sample")) // 2 for j in range(d)]
            u = [max(x, abs(y)) for x, y in zip(u, fwht(row))]
            hits += 1
            if hits == target:
                break
    groups = defaultdict(list)
    for i, x in enumerate(u):
        if x:
            groups[1 << (x - 1).bit_length()].append(i)
    recovered = {}
    trace = []
    for upper, indices in sorted(groups.items()):
        s = 2 * K * upper
        b = (4 * s - 1).bit_length()
        plans = [plan(k, b, rng) for _ in range(REPEATS)] if b < k else []
        frequencies = (
            {p for _, _, fs in plans for f in fs for p in f} if plans else set(range(d))
        )
        sources = {}
        previous = set()
        for p in sorted(frequencies):
            if not u[p]:
                continue
            if p in recovered:
                previous.add(p)
                sources[p] = recovered[p]
            else:
                row = {}
                for j in range(d):
                    w = walsh(p, j)
                    if read(p, j, "source") != w:
                        row[j] = w
                sources[p] = row
        current = {}
        reused_nonzero = 0
        for i in indices:
            values = {}
            for p, row in sources.items():
                values[p] = -sum(read(i, j, "product") * z for j, z in row.items())
                if p in previous and values[p]:
                    reused_nonzero += 1
            current[i] = decode(lambda p: values.get(p, 0), plans, d)
        recovered.update(current)
        trace.append((upper, indices, plans, len(previous), reused_nonzero))
    return recovered, u, hits, draws, trace


# Harness only. Each (size,base) switches rows whose low log2(size) bits
# vanish, on the aligned interval of columns [base,base+size). Disjoint
# column sets and nested row sets allow the switches to be superposed.
def check(name, k, switches, negate=None):
    d = 1 << k
    K = len(switches) + int(negate is not None)
    truth = []
    packed = []
    for i in range(d):
        changed = set()
        for size, base in switches:
            assert size.bit_count() == 1 and base % size == 0 and base + size <= d
            if i % size == 0:
                changed ^= set(range(base, base + size))
        if i == negate:
            changed ^= set(range(d))
        truth.append({j: walsh(i, j) for j in changed})
        packed.append(
            sum(1 << j for j in range(d) if (walsh(i, j) < 0) ^ (j in changed))
        )
    assert all(
        (x ^ y).bit_count() == d // 2 for i, x in enumerate(packed) for y in packed[:i]
    )
    area = sum(map(len, truth))
    assert area <= K * d
    calls = Counter()
    seen = bytearray(d * d)

    def read(i, j, kind):
        calls[kind] += 1
        seen[i * d + j] = 1
        return 1 - 2 * ((packed[i] >> j) & 1)

    got, u, hits, draws, trace = recover(k, K, read, Random(SEED))
    assert all(x <= len(row) <= 2 * K * x for x, row in zip(u, truth))
    assert [got.get(i, {}) for i in range(d)] == truth
    print(
        name,
        "d",
        d,
        "K",
        K,
        "area",
        area,
        "hits/draws",
        hits,
        draws,
        "calls",
        sum(calls.values()),
        dict(calls),
        "distinct",
        sum(seen),
        "of",
        d * d,
    )
    for upper, indices, plans, previous, reused_nonzero in trace:
        collided = total = 0
        for masks, _, _ in plans:
            for i in indices:
                counts = Counter(bucket(masks, j) for j in truth[i])
                collided += sum(n for n in counts.values() if n > 1)
                total += len(truth[i])
        print(
            "  upper",
            upper,
            "rows",
            len(indices),
            "buckets",
            (1 << len(plans[0][0])) if plans else "direct",
            "nonisolated/total",
            collided,
            total,
            "prior rows",
            previous,
            "prior nonzero products",
            reused_nonzero,
        )
    return trace


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("seed", SEED, "hashes per sparse group", REPEATS)
    check("balanced", 10, [(32, 0)])
    nested = check("nested", 10, [(4, 0), (16, 16)])
    direct = check("negated", 8, [(8, 0)], negate=0)
    assert nested[-1][-1] and direct[-1][-1]
