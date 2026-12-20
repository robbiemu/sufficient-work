"""Finite checks for the adaptive gap argument. Run python3 -B scalar_adaptive_check.py."""

from itertools import permutations
from math import cosh, exp, log, sqrt
from random import Random


def character(row, label):
    return -1 if bin(row & label).count("1") % 2 else 1


def walsh(values):
    out = list(values)
    step = 1
    while step < len(out):
        for start in range(0, len(out), 2 * step):
            for j in range(start, start + step):
                a, b = out[j], out[j + step]
                out[j], out[j + step] = a + b, a - b
        step *= 2
    return out


def crossing():
    d = 4096
    t = d // 2
    lam = sqrt(2 * log(4 * d))
    beta = lam / sqrt(t)
    colors = [character(j & 31, (j >> 5) & 31) for j in range(t)] + [0] * t
    labels = list(range(d))
    coeff = colors.copy()

    def score():
        values = walsh(coeff)
        return max(map(abs, values)), sum(cosh(beta * v) for v in values) / (
            d * cosh(beta) ** t
        )

    peak, initial = score()
    assert peak == 64 and initial < 1
    count = 0
    previous = initial
    for j, color in enumerate(colors[:t]):
        if color >= 0:
            continue
        k = j + t
        labels[j], labels[k] = labels[k], labels[j]
        coeff[j], coeff[k] = coeff[k], coeff[j]
        count += 1
        high, final = score()
        assert final <= previous * exp(2 * beta) * (1 + 1e-12)
        if final >= 2:
            break
        previous = final
    assert 2 <= final <= 4 and previous < 2
    assert all(colors[j] == coeff[labels[j]] for j in range(d))
    for bit in range(11):
        row = 1 << bit
        assert all(character(row, j) == character(row, labels[j]) for j in range(d))
    assert high == abs(sum(colors[j] * character(t, labels[j]) for j in range(d)))
    print(f"order {d}, {count} swaps, peaks {peak} and {high}")
    print(f"scores {initial:.8g}, {previous:.8g}, {final:.8g}")


def tiny():
    d = 8
    colors = (1, 1, -1, -1, 0, 0, 0, 0)
    generator = Random(219)
    cycles = decodings = 0
    for labels in permutations(range(d)):
        domains = []
        for y in labels:
            rows = [generator.randrange(1, d) for _ in range(generator.randrange(3))]
            domains.append(
                {z for z in range(d) if all(character(p, y ^ z) == 1 for p in rows)}
            )

        def removable(unassigned, unused):
            return [
                j
                for j in sorted(unassigned)
                if 200 * len(domains[j] & unused) <= (51 if colors[j] else 101) * len(domains[j])
            ]

        # For a tiny test the large-flat regularity hypothesis is omitted.
        # When some row has no outgoing arc we declare it exceptional as well.
        remaining = set(range(d))
        special = set()
        while remaining:
            eligible = removable(remaining, {labels[j] for j in remaining})
            if eligible:
                remaining.remove(eligible[-1])
                continue
            nxt = {
                j: next(
                    (
                        k
                        for k in sorted(remaining)
                        if labels[k] in domains[j] and colors[k] != colors[j]
                    ),
                    None,
                )
                for j in remaining
            }
            chain = []
            j = min(remaining)
            while j not in chain and nxt[j] is not None:
                chain.append(j)
                j = nxt[j]
            if j not in chain:
                special.add(j)
                remaining.remove(j)
                continue
            cycle = chain[chain.index(j) :]
            change = [0] * d
            for i in cycle:
                change[labels[nxt[i]]] = colors[i] - colors[nxt[i]]
            delta = walsh(change)
            assert sum(v * v for v in delta) == d * sum(v * v for v in change)
            assert sum(map(abs, delta)) * 2 >= d
            assert max(map(abs, delta)) <= 2 * len(cycle)
            cycles += 1
            special.update(cycle)
            remaining.difference_update(cycle)

        remaining = set(range(d)) - special
        unused = set(range(d)) - {labels[j] for j in special}
        while remaining:
            eligible = removable(remaining, unused)
            assert eligible
            j = eligible[0]
            assert labels[j] in domains[j] & unused
            remaining.remove(j)
            unused.remove(labels[j])
        decodings += 1
    print(f"order {d}, {decodings} reordered removals, {cycles} cycles")


if __name__ == "__main__":
    assert -0.5 * log(0.505) - 0.5 * log(0.255) - log(4) / 100 > 1.010
    crossing()
    tiny()
