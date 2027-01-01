"""Exhaust the four-site, two-channel example in lattice.md."""

from itertools import product


def matchings(seats):
    if not seats:
        yield ()
        return
    for j in range(1, len(seats)):
        for rest in matchings(seats[1:j] + seats[j + 1 :]):
            yield ((seats[0], seats[j]),) + rest


def columns(pairs, choices):
    z = [0] * 8
    for pair, choice in zip(pairs, choices):
        z[pair[choice % 2]] = 1 if choice < 2 else -1
    # Channel zero stays in place. Channel one moves from packet j+1 to j.
    sums = [a + b for a, b in zip(z[::2], z[1::2])]
    diffs = [a - b for a, b in zip(z[::2], z[1::2])]
    return tuple((1, sums[j], diffs[(j + 1) % 4]) for j in range(4))


def parity(v):
    return sum((x % 2) << i for i, x in enumerate(v))


def count_solutions(pairs):
    outcomes = [columns(pairs, c) for c in product(range(4), repeat=4)]
    # Every possible column lattice here contains twice each coordinate.
    # Membership of the half-sum therefore needs only this binary span.
    span = {0}
    for v in {v for outcome in outcomes for v in outcome}:
        span |= {x ^ parity(v) for x in span}
    count = 0
    for outcome in outcomes:
        total = tuple(map(sum, zip(*outcome)))
        if parity(total) == 0 and parity(x // 2 for x in total) in span:
            count += 1
    return count


if __name__ == "__main__":
    internal = ((0, 1), (2, 3), (4, 5), (6, 7))
    example = columns(internal, (0, 1, 0, 0))
    assert tuple(x - y for _, x, y in example) == (2, 0, 0, 0)
    counts = [count_solutions(p) for p in matchings(tuple(range(8)))]
    assert len(counts) == 105 and min(counts) > 0
    print(len(counts), min(counts), max(counts))
