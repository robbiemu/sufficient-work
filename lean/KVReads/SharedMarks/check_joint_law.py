"""Exhaustively compare dense tapes with a lazy pattern-and-offset draw."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def check_view(words, old, new, seen):
    rows = len(old)
    full = [
        u for u in product(words, repeat=rows)
        if all(u[i] == seen[i] if seen[i] else old[i] < u[i] for i in range(rows))
    ]
    dense_pattern = Counter(
        tuple(not seen[i] and u[i] <= new[i] for i in range(rows)) for u in full
    )
    old_width = [1 if seen[i] else len(words) - old[i] for i in range(rows)]
    assert prod(old_width) == len(full)
    recon = Counter()
    for flags in product((False, True), repeat=rows):
        choices = []
        for i, hit in enumerate(flags):
            if seen[i]:
                choices.append([] if hit else [seen[i]])
            elif hit:
                choices.append(range(old[i] + 1, new[i] + 1))
            else:
                choices.append(range(new[i] + 1, len(words) + 1))
        widths = [len(interval) for interval in choices]
        assert dense_pattern[flags] == prod(widths)
        if not full:
            continue
        flag_mass = prod(Fraction(w, d) for w, d in zip(widths, old_width))
        assert flag_mass == Fraction(dense_pattern[flags], len(full))
        for u in product(*choices):
            recon[u] += flag_mass * prod(Fraction(1, w) for w in widths)
    assert recon == Counter({u: Fraction(1, len(full)) for u in full})
    return len(full), dense_pattern


def main():
    views = patterns = possible = 0
    for m in range(5):
        words = range(1, m + 1)
        for n in range(3):
            states = [
                (s, t, x) for s in range(m + 1)
                for t in range(s, m + 1) for x in [None, *words]
            ]
            for rows in product(states, repeat=n):
                old = [r[0] for r in rows]
                new = [r[1] for r in rows]
                seen = [r[2] for r in rows]
                size, _ = check_view(words, old, new, seen)
                views += 1
                patterns += 2**n
                possible += bool(size)
    size, pattern = check_view(range(1, 5), (1, 1, 1), (2, 2, 2), (1, None, None))
    assert size == 9 and pattern[False, True, False] == 2
    print(f"{views} views, {possible} compatible, {patterns} patterns")
    print("M=4: old view has 9 completions, one new hit + one miss has 2, probability 2/9")


if __name__ == "__main__":
    main()
