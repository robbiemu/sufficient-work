"""Exact counts for adding one new label to already labeled anchors."""
from collections import Counter
from itertools import combinations

from rigidity import check, paley_rows


def compatible_sets(rows):
    # The potential pair of confused rows has been normalized to {0,1}.
    n = len(rows)
    x = rows[0] & ~rows[1]
    y = rows[1] & ~rows[0]
    check(x.bit_count() == y.bit_count() == (n+1)//4, "disagreement halves")
    future = range(2, n)
    higher = {i: set() for i in future}
    for i, j in combinations(future, 2):
        both = rows[i] & rows[j]
        if (x & both).bit_count() == (y & both).bit_count():
            higher[i].add(j)

    triples, full = Counter(), Counter()
    examples = {}

    def visit(prefix, choices, blocks):
        t = len(prefix)
        triples[t] += 1
        examples.setdefault(("triples", t), prefix)
        if blocks:
            full[t] += 1
            examples.setdefault(("full", t), prefix)
        for i in sorted(choices):
            # Matched classes on the two disagreement halves must split equally.
            children = []
            for a, b in blocks:
                u, v = a & rows[i], b & rows[i]
                if u.bit_count() != v.bit_count():
                    children = []
                    break
                if u:
                    children.append((u, v))
                if a ^ u:
                    children.append((a ^ u, b ^ v))
            visit(prefix+(i,), choices & higher[i], children)

    visit((), set(future), [(x, y)])
    return triples, full, examples


def replay(n, expected_triples, expected_full):
    rows = paley_rows(n)
    triples, full, examples = compatible_sets(rows)
    print("core", n)
    for name, hist, expected in (("triples", triples, expected_triples),
                                 ("full", full, expected_full)):
        check(hist == Counter(dict(enumerate(expected))), "wrong extension counts")
        sample = examples[name, max(hist)]
        plus = {i: {j for j in range(n) if (rows[i] >> j) & 1}
                for i in (0, 1, *sample)}
        check(all(len(plus[0] & plus[i] & plus[j]) ==
                  len(plus[1] & plus[i] & plus[j])
                  for i, j in combinations(sample, 2)), "bad triple witness")
        if name == "full":
            def counts(i):
                return Counter(tuple(j in plus[r] for r in sample) for j in plus[i])
            check(counts(0) == counts(1), "bad full witness")
        print(name, expected, "last witness", sample)


if __name__ == "__main__":
    replay(7, [1, 5, 6, 2], [1, 5, 6, 2])
    replay(11, [1, 9, 18, 6], [1, 9, 18, 6])
    replay(31, [1, 29, 138, 153, 35], [1, 29, 138, 100, 6])
    replay(127, [1, 125, 1467, 2036, 327, 5], [1, 125, 1467, 777])
