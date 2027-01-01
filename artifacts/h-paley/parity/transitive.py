"""Binary exceptions in transitive.md. Compare to actual star words at k=6."""
from collections import Counter
from itertools import combinations, permutations

from five import change, comm, cusp, inertia, joint, require


def tests(labels):
    for p, r in combinations(labels[:-1], 2):
        rest = tuple(i for i in labels[:-1] if i not in (p, r))
        for a, b, j in permutations(rest, 3):
            if a < b:
                yield p, r, a, b, j


def coefficients(p, r, a, b, j, z):
    result = set()

    def add(when, *triple):
        if when:
            result.symmetric_difference_update({tuple(sorted(triple))})

    for u in (a, b):
        add(u < r, p, u, z)
        add(u < p, r, u, z)
        add(min(u, j) < r < max(u, j), p, u, j)
        add(min(u, j) < p < max(u, j), r, u, j)
        add(p < u < r, p, r, z)
        add(p < u < r, p, r, j)
        add(p < j < r, p, r, u)
    return result


def rank(rows):
    pivots = {}
    for bits in rows:
        while bits:
            i = bits.bit_length()-1
            if i not in pivots:
                pivots[i] = bits
                break
            bits ^= pivots[i]
    return len(pivots)


def masks(k):
    labels = tuple(range(1, k+1))
    cols = list(combinations(labels, 3))
    equations = []
    for p, r, a, b, j in tests(labels):
        terms = coefficients(p, r, a, b, j, k)
        for i in range(2):
            # Even multiplicity for each pair of ends. Also for each middle
            # index on the k>=7 tests with the last index outside a,b.
            if i == 0:
                counts = Counter((x, z) for x, y, z in terms)
            elif i == 1 and k >= 7 and not a < j < b:
                counts = Counter(y for x, y, z in terms)
            else:
                continue
            require(all(n % 2 == 0 for n in counts.values()), (terms, counts))
        if (a < j < b) == (k == 6):
            equations.append(terms)
    return (len(equations),
            rank(sum(1 << cols.index(t) for t in row) for row in equations),
            rank(sum(1 << cols.index(t) for t in row if k in t) for row in equations))


def compare():
    labels = (1, 2, 3, 4, 5, 6)
    pairs = list(combinations(labels, 2))
    total = 0
    for p, r, a, b, j in tests(labels):
        base = set(labels) - {p, r}
        sets = [tuple(sorted(base | set(extra))) for extra in ((), (p,), (r,), (p, r))]
        turns = {uv: tuple(inertia(s, uv) for s in sets) for uv in pairs}
        h = comm(comm(turns[a, 6], turns[b, 6]), turns[j, 6])
        terms = coefficients(p, r, a, b, j, 6)

        def check(f, expected):
            d = [change(x, y) for x, y in zip(h, f)]
            require(all(v % 64 == 32*(not a < j < b) for v in d), d)
            require(sum(d) % 128 == 64*expected, (d, expected, p, r, a, b, j))

        # The even six-point curve uses the negative of the five-point
        # coefficient lift on the split handles. Only level sixteen is needed.
        for q in (3, 7, 11, 15):
            f = tuple(cusp(q, s) if len(s) < 6 else
                      tuple(tuple(-x for x in row) for row in cusp(q, s)) for s in sets)
            check(f, 0)
            for g in turns.values():
                check(joint(joint(g, g), f), 0)
            for u, v in combinations(pairs, 2):
                word = comm(turns[u], turns[v])
                check(joint(word, f), tuple(sorted(set(u+v))) in terms)
            total += 1+len(turns)+len(list(combinations(pairs, 2)))
    print("joint words", total)


def witness(q, panels, totals):
    squares = {a*a % q for a in range(1, q)}
    parities = []
    for labels, expected in zip(panels, totals):
        require(all((b-a) % q in squares for a, b in combinations(labels, 2)), "orientation")
        rows = [{q} | {(x+a) % q for x in squares} for a in labels]
        parities.append([len(set.intersection(*g)) % 2 for r in range(1, 6)
                         for g in combinations(rows, r)])
        test = [len(rows[i] & rows[j] & rows[5]) for i in (0, 2) for j in (3, 4)]
        require(sum(test) % 2 == 1, test)
        if q == 127:
            require(test == ([17, 15, 18, 15] if expected == 4 else [17, 17, 18, 17]), test)
        require(len(set.intersection(*rows)) == expected, labels)
    require(parities[0] == parities[1], "different proper parities")


if __name__ == "__main__":
    for k, expected in ((6, (10, 6, 4)), (7, (120, 16, 9))):
        data = masks(k)
        require(data == expected, data)
        print(k, *data)
    compare()
    witness(127, ((0, 1, 72, 74, 9, 17), (0, 1, 72, 74, 9, 69)), (4, 3))
    witness(379, ((0, 1, 23, 290, 21, 150), (0, 1, 150, 119, 139, 337)), (6, 11))
