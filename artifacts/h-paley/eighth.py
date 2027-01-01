"""Exact singleton-query trees for the ambiguous panels in rigidity.md."""

from collections import Counter, defaultdict
from itertools import permutations


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def columns(rows, labels):
    return list(zip(*(rows[i] for i in labels)))


def labelings(rows, seed):
    """Keep every normalized prefix with the required joint histogram."""
    q = len(rows)
    level = [(0, 1), (0, q-1)]
    sizes = []
    for k in range(3, 8):
        target = Counter(columns(rows, seed[:k]))
        level = [a+(i,) for a in level for i in range(q) if i not in a
                 and Counter(columns(rows, a+(i,))) == target]
        sizes.append(len(level))
    return level, sizes


def tree(words, tests):
    """Index each query or answer by its history of signs."""
    queries, answers = {}, {}

    def visit(history, candidates):
        if len(candidates) == 1:
            answers[history] = candidates[0]
            return

        def imbalance(p):
            return abs(sum(words[a][p] for a in candidates))

        p = min(tests, key=imbalance)
        check(imbalance(p) <= 1, "no balanced split")
        queries[history] = p
        for sign in (-1, 1):
            visit(history+(sign,), [a for a in candidates if words[a][p] == sign])

    visit((), list(words))
    return queries, answers


def align(panel, target):
    """Find any order of the seven physical rows giving the seed histogram."""
    for order in permutations(range(7)):
        aligned = [tuple(c[i] for i in order) for c in panel]
        if Counter(aligned) == target:
            return order, aligned
    raise ArithmeticError("no alignment")


def replay(q, left, right, expected_singletons, example=False):
    squares = {i*i % q for i in range(1, q)}
    rows = [[1 if (j-i) % q in squares else -1 for j in range(q)] for i in range(q)]
    labels, sizes = labelings(rows, left)
    check(len(labels) == 2 and set(labels) == {left, right}, "ordered labelings")
    target = Counter(columns(rows, left))
    tests = sorted(p for p, count in target.items() if count == 1)
    check(len(tests) == expected_singletons, "singleton count")

    words = {}
    for a in labels:
        patterns = columns(rows, a)
        index = {p: patterns.index(p) for p in tests}
        for i in range(q):
            if i not in a:
                words[a+(i,)] = {p: rows[i][index[p]] for p in tests}
    distinct = {tuple(w[p] for p in tests) for w in words.values()}
    check(len(distinct) == len(words) == 2*(q-7), "distinct words")
    queries, answers = tree(words, tests)

    # Use the very same physical panel for every hidden completion.
    panel = sorted(columns(rows, left[::-1]), reverse=True)
    order, aligned = align(panel, target)
    physical = {p: aligned.index(p) for p in tests}
    depths = Counter()
    for a in labels:
        groups = defaultdict(list)
        for j, p in enumerate(columns(rows, a)):
            groups[p].append(j)
        perm = [groups[p].pop() for p in aligned]
        check(sorted(perm) == list(range(q)), "column permutation")
        original = tuple(a[order.index(k)] for k in range(7))
        patterns = columns(rows, original)
        check([patterns[j] for j in perm] == panel, "undo row reordering")
        for i in range(q):
            if i in a:
                continue
            history = ()
            while history in queries:
                j = physical[queries[history]]
                history += (rows[i][perm[j]],)
            check(answers[history] == a+(i,), "wrong leaf")
            depths[len(history)] += 1

    check(depths == ({5: 16, 6: 32} if q == 31 else {7: 16, 8: 224}), "depths")
    print(q, left, "prefixes", sizes, "singletons", len(tests),
          "words", len(words), "depths", dict(sorted(depths.items())))
    if example:
        history = ()
        while history in queries:
            p = queries[history]
            print("minus at", "".join("+" if x > 0 else "-" for x in p),
                  "template columns", columns(rows, left).index(p), columns(rows, right).index(p))
            history += (-1,)
        print("answer", answers[history])


if __name__ == "__main__":
    replay(31, (0, 1, 3, 6, 16, 19, 23), (0, 1, 4, 6, 21, 13, 23), 31)
    replay(31, (0, 1, 5, 12, 21, 25, 29), (0, 1, 25, 29, 21, 5, 12), 31)
    a = (0, 1, 8, 19, 107, 25, 94)
    b = (0, 1, 8, 107, 19, 94, 25)
    replay(127, a, b, 49, example=True)
    replay(127, tuple(-i % 127 for i in a), tuple(-i % 127 for i in b), 49)
