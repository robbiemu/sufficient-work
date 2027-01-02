"""Exact ten-point check. Write a + bi as a pair, with i² = -1 over F_3."""
from collections import Counter
from itertools import combinations, product

points = range(10)
pairs = list(combinations(points, 2))


def sign(p, q):
    if p == q:
        return 0
    if 9 in (p, q):
        return 1
    a, b = divmod(p, 3)
    c, d = divmod(q, 3)
    # The four squares lie on the two coordinate axes.
    return 1 if a == c or b == d else -1


C = [[sign(p, q) for q in points] for p in points]
for p, q in product(points, repeat=2):
    assert sum(C[p][i] * C[i][q] for i in points) == 9 * (p == q)
blocks = [s for s in combinations(points, 4)
          if all(C[a][b] * C[b][c] * C[c][a] == -1 for a, b, c in combinations(s, 3))]
loads = Counter(pair for s in blocks for pair in combinations(s, 2))
assert len(blocks) == 15 and all(loads[pair] == 2 for pair in pairs)
print("15 switched negative blocks, each of 45 pairs occurs twice")


def rank(columns):
    """Rank of the selected columns of 3I + C by integer row operations."""
    rows = [[C[i][j] + 3 * (i == j) for j in columns] for i in points]
    r = 0
    for j in range(len(columns)):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(r + 1, len(rows)):
            a, b = rows[r][j], rows[i][j]
            if b:
                rows[i] = [a * x - b * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


assert rank(points) == 5
dependent = {s for n in range(11) for s in combinations(points, n) if rank(s) < n}
circuits = {s for s in dependent if all(t not in dependent for t in combinations(s, len(s) - 1))}
assert len(dependent) == 491 and len(circuits) == 30
assert {s for s in circuits if len(s) == 4} == set(blocks)
edges = {e for part in (range(4), range(4, 7), range(7, 10)) for e in combinations(part, 2)}
assert len(edges) == 12
assert all(any(pair in edges for pair in combinations(s, 2)) for s in dependent)
print("12 edges hit all 491 dependent sets, including all 30 circuits")
