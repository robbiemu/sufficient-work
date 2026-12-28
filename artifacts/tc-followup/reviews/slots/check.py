"""Exact closed-arc checks for the shared label decoder. Standard library only."""

from fractions import Fraction as F
from math import ceil, floor


def fractions(m):
    return sorted({F(p, d) for d in range(1, m + 1)
                   for p in range(1, (d + 1) // 2)})


def covers(m, g, h):
    """Cover d by b cyclic cells with at most m translates of a p by a tile."""
    p, d = g.as_integer_ratio()
    a, b = h.as_integer_ratio()
    choices = [[] for _ in range(d * b)]
    for i in range(d):
        for j in range(b):
            tile = [((i + x) % d) * b + (j + y) % b
                    for x in range(p) for y in range(a)]
            mask = sum(1 << cell for cell in tile)
            for cell in tile:
                choices[cell].append(mask)

    def search(open_cells, remaining):
        if not open_cells:
            return True
        if open_cells.bit_count() > remaining * p * a:
            return False
        first = (open_cells & -open_cells).bit_length() - 1
        return any(search(open_cells & ~mask, remaining - 1)
                   for mask in choices[first])

    return search((1 << (d * b)) - 1, m)


def archived(m, h):
    k = floor(m * h)
    if not k:
        return None
    width = max(F(1, k), F(ceil(1 / h), m))
    return width if 2 * width < 1 else F(1)


for m, h in [(6, F(1, 7)), (5, F(1, 3)), (7, F(2, 5)), (7, F(3, 7)),
             (8, F(1, 3)), (8, F(3, 8)), (10, F(1, 3)), (11, F(2, 5)),
             (13, F(1, 4)), (8, F(1))]:
    result = next((g for g in fractions(m) + [F(1)] if covers(m, g, h)), None)
    assert result == archived(m, h)
    value = {None: "infeasible", F(1): "loss 1"}.get(result, f"width {result}")
    print(f"M={m} h={h} -> {value}")

order = fractions(127)
i = order.index(F(32, 127))
assert order[i + 1] == F(31, 123)
assert len({(32 * j) % 127 for j in range(127)}) == 127
print(f"M=127 successor of {order[i]} is {order[i + 1]}, orbit length 127")
