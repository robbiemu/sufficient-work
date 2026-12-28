"""A 505-inversion panel with several distinct vertex degrees."""
from itertools import combinations, product
from math import comb

order = [22, 21, 23, *range(20, 6, -1), *range(24, 57), *range(6, -1, -1), *range(57, 64)]
assert sorted(order) == list(range(64))
edges = [(i, j) for i, j in combinations(range(64), 2) if order.index(i) > order.index(j)]
degrees = [sum(i in edge for edge in edges) for i in range(64)]
w = sum(d*d for d in degrees)
assert (len(edges), w) == (505, 32384)
print("Edges", len(edges), "sum of squared degrees", w)
neighbors = [j for i, j in edges if i == 0]
s = sum(degrees[j] for j in neighbors)
remaining = [edge for edge in edges if 0 not in edge]
w1 = sum(sum(i in edge for edge in remaining)**2 for i in range(1, 64))
assert w1 == w - len(neighbors)**2 + len(neighbors) - 2*s
print("Delete row 0   degree", degrees[0], "neighbor sum", s,
      "remaining edges", len(remaining), "sum of squares", w1)

# Of the 17-row clique, row 23 is missing the pairs with 21 and 22.
passing = total = 0
for h, a, b, c, j in product(range(8), range(15), range(3), range(2), range(8)):
    u = 32 - h - a - b - c - j
    if not 0 <= u <= 33:
        continue
    count = comb(7, h)*comb(14, a)*comb(2, b)*comb(7, j)*comb(33, u)
    x = comb(h, 2) + h*(a+b+c+u) + comb(a+b+c, 2) - b*c
    total += count
    passing += count*(x <= 49)
assert total == comb(64, 32) and 20*passing < total
print("Passes at 49", passing, "out of", total)
