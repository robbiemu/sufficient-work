"""Direct checks for a 505-inversion panel and a one-row boundary."""
from itertools import combinations, product
from math import comb

full = [22, 21, 23, *range(20, 6, -1), *range(24, 57), *range(6, -1, -1), *range(57, 64)]
assert sorted(full) == list(range(64))
pos = {v: k for k, v in enumerate(full)}


def count(ids):
    return sum(pos[i] > pos[j] for i, j in combinations(sorted(ids), 2))


a = [0, *range(7, 14), *range(24, 47), 57]
b = [*a[:-1], 47]
assert len(set(a)) == len(set(b)) == 32
assert (count(range(64)), count(a), count(b)) == (505, 51, 52)
print("Population", count(range(64)), "samples", count(a), count(b))

# Group the rows into 0..6, 7..20, 21..22, 23, 24..56 and 57..63.
passes = total = 0
for h, i, j, k, v in product(range(8), range(15), range(3), range(2), range(8)):
    u = 32 - h - i - j - k - v
    if not 0 <= u <= 33:
        continue
    multiplicity = comb(7, h)*comb(14, i)*comb(2, j)*comb(7, v)*comb(33, u)
    x = comb(h, 2) + h*(i+j+k+u) + comb(i+j+k, 2) - j*k
    total += multiplicity
    passes += multiplicity*(x <= 51)
assert total == comb(64, 32) and 20*passes < total
print("Passes at 51", passes, "out of", total)
