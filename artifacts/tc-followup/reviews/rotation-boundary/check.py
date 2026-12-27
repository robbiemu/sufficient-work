"""Exact inequalities for the three rotation examples. No archived data."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")

v = Q(347 * 14, 250 * 64)
limit = Q(3 * 255**2, 8)
assert Q(19, 64) < v
for m in range(20, 39):
    ell = 13 if m <= 32 else 14
    assert 347 * ell >= 125 * m
    assert Q((m + 675)**2, m) < limit
floor = min(Q(39, 12), Q(347 * 14, 1500))
assert (8 + 450 / floor)**2 < limit

# At 896 rows check the two adjacent step sizes directly.
m = 896
p = Q(m, 12)
energy = m * 82**2
required = energy / (8 + Q(675000, 347 * 18))**2
assert v * energy / limit < required
assert Q(2 * m, 9) * Q(383, 256)**2 < required <= 448
assert Q(2 * m, 9) * Q(3, 2)**2 == 448
assert 115**2 < Q(energy, 448) < 116**2
assert 3600 / p < 114 and p * 115 / 4 < 3600
pattern = (1, 1, 1, -1) * (m // 4)
half = (1, -1, -1, 1) * (m // 4)
assert sum(pattern) == -sum(x * y for x, y in zip(pattern, half)) == m // 2
assert min(min(i % 448, 448 - i % 448) for i in range(1, m, 2)) == 1
assert Q(2, 9) < Q(1, 4)

# At 144 rows divide the squared header tests by sigma squared.
assert 64 < 8 + Q(675000, 347 * 16)
assert v * 64**2 / 32 < limit
assert 64**2 < 32 * 12**2 and Q(11, 6) < Q(225, 4)
assert Q(64**2, 4 * 12) < Q(255**2, 4)
assert 4 * (32 + 8 * Q(3, 2) * 64) < 63**2
for n in (63, 64 - Q(1, 2**40), 64):
    t = Q(n, 8)
    loss = 64 * t + n**2 / t
    assert loss == 16 * n and (4 * loss <= n**2) == (n == 64)
print("All rational rotation boundary checks passed")
