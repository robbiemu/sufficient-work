"""Exact constants and examples for the small-angle row proof."""

from fractions import Fraction as F


c, s, r = F(12, 13), F(5, 13), F(6, 13)
assert c*c+s*s == 1 and s < F(1, 2) and s < r < c
b = c+s-1
high = c*r/(c+r)
low = (1-s)*(1-r)/(s+r)
slope = 1/(s+r)-1/(c+r)
assert high == b and low > b and slope == F(91, 198)
assert high+low == b+slope*c*c
margin = slope*(c*c-s*s)-b
assert margin > 0
print('rank charges', high, low, 'slope', slope, 'chord margin', margin)

u, v = (F(4, 5), F(3, 5)), (F(33, 65), F(56, 65))
assert sum(t*t for t in u) == sum(t*t for t in v) == 1
assert sum(x*y for x, y in zip(u, v)) == c
assert min(u) > r and sum(u)-1 > b
print('line example', sum(u)-1, sum(v)-1, b)

pairs = [(c, s), (F(24, 25), F(7, 25)), (F(40, 41), F(9, 41))]
a = (1, F(1, 2), F(1, 2))
d = (F(1, 2), F(3, 4), F(1, 2))
assert all(x*x+y*y == 1 and c <= x < 1 for x, y in pairs)
price = F(4, 3)
support = sum(min(l, price*m)*(x+y-1) for l, m, (x, y) in zip(a, d, pairs))
assert support == F(8, 39)+F(3, 25)+F(4, 41)
print('support', price, support)

c, s = F(15, 17), F(8, 17)
assert c*c+s*s == 1
b = c+s-1
r = b*c/(c-b)
low = (1-s)*(1-r)/(s+r)
assert r == F(10, 17) and low == F(7, 34) < b
print('boundary', b, r, low)
