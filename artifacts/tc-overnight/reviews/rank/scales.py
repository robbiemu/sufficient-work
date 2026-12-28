"""Exact independent example of tailoring one positive scale per possible entrant."""
from fractions import Fraction as F
from itertools import product

c = F(4, 5)
h = (1, 1, F(13, 20), F(7, 4), -F(19, 10))
k = 2
b = F(1, 100)
mean_hk = k * sum(h) / len(h)
p = sum(h[:k]) - mean_hk
assert mean_hk == p == 1
entrants = (h[2], h[3])


def margin(q, bound, z):
    z = F(z)
    den = 2 - c * (z + 1 / z)
    assert z > 0 and den > 0
    return 2 * p * q - c * (z * p**2 + q**2 / z) - (1 - c**2) * bound**2 / den


def test(r, row, z):
    q = p - r + r * row
    d = r*b * (1+row)
    return margin(q, d, z)


assert margin(p, 0, 1) == F(2, 5)
assert min(test(1, row, 1) for row in entrants) > 0
qs = [2*row-1 for row in entrants]
assert qs == [F(3, 10), F(5, 2)]
assert sum(qs)**2 < c**2 * len(qs) * sum(q*q for q in qs)
scales = (F(11, 20), F(19, 10))
margins = [test(2, x, z) for x, z in zip(entrants, scales)]
assert min(margins) > 0
print("r=0", margin(p, 0, 1))
print("r=1 z=1", *(test(1, x, 1) for x in entrants))
print("r=2 c^2 r sum(q_i^2) - sum(q_i)^2", c**2 * len(qs) * sum(q*q for q in qs) - sum(qs)**2)
print("r=2 z=11/20 and 19/10", *margins)


def key(i, bodies):
    return (h[i] * abs(h[i]) / (h[i]**2 + bodies[i]**2), -i)


def cosine_pass(bodies):
    Fset = sorted(range(len(h)), key=lambda i: key(i, bodies), reverse=True)[:k]
    mu_k = k*sum(bodies) / len(h)
    x = sum(bodies[:k]) - mu_k
    q = sum(h[i] for i in Fset) - mean_hk
    y = sum(bodies[i] for i in Fset) - mu_k
    dot = p*q + x*y
    assert dot > 0 and dot**2 >= c**2 * (p**2+x**2)*(q**2+y**2)
    return len(set(Fset) - {0, 1})


zero = F(0)
assert cosine_pass([b, b, zero, zero, zero]) == 2
# Probe both sides of exact threshold ties, plus large arbitrary shifts of the center.
grid = [tuple(f*b*row for f in (-2, -1, F(-1, 2), 0, F(1, 2), 1, 2)) for row in entrants]
outcomes = [cosine_pass([b, b, x, y, F(z)]) for x, y, z in product(*grid, (-10**6, -1, 0, 1, 10**6))]
assert set(outcomes) == {0, 1, 2}
print("exact completions", len(outcomes), "swap counts", sorted(set(outcomes)))
