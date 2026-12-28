"""Exact constants and a hidden-test calculation for the modified sample laws."""

from fractions import Fraction as F
from itertools import product

ell, L, q = F(7, 8), F(1, 8), F(1, 16)
width = 2*q
u = 1-L*width
delta = 1-u
M = (1-u*u)/L
Q = 4*ell*ell*q
b = (u*delta**2 + 2*delta**3/3)/L
d1 = L**2/3
d2 = 4*L**2/3 - L**3 + L**4/5
assert M == F(127, 512) == 4*u*q + delta**2/L
assert b == F(191, 98304) and 4*q <= M + Q - b
assert d2 + 4*width < 1
print(f"floors={d1},{d2} switch={b} price={M/2} regret={M}")


def hidden_test(N):
    # One training draw and one held-out draw share the same hidden digit.
    # Each entry gives reference mass, digit vector, sign, mean Z and
    # the N one-draw likelihoods. The independent fair R cancels.
    alpha = F(3, 4)
    rows = [(1-width, (0,)*N, -1, (ell+u)/2, (1,)*N)]
    cells = 2**N
    for i, digits in enumerate(product((-1, 1), repeat=N)):
        z = u + delta*F(2*i+1, 2*cells)
        for sign in (-1, 1):
            likelihoods = tuple(1+alpha*sign*r for r in digits)
            rows.append((width/(2*cells), digits, sign, z, likelihoods))
    mass = tv = variance = base = deployed = F()
    for (a, _, _, _, train), (c, digits, sign, z, test) in product(rows, repeat=2):
        # Conditional majority uses only training information and test magnitude.
        flip = sum(t*r for t, r in zip(train, digits)) > 0
        excess = 4*z*(flip != (sign == 1))
        ratio = sum(t*v for t, v in zip(train, test))/F(N)
        mass += a*c*ratio
        tv += a*c*abs(ratio-1)/2
        variance += a*c*(ratio-1)**2
        base += a*c*excess
        deployed += a*c*ratio*excess
    assert mass == 1 and base == M
    assert 4*tv**2 <= variance == ((1+width*alpha**2)**2-1)/N
    regret = deployed - (1-alpha)*M
    assert regret >= max(0, alpha*M-4*tv)
    assert (regret == 0) == (N == 1)
    print(f"digits={N} joint TV={tv} variance={variance} policy regret={regret}")


for size in (1, 2, 4, 5):
    hidden_test(size)
