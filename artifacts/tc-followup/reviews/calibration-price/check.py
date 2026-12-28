"""Independent rational controls for the one-bit prices and calibration radius."""

from fractions import Fraction as F
from itertools import combinations, product


ell, L, q = F(7, 8), F(1, 8), F(1, 16)
M, Q0 = F(127, 512), F(49, 256)
assert M == 4 * q * (1 - L * q) and Q0 == 4 * ell**2 * q
assert 4 * L * q <= Q0 and 8 * ell / 14 == 4 * L and 8 * q / 14 <= Q0


def integral(a, b, k):
    """Integral of Z^k against dx."""
    return ((ell + L * b) ** (k + 1) - (ell + L * a) ** (k + 1)) / (L * (k + 1))


def continuous(probabilities):
    """Integrate the losses of the separate majority sign on each interval."""
    mass = first = second = reversal = spend = 0
    for i, p in enumerate([0] + probabilities):
        a, b = (F(0), F(7, 8)) if i == 0 else (F(55 + i, 64), F(56 + i, 64))
        z0, z1, z2, z4 = [integral(a, b, k) for k in (0, 1, 2, 4)]
        mass += p * z0
        reversal += 4 * p * z1
        spend += 4 * p * z2
        sign = 1 if 2 * p <= 1 else -1
        first += z2 + z0 - 2 * sign * (1 - 2 * p) * z1
        second += z4 + z0 - 2 * sign * z2
    assert mass == q and reversal == M and spend == F(12097, 49152)
    assert second <= 1
    return first, second


high = continuous([F(1, 2)] * 8)
low = continuous([int(i in (0, 3, 5, 6)) for i in range(8)])
assert high == (F(1, 192) + M, F(1163, 61440))
assert low == (F(1, 192), high[1] + F(12097, 49152))
assert (high[0] - low[0]) / 2 == F(127, 1024)
print(f"Continuous example at B=1, (D1,D2) = ({high[0]},{high[1]}) and ({low[0]},{low[1]})")
print(f"Matched reversal totals {M}, 12097/49152. Half-gap {M/2}")

# A finite control with a positive tie at ratio 1/2, a zero tie and both endpoints.
# The middle column gives masses in units of 1/64.
atoms = [(ell, 1, F(23, 32)), (F(15, 16), 1, F(47, 64)),
         (F(29, 32), 1, 1), (F(1), 1, 1), (F(31, 32), 1, F(1, 2)),
         (F(63, 64), 1, F(3, 64)), (F(57, 64), 58, 0)]
assert sum(w for z, w, p in atoms) == 64 and sum(w*p for z, w, p in atoms) / 64 == q
draws = [((r*z, s, z), F(w, 128) * ps) for z, w, p in atoms
         for r in (-1, 1) for s, ps in ((-1, p), (1, 1-p)) if ps]
books = [b for n in (1, 2) for b in combinations((-1, 0, 1), n)]
menus = [b for b in product(books, repeat=3) if sum(map(len, b)) <= 4]
common = ((-1, 1), (1,), (1,))
assert len(menus) == 108


def options(menu, joint):
    """Return excess pairs for each encoder observation and possible response."""
    index = max(range(3), key=lambda i: len(menu[i]))
    groups = {}
    for inputs, weight in draws:
        x, s, z = inputs
        obs = inputs if joint else inputs[index]
        group = groups.setdefault(obs, {})
        for u, v, w in product(*menu):
            a, b = group.get((u, v, w), (0, 0))
            a += weight * ((x*s - u*v)**2 - (1-z)**2)
            b += weight * ((x*z - u*w)**2 - (1-z*z)**2)
            group[u, v, w] = a, b
    return [list(g.values()) for g in groups.values()]


def support(groups, lam):
    value = lo = hi = 0
    for pairs in groups:
        best = min(a + lam*b for a, b in pairs)
        tied = [b for a, b in pairs if a + lam*b == best]
        value += best
        lo += min(tied)
        hi += max(tied)
    return value, lo, hi


for joint in (True, False):
    choices = {menu: options(menu, joint) for menu in menus}
    slopes = {(1 if joint else 2*p-1)/z for z, w, p in atoms if p > (0 if joint else F(1, 2))}
    end = 0
    for lam in sorted(slopes | {0}, reverse=True):
        predicted = sum(F(w, 16) * z * (p*min(1, lam*z) if joint else min(p, 1-p+lam*z))
                        for z, w, p in atoms)
        val, lo, hi = support(choices[common], lam)
        assert min(support(g, lam)[0] for g in choices.values()) == val == predicted
        assert lo == end
        if lam > 0:
            assert hi > lo
            end = hi
    assert end <= F(1, 2)
    print(f"{'Joint' if joint else 'Separate'} finite control, {len(menus)} menus, "
          f"{len(slopes)} positive slopes. Tight intervals span 0 to {end}, then flat.")
