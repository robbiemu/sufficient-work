"""Independent finite, exact replay for the scalar one-bit moment question."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm, prod

GRID = (-1, 0, 1)
SPLITS = [dims for dims in product((1, 2), repeat=3) if prod(dims) <= 2]
BOOKS = [b for dims in SPLITS
         for b in product(*(product(GRID, repeat=d) for d in dims))]


def source(table):
    """Each row is (magnitude, mass, probability of S=-1)."""
    law = defaultdict(Q)
    for z, pi, p in table:
        for r, s in product((-1, 1), repeat=2):
            law[r*z, s, 1] += pi * (p if s == -1 else 1-p) / 2
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    return {obs: mass for obs, mass in law.items() if mass}


def observable(obs):
    x, y, t = obs
    return x, y, t, x*y, x*t


def distribution(law, fn):
    out = defaultdict(Q)
    for obs, mass in law.items():
        out[fn(*observable(obs))] += mass
    return out


def spectrum(x, y, t, f, g):
    # Squaring loses no information about nonnegative singular values.
    return x*x, y*y, t*t, f*f, g*g, f*f+g*g


def exponents(dim, limit):
    if dim == 0:
        yield ()
    else:
        for k in range(limit + 1):
            for tail in exponents(dim-1, limit-k):
                yield (k,) + tail


def integer(value):
    assert value.denominator == 1
    return value.numerator


def compare_laws(plus, minus, n, norm):
    assert plus.keys() == minus.keys()
    for i in range(5):
        def coordinate(*args):
            return args[i]
        assert distribution(plus, coordinate) == distribution(minus, coordinate)
    assert distribution(plus, spectrum) == distribution(minus, spectrum)
    # Direct monomial sums in all five coordinates with common denominators.
    degree = 2*n-2
    mass_unit = lcm(*(p.denominator for law in (plus, minus) for p in law.values()))
    unit = lcm(*(x.denominator for x, _, _ in plus))
    rows = []
    for obs in plus:
        weight = integer(mass_unit * (plus[obs] - minus[obs]))
        vals = [integer(unit * x) for x in observable(obs)]
        rows.append((weight, [[v**k for k in range(degree+1)] for v in vals]))

    def difference(powers):
        return sum(w * prod(col[k] for col, k in zip(cols, powers))
                   for w, cols in rows)

    count = 0
    for powers in exponents(5, degree-1):
        assert difference(powers) == 0, powers
        count += 1
    assert count == comb(5+degree-1, 5)
    witness = difference((0, 0, 0, 1, degree-1))
    assert Q(witness, mass_unit*unit**degree) == -1/(16*norm)
    return count


def lower(points):
    """Efficient vertices of the convex hull, sorted by increasing D2."""
    out = []
    for x, y in sorted(set(points)):
        if out and (x == out[-1][0] or y >= out[-1][1]):
            continue
        while len(out) >= 2:
            (a, b), (c, d) = out[-2:]
            if (c-a)*(y-b) > (d-b)*(x-a):
                break
            out.pop()
        out.append((x, y))
    return tuple(out)


def book_curve(rows, books, mode):
    # At most one field can vary. A singleton split uses the last field as a dummy.
    field = next((i for i, b in enumerate(books) if len(b) > 1), 2)
    preds = [(u*v, u*w) for u, v, w in product(*books)]
    groups = {}
    for obs, costs in rows:
        key = obs if mode == 'joint' else obs[field]
        totals = groups.setdefault(key, [[0, 0] for _ in preds])
        for pair, pred in zip(totals, preds):
            x, y = costs[pred]
            pair[0] += x
            pair[1] += y

    hull = ((0, 0),)
    for key, options in groups.items():
        if mode == 'nearest':
            distances = [abs(key-word) for word in books[field]]
            options = [v for v, d in zip(options, distances) if d == min(distances)]
        hull = lower((x+u, y+v) for x, y in hull for u, v in options)
    return hull


def optimum(law, mode):
    # Precompute integer costs in units of 1/scale. No interpolation tolerance.
    scale = lcm(*(p.denominator for p in law.values())) * \
        lcm(*(x.denominator for x, _, _ in law))**2
    rows = []
    for obs, mass in law.items():
        *_, f, g = observable(obs)
        costs = {}
        for u, v in product(GRID, repeat=2):
            dx, dy = scale*mass*(g-v)**2, scale*mass*(f-u)**2
            costs[u, v] = integer(dx), integer(dy)
        rows.append((obs, costs))

    curves = {book_curve(rows, books, mode) for books in BOOKS}
    relaxed = lower(point for curve in curves for point in curve)
    # Mixing different books is inadmissible. Certify a single book suffices.
    assert relaxed in curves, mode
    return tuple((Q(x, scale), Q(y, scale)) for x, y in relaxed)


def verify(law):
    d0 = sum(p*(1-abs(x))**2 for (x, _, _), p in law.items())
    charge = sum(4*p*abs(x) for (x, s, _), p in law.items() if s < 0)
    first = d0 + charge
    joint = ((d0, first), (first, d0)) if charge else ((d0, d0),)
    assert optimum(law, 'joint') == joint
    for mode in ('separate', 'nearest'):
        assert optimum(law, mode) == ((d0, first),)
    return d0, first


def pair(s):
    n = s//2 + 2
    power = 1 if s == 2 else 2 + s%2
    z = [Q(3, 4) + Q(i, n-1)**power/4 for i in range(n)]
    w = [1/prod(x*x-y*y for y in z if y != x) for x in z]
    norm = sum(map(abs, w))
    laws = [source([(x, abs(v)/norm, Q(2 + eta*(1 if v > 0 else -1), 64))
                    for x, v in zip(z, w)]) for eta in (1, -1)]
    count = compare_laws(*laws, n, norm)
    (d0, plus), (d1, minus) = map(verify, laws)
    assert d0 == d1 and plus != minus
    assert plus-minus == sum(x*v for x, v in zip(z, w))/(8*norm)
    if s == 2:
        assert [v/norm for v in w] == [Q(k, 56) for k in (15, -28, 13)]
        assert (d0, plus, minus) == (Q(11, 448), Q(477, 3584), Q(479, 3584))
        print(f's=2 floor={d0} first(+,-)=({plus},{minus})')
    print(f's={s} atoms={len(laws[0])} equal_monomials={count} '
          f'first_unequal_degree={2*n-2} floor_gap={plus-minus}')


def main():
    assert len(SPLITS) == 4 and len(BOOKS) == 270
    print(f'splits={len(SPLITS)} ordered_books={len(BOOKS)}')
    for s in (1, 2, 3, 4, 5, 8, 11):
        pair(s)
    for z, p in product((Q(3, 4), Q(1)), (Q(0), Q(3, 64))):
        verify(source([(z, Q(1), p)]))
    print('joint, separate and separate nearest frontiers pass on 14 paired laws and 4 corners')
    outside = source([(Q(3, 4), Q(1), Q(1, 4))])
    for mode in ('separate', 'nearest'):
        assert optimum(outside, mode) == ((Q(1, 16), Q(9, 16)),)
    print('outside the class at Z=3/4 and p=1/4, separate minimum 9/16 beats 13/16')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    main()
