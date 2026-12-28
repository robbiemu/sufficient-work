"""Independent optimization on the disk, using exact signs in quadratic fields."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path


X = Path(__file__).resolve().parents[2]
SOURCE = X / "capped-queries"
KNOTS = json.loads((SOURCE / "knots.json").read_text())


def sign(x):
    return (x > 0) - (x < 0)


def radical(x, y, k):
    """Sign of x + y sqrt(k)."""
    if x * y >= 0:
        return sign(x + y)
    return sign(x) * sign(x*x - k*y*y)


def direction(t):
    n, d = t.numerator, t.denominator
    return d*d - n*n, 2*d*n, d*d + n*n


def grid(m):
    z = [Fraction(n, KNOTS["denominator"]) for n in KNOTS["knots"][str(m)]]
    assert len(z) == m + 1 and z[0] == 0 and z[-1] == 1
    assert all(x < y for x, y in zip(z, z[1:]))
    return [direction(t) for t in z]


def feasible(z, s):
    """Vertices for s*(a cos z + s*b sin z - 1/4) >= 0.

    Each coordinate has denominator w and numerator a+p sqrt(k) or b+r sqrt(k).
    Enumerate the horizontal sides, circle and score line in pairs.
    """
    c, t, d = z
    points = []
    for e in (-1, 1):
        points.extend([(e, 0, 0, 0, 1, 10), (0, 3*e, 0, 1, 10, 10),
                       (c, -s*e*t, s*t, e*c, 4*d, 15)])
    if c:
        points.extend([(d, 0, 0, 0, 4*c, 10), (5*d, -2*s*t, 0, 2*c, 20*c, 10)])
    for a, p, b, r, w, k in points:
        if radical(b, r, k) < 0 or radical(w*w-10*(b*b+k*r*r), -20*b*r, k) < 0:
            continue
        if radical(w*w-a*a-b*b-k*(p*p+r*r), -2*(a*p+b*r), k) < 0:
            continue
        if radical(4*(s*c*a+t*b)-s*d*w, 4*(s*c*p+t*r), k) >= 0:
            yield a, p, b, r, w, k


def compare(x, y, target):
    """Compare all feasible losses to target, including the fourth order."""
    n, h = target.numerator, target.denominator
    for source, other in ((x, y), (y, x)):
        c, t, d = source
        for s in (-1, 1):
            for a, p, b, r, w, k in feasible(other, s):
                base = s*d*w - 4*(s*c*a + t*b)
                coeff = -4*(s*c*p + t*r)
                yield radical(h*base - 4*n*d*w, h*coeff, k)


if __name__ == "__main__":
    assert __debug__
    lines = (SOURCE / "certificate.txt").read_text().splitlines()[1:]
    assert [int(line.split()[0]) for line in lines] == [1, 2, 4, 8, 16, 64]
    for line in lines:
        count, lower, upper = line.split()
        low, high = Fraction(lower), Fraction(upper)
        assert low > 0 and high - low == Fraction(1, 10**12)
        m = int(count)
        cells = grid(m)
        for x, y in zip(cells, cells[1:]):
            assert max(compare(x, y, high)) < 0
        cells[-1] = direction(1 - Fraction(1, 10**24))
        assert cells[-2][0]*cells[-1][2] > cells[-1][0]*cells[-2][2] > 0
        for x, y in combinations(cells, 2):
            assert max(compare(x, y, low)) > 0
        print(m, "strict upper tests and", m*(m+1)//2, "strict lower tests passed")
