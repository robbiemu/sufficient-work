"""Rational controls for the continuous shared-bit calibration problem."""

from fractions import Fraction as F
from itertools import product

from separation import all_books, book_frontier, value


ell, q = F(7, 8), F(1, 16)
length = 1 - ell
M, Q0 = 4 * q * (1 - length * q), 4 * ell**2 * q


def integral(a, b, k):
    return ((ell + length*b)**(k+1) - (ell + length*a)**(k+1)) / ((k+1)*length)


def top_slices(n):
    # p0=1/2 on the top eighth. Every equal subinterval is split again
    # into eight pieces whose indices have equal count, sum, and square sum.
    top = 1 - 2*q
    width = 2*q/n
    prices = [F(), F()]
    for i in range(n):
        left = top + width*i
        for k in range(3):
            base = integral(left, left + width, k) / 2
            pure = sum(integral(left + width*j/8, left + width*(j+1)/8, k)
                       for j in (0, 3, 5, 6))
            assert base == pure
            if k == 1:
                prices[0] += 4*base
    assert prices == [M, 0]
    print(f"continuous top bins={n} matching powers=0,1,2 separate excesses={M},0")


def poly_moment(poly, power, start, end):
    return sum(a * (F(end)**(i+power+1) - F(start)**(i+power+1)) / (i+power+1)
               for i, a in enumerate(poly))


def cell_perturbation(n):
    poly = [F(a, 8) for a in (3, 0, -30, 0, 35)]
    assert all(poly_moment(poly, j, -1, 1) == 0 for j in range(4))
    assert 2 * poly_moment(poly, 1, 0, 1) == -F(1, 24)
    for k in range(n):
        u, h = ell + length * F(2*k+1, 2*n), length/(2*n)
        # Z²/u on the left, Z on the right. Integrate directly.
        left = sum(a * poly_moment(poly, j, -1, 0)
                   for j, a in enumerate((u, 2*h, h*h/u)))
        right = sum(a * poly_moment(poly, j, 0, 1)
                    for j, a in enumerate((u, h)))
        gap = 4*q*(left + right)/(2*n)
        assert gap == q*length/(48*n*n)
    print(f"Legendre cells={n} multiplier gap={gap}")


def curve(points, joint, bins):
    # points are (x, p(x), probability weight). Compute excesses only.
    baseline = F()
    groups = {}
    for x, p, weight in points:
        z = ell + length*x
        i = x if bins is None else min(bins-1, int(bins*x))
        gain, cost = groups.get(i, (F(), F()))
        baseline += 4*weight*z*p
        gain += 4*weight*z*(p if joint else 2*p-1)
        cost += 4*weight*z*z*(p if joint else 1)
        groups[i] = gain, cost
    out = [(F(), baseline)]
    for rate, cost in sorted(((gain/cost, cost) for gain, cost in groups.values()
                              if gain > 0), reverse=True):
        b, loss = out[-1]
        out.append((b+cost, loss-rate*cost))
    return out


def check_books():
    # Two five-atom control laws. The first has a predictable reversal
    # region and an ambiguous one, the second has a deterministic region.
    for pvals in [(F(3, 4), F(1, 4)), (F(1), F())]:
        points = list(zip([F(), F(1, 3), F(1, 2), F(3, 4), F(1)],
                          [pvals[0], F(), pvals[1], F(), F()],
                          [q, F(1, 4), q, F(3, 8), F(1, 4)]))
        rows = []
        d1 = d2 = F()
        for x, p, w in points:
            z = ell + length*x
            d1 += w*(1-z)**2
            d2 += w*(1-z*z)**2
            for r, s in product((-1, 1), repeat=2):
                prob = w*(p if s < 0 else 1-p)/2
                if prob:
                    rows.append(((r*z, s, z), prob))
        assert sum(w for _, w in rows) == 1
        assert sum(w*p for _, p, w in points) == q
        for joint in [False, True]:
            chain = curve(points, joint, None)
            for book in all_books():
                got = book_frontier(rows, book, joint)
                assert got[0][0] >= d2
                assert all(y-d1 >= value(chain, b-d2) for b, y in got)
                if book == ((-1, 1), (1,), (1,)):
                    assert all(value(got, b+d2) == d1+y for b, y in chain)
    print("finite nonuniform controls=2 contracts=2 books=108 all frontiers pass")


def binned(n):
    N = 32*n
    # An initial plateau above 1/2, then a linear ramp down with slope -4.
    # Use multiples of three to hit both endpoints of the ramp exactly.
    assert n % 3 == 0
    points = []
    for j in range(N):
        x = F(2*j+1, 2*N)
        p = max(F(), F(2, 3) - 4*max(F(), x-F(1, 96)))
        points.append((x, p, F(1, N)))
    assert sum(p*w for _, p, w in points) == q
    gaps = []
    for joint in [True, False]:
        full, reduced = (curve(points, joint, k) for k in (None, n))
        gap = [value(reduced, b) - value(full, b) for b, _ in full + reduced]
        assert min(gap) >= 0
        bound = 4*length/(ell**2*n*n) if joint else 4*(8/ell+length/ell**2)/n
        assert max(gap) <= bound
        gaps.append(max(gap))
    print(f"finite midpoint grid={N} bins={n} max joint regret={gaps[0]} "
          f"max separate regret={gaps[1]}")


if __name__ == "__main__":
    assert M/2 == F(127, 1024) and M + Q0 == F(225, 512)
    for n in [1, 4, 16]:
        top_slices(n)
        cell_perturbation(n)
    check_books()
    for n in [3, 6, 12, 24]:
        binned(n)
