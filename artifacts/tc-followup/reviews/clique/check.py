"""Independent integer count lower bounds and exact decoder checks."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

target = Path(__file__).resolve().parents[2] / "coupling" / "signed"
candidate = run_path(str(target / "clique.py"))


@cache
def count_bounds(n, price):
    """Minorize both raw squared norms by affine functions of the word."""
    bounds = []
    for slope in range(4*n+1):
        offsets = []
        for center in (0, 1):
            vals = []
            for t in range(n+1):
                # Count decoded outputs equal to one or two, including the star.
                first = t*(n-t) + 4*(t*(t-1)//2)
                second = (n-t)*center + t*(1+center)**2
                vals.append(first + price*second - slope*t)
            offsets.append(min(vals))
        bounds.append((slope, *offsets))
    return bounds


def dual(p, q):
    n, s = len(p), sum(p)
    first = sum((a+b)**2 for a, b in combinations(p, 2))
    second = sum((a+q)**2 for a in p)
    return [max(u*s + (1-q)*v + q*w for u, v, w in count_bounds(n, price))
            - first - price*second for price in range(n)]


def envelope(lines, budget):
    return max(y - i*budget for i, y in enumerate(lines))


def check_word_law(means, law):
    assert 1 <= len(law) <= 2*len(means)
    assert sum(law.values()) == 1 and min(law.values()) > 0
    assert all(len(w) == len(means) and set(w) <= {0, 1} for w in law)
    for i, x in enumerate(means):
        assert sum(m*w[i] for w, m in law.items()) == x
    loss = [F(0), F(0)]
    for i, j in combinations(range(len(means)), 2):
        target_sum = means[i] + means[j]
        loss[int(j < len(means)-1)] += sum(
            m*(w[i]+w[j]-target_sum)**2 for w, m in law.items())
    return tuple(loss)


def star_floor(p, q):
    residues = [(a+q) % 1 for a in p]
    return sum(r*(1-r) for r in residues)


def check_profile(p, q):
    floor = star_floor(p, q)
    for name in ("value", "law"):
        assert candidate[name](p, q, floor-F(1, 2**100)) is None
    lines = dual(p, q)
    active = {floor}
    for i, j in combinations(range(len(lines)), 2):
        crossing = (lines[j]-lines[i])/(j-i)
        if crossing >= floor and lines[i]-i*crossing == envelope(lines, crossing):
            active.add(crossing)
    grid = candidate["knots"](p, q)
    assert grid == sorted(set(grid)) and grid[0] == floor
    assert active.issubset(grid) and envelope(lines, grid[-1]) == lines[0]
    samples = grid + [(a+b)/2 for a, b in zip(grid, grid[1:])] + [grid[-1]+1]
    for b in samples:
        d2, d1, law = candidate["law"](p, q, b)
        assert (d2, d1) == check_word_law((*p, q), law)
        assert d2 <= b and d1 == envelope(lines, b)
        assert candidate["value"](p, q, b)[:2] == (d2, d1)
    prices = {(envelope(lines, a)-envelope(lines, b))/(b-a)
              for a, b in zip(grid, grid[1:])}
    assert prices.issubset(range(len(p)))
    return len(active), len(samples), prices


def examples():
    q = F(1, 2)
    for den, a, b in [
        (12, (3, 6, 6), (4, 4, 7)),
        (21, (1, 5, 8, 12), (2, 3, 10, 11)),
        (35, (1, 5, 9, 17, 18), (2, 3, 11, 15, 19)),
        (43, (1, 6, 7, 17, 18, 23), (2, 3, 11, 13, 21, 22)),
    ]:
        p, r = [tuple(F(x, den) for x in row) for row in (a, b)]
        for k in range(1, len(p)+1):
            assert (sum(x**k for x in p) == sum(x**k for x in r)) == (k < len(p))
        y, z = star_floor(p, q), star_floor(r, q)
        assert y != z
        for row, minimum in ((p, y), (r, z)):
            check_profile(row, q)
            assert (candidate["law"](row, q, (y+z)/2) is None) == (minimum > (y+z)/2)
        assert candidate["value"](p, q, 10)[1] == candidate["value"](r, q, 10)[1]
        print("Matched powers through degree", len(p)-1, "star minima", y, z)
    third = F(1, 3)
    for b, expected in [(2*third, 4*third), (F(1), F(1)), (4*third, 2*third)]:
        d2, d1, law = candidate["law"]((third,)*3, third, b)
        assert (d2, d1) == check_word_law((third,)*4, law) == (b, expected)
    print("Third means checked at both endpoints and midpoint")
    quarter = F(1, 4)
    for b in (2*quarter, 3*quarter):
        d2, d1, law = candidate["law"]((quarter,)*2, quarter, b)
        assert (d2, d1) == check_word_law((quarter,)*3, law) == (b, quarter)
    print("Flat tie at first loss 1/4 with second losses 1/2 and 3/4")


if __name__ == "__main__":
    quarter_grid = [F(i, 4) for i in range(5)]
    for n in range(2, 6):
        count = knots = laws = 0
        prices = set()
        for row in combinations_with_replacement(quarter_grid, n):
            for q in quarter_grid:
                p = row[1::2] + row[::2]
                k, m, slopes = check_profile(p, q)
                count += 1
                knots += k
                laws += m
                prices.update(slopes)
        assert prices == set(range(n))
        print(n, "leaves", count, "profiles", knots, "active knots", laws, "laws",
              "prices", sorted(map(int, prices)))
    eps = F(1, 2**70)
    p = (F(0), F(1), eps, 1-eps, F(1, 3), F(3, 5), F(8, 13))
    for q in (F(0), eps, F(2, 9), 1-eps, F(1)):
        check_profile(p, q)
    print("Seven leaves checked at clamped, near-clamped and interior centers")
    examples()
