"""Rational interval certificate against aligned one-drop factors.

Replay the certified intervals:
    python3 scripts/exact_gf_rank_one_obstruction.py 121/20 61/10
    python3 scripts/exact_gf_rank_one_obstruction.py 61/10 159/25
"""

from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt
import sys


HALF, QUARTER = F(1, 2), F(1, 4)
GRID = 10**9


def down(x):
    return F(x * GRID // 1, GRID)


def up(x):
    return -down(-x)


def root_inv(n):
    lo = isqrt(n * GRID**2)
    hi = lo + (lo**2 != n * GRID**2)
    return F(GRID, hi), F(GRID, lo)


def add(*intervals):
    return tuple(sum(xs) for xs in zip(*intervals))


def mul(left, right):
    values = [a*b for a, b in product(left, right)]
    return min(values), max(values)


def scale(factor, interval):
    return mul((factor, factor), interval)


def target_tail_coefficients():
    a, h, w, v = (3, 3, 2), (1, -1, 0), (1, 1, -3), (1, 1, -2)
    for i, j in product(range(3), repeat=2):
        hh = h[i]*h[j]*HALF
        leading = scale(a[i], root_inv(66))
        cos_term = add((hh, hh), scale(w[i]*v[j], root_inv(66)))
        sin_term = add(scale(-h[i]*v[j], root_inv(12)), scale(w[i]*h[j], root_inv(22)))
        yield i, j, leading, cos_term, sin_term


COEFFICIENTS = tuple(target_tail_coefficients())


def target_bounds(d, r):
    rl, rh = r
    cosine = tuple((1-x*x)/(1+x*x) for x in (rh, rl))
    sine = tuple(2*x/(1+x*x) for x in (rl, rh))
    tl, th = [[0]*3 for _ in range(3)], [[0]*3 for _ in range(3)]
    for i, j, leading, c, s in COEFFICIENTS:
        lower, upper = add(scale(9, leading), mul(d, add(leading, mul(c, cosine), mul(s, sine))))
        tl[i][j], th[i][j] = down(lower), up(upper)
    return tl, th


def contract(tl, th, low, high):
    # Variables are row and column excess sums p1,p2,p3,q1,q2,q3.
    low, high = low[:], high[:]
    h, z = HALF, QUARTER
    for _ in range(8):
        for i, j in product((0, 1), range(3)):
            k = j+3
            high[i] = min(high[i], 2*th[i][j]-3*h-low[k])
            high[k] = min(high[k], 2*th[i][j]-3*h-low[i])
            if high[i] < low[i] or high[k] < low[k]:
                return None
            low[i] = max(low[i], down((tl[i][j]-3*z-h*high[k])/(high[k]+h)))
            low[k] = max(low[k], down((tl[i][j]-3*z-h*high[i])/(high[i]+h)))
            if high[i] < low[i] or high[k] < low[k]:
                return None
        for j in range(3):
            k = j+3
            low[2] = max(low[2], down((tl[2][j]-z-h*high[k])/(high[k]+h)))
            low[k] = max(low[k], down((tl[2][j]-z-h*high[2])/(high[2]+h)), 2*(z-th[2][j])+low[2])
            high[2] = min(high[2], 2*(th[2][j]-z)+high[k])
            if high[2] < low[2] or high[k] < low[k]:
                return None
        lower_s = [max(0, z+h*(low[2]+low[j+3])-th[2][j]) for j in range(3)]
        if any(s > high[j+3] for j, s in enumerate(lower_s)):
            return None
        for i in (0, 1):
            a, b = 0, high[i]
            for j, s in enumerate(lower_s):
                if s > 0:
                    r_upper = th[i][j]-3*z-h*(low[i]+low[3+j])
                    waste_upper = (high[i]+h)*(high[3+j]+h)+h-tl[i][j]
                    if min(r_upper, waste_upper) < 0:
                        return None
                    a = max(a, low[i]-waste_upper/s)
                    b = min(b, r_upper/s)
            if a > b:
                return None
    return low, high


def positive_block_obstruction(tl, th):
    if any(th[i][j] < 3*QUARTER for i, j in product((0, 1), range(3))):
        return True
    for j, k in permutations(range(3), 2):
        diag1 = max(QUARTER, tl[0][j]-HALF)
        diag2 = max(QUARTER, tl[1][k]-HALF)
        square_root_budget = 4*(th[0][k]-QUARTER)*(th[1][j]-QUARTER)-diag1-diag2
        if square_root_budget < 0 or square_root_budget**2 < 4*diag1*diag2:
            return True
    return False


def check_inner(tl, th, budget):
    if positive_block_obstruction(tl, th):
        return True, 0
    queue = [([F(0)]*6, [F(64)]*6)]
    count = 0
    while queue and count < budget:
        lo, hi = queue.pop()
        count += 1
        contracted = contract(tl, th, lo, hi)
        if contracted is None:
            continue
        lo, hi = contracted
        k = max(range(6), key=lambda i: hi[i]-lo[i])
        mid = down((lo[k]+hi[k])/2)
        if not lo[k] < mid < hi[k]:
            return False, count
        nl, nh = lo[:], hi[:]
        nl[k] = nh[k] = mid
        queue.append((lo, nh))
        queue.append((nl, hi))
    return not queue, count


def certify(start, stop):
    if not 0 < start <= stop < 7:
        raise ValueError("Require 0 < start <= stop < 7 for the initial factor bounds")
    queue = [((start, stop), (F(0), F(3, 5)), 0)]
    used = 0
    boxes = 0
    depth = 0
    while queue:
        d, r, level = queue.pop()
        if level > 24:
            raise RuntimeError(f"Uncertified box {d,r}")
        boxes += 1
        depth = max(depth, level)
        tl, th = target_bounds(d, r)
        ok, count = check_inner(tl, th, min(8 + 2*level**2, 4096))
        used += count
        if ok:
            continue
        if d[1]-d[0] > 12*(r[1]-r[0]):
            mid = sum(d)/2
            queue.append(((mid, d[1]), r, level+1))
            queue.append(((d[0], mid), r, level+1))
        else:
            mid = sum(r)/2
            queue.append((d, (mid, r[1]), level+1))
            queue.append((d, (r[0], mid), level+1))
    return boxes, used, depth


if __name__ == '__main__':
    begin, end = map(F, sys.argv[1:])
    print(begin, end, certify(begin, end))
