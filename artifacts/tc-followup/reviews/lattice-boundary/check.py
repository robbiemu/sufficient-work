"""Recheck the two finite decoders and the fixed-header matrix-product screen."""

from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys

import numpy as np

import geometry

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "artifacts/tc-followup"
sys.path.insert(0, str(BASE / "calibration"))
import lattice


def interval_moments(center, step, order):
    """Integrate the first two moments of the translated uniform interval."""
    step = F(step)
    period = order * step
    center = (center + period/2) % period - period/2
    first = second = mass = F(0)
    for shift in (-period, 0, period):
        a = max(center - step/2, shift - period/2) - shift
        b = min(center + step/2, shift + period/2) - shift
        if a < b:
            mass += (b-a) / step
            first += (b*b - a*a) / (2*step)
            second += (b**3 - a**3) / (3*step)
    assert mass == 1
    return first, second


def box_loss(w, v, target, input_steps, orders=(2, 2)):
    wm = [interval_moments(t, 2, 2) for t in w]
    vm = [interval_moments(t, s, o) for t, s, o in zip(v, input_steps, orders, strict=True)]
    products = [a[0]*b[0] for a, b in zip(wm, vm)]
    second = 2*products[0]*products[1] + sum(a[1]*b[1] for a, b in zip(wm, vm))
    return second - 2*target*sum(products) + target**2


def scaled_loss(x, gauge, scale, orders=(2, 2)):
    (a, b), (c, d) = gauge
    target = scale * (x*x + F(1, 3))
    det = a*d - b*c
    v = (d*target/det, -c*target/det)
    return box_loss((a, b), v, target, (2*scale, 4*scale), orders)


def rational_root(value):
    if value < 0:
        return None
    n, d = isqrt(value.numerator), isqrt(value.denominator)
    if n*n == value.numerator and d*d == value.denominator:
        return F(n, d)
    return None


def feasible_product(product, scale):
    x = rational_root(product / scale - F(1, 3))
    return x is not None and x <= 1 and x.denominator % 12 == 0


def lift(x):
    # Fix the first row shifts at (1,1). Solve for the two column shifts.
    h, q = x.as_integer_ratio()
    p = (49*(q//12) * pow(h + 4*q, -1, 8*q)) % (8*q)
    d, rem = divmod(49*(q//12) - (h + 4*q)*p, 8*q)
    assert rem == 0
    c = p-1
    row, column = (x+4, 4), (x+4*c, 8*d)
    assert sum(w*v for w, v in zip(row, column)) == x*x + F(1, 3)
    return row, (-column[1], column[0])


def check_six_bits():
    count = 0
    for q in range(12, 85, 12):
        for h in range(1, q):
            if gcd(h, q) != 1:
                continue
            x = F(h, q)
            product = x*x + F(1, 3)
            assert product.denominator % 9 == 0 and feasible_product(product, 1)
            gauge = lift(x)
            for scale in (1, 2, 9, 18):
                assert scaled_loss(x, gauge, scale) == scale**2 * 2*(1+x*x)/3
            count += 1
    for m in range(2, 9):
        for h in range(1, 3*2**m):
            if gcd(h, 6) == 1:
                x = F(h, 3*2**m)
                product = 3 + 9*x*x
                assert feasible_product(product, 9)
                assert (2**(2*m) * product).denominator == 1
                assert 144 + 24*product == 216*(1+x*x)
        for h in range(2**m + 1):
            x = F(h, 2**m)
            assert not feasible_product(3 + 9*x*x, 9)
        for h in range(2**m//3, 4*2**m//3 + 1):
            assert not feasible_product(F(h, 2**m), 1)
    for x in (F(0), F(1, 12), F(1, 4), F(1)):
        for j in (1, 3, 2**20):
            gauge = ((x, 4*j), (-F(1, 12*j), x))
            floor = 2*(1+x*x)/3
            for scale in (1, 2, 9, 18):
                assert scaled_loss(x, gauge, scale) == scale**2 * (floor + F(1, 432*j*j))
                assert scaled_loss(x, gauge, scale, (2, 1)) == scale**2 * floor
    print(f"{count} explicit lifts attain the floor before and after ninefold input rescaling.")
    print("Dyadic product and ceiling examples pass through eight denominator exponents.")


def check_rank():
    for chosen in (0, 1):
        for j in (1, 4, 1024):
            for task in (0, 1):
                w, v = (1, 0), (1, F(task-chosen, j))
                assert box_loss(w, v, 1, (2, 2)) == F(8, 9) + F((task-chosen)**2, 3*j*j)

    price, tau, z = F(9, 25), F(12, 5), F(7, 5)
    support = 1 + 2*tau**2 - (tau-1)**2
    second = []
    for t in (F(0), F(1, 3), F(1, 2), F(1)):
        u, v = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        assert u*u + v*v == 1
        d1 = 1 + z + 16*(1-z*u*u/(1+z))
        d2 = 1 + z + 9*(1-z*v*v/(1+z))
        assert price*d1 + (1-price)*d2 == support == F(264, 25)
        second.append(d2)
    assert second == sorted(second, reverse=True) and second[0] == F(57, 5) and second[-1] == F(123, 20)
    for trial in (F(0), F(1), z, F(2), F(100)):
        loss = 1 + trial + tau**2 + tau**2/(1+trial)
        assert loss - support == (1+trial-tau)**2/(1+trial)
    print("The no-wrap endpoint limit and the rank-one tied support 264/25 pass.")


def gamma_square(m, r):
    power = 0
    while 2**power < 4*r*(m+64):
        power += 1
    return min(F(1), F(347*power, 250*r))


def step(word):
    return (1 + F(word % 256, 256)) * F(2)**(word//256 - 128)


def fits(m, bits, r, row2, col2, d):
    g = gamma_square(m, r)
    s2 = F(m*32, 144)*d*d
    return (9*((2**bits-1)**4)*s2 >= g*g*m*m*row2
            and 12*(255**2)*s2 >= 32*g*col2)


def check_screen():
    y = np.zeros((72, 64), dtype=object)
    y[:2, :2] = [[9, 12], [4, -3]]
    y[:2, 32:34] = [[12, 9], [3, -4]]
    w = np.eye(72, 64)
    x = y[:64].astype(float).T/2
    meta = lattice.acquire(y, -1, w, x, 0)
    assert (meta["largest_row_sq"], meta["largest_column_sq"], meta["frobenius_sq"]) == (225, 153, [250, 250])
    cases = {(c["width"], c["bits"]): c for c in meta["tests"]}
    assert set(cases) == {(r, b) for r in (64, 256) for b in (4, 6, 8)}
    for (r, b), c in cases.items():
        word = c["word"]
        d = step(word)
        assert d == F(c["step"]) and d == lattice.field(word)
        assert fits(72, b, r, F(225, 4), F(153, 4), d)
        assert word > 0 and not fits(72, b, r, F(225, 4), F(153, 4), step(word-1))
        assert c["payload"] == 16+r*(72*b+512) and c["small"] == (c["payload"] < 16*64*72)
        s2 = (4*d)**2
        gap = F(250, 4) - 4*r*s2
        assert c["guaranteed"] == (gap >= 0 and gap*gap >= 4096*s2*F(250, 4))
    for sample in meta["samples"]:
        s = 4*F(cases[64, sample["bits"]]["step"])
        optimum = 64*s*s + sum(t*t-max(F(0), t-s)**2 for t in (F(15, 2), F(5, 2)))
        assert sample["valid"] and all(abs(value - float(optimum)) < 1e-8 for value in sample["losses"])
    assert len(meta["samples"]) == 3
    assert all(gamma_square(m, r) < 1 for m in (128, 896, 4864) for r in (64, 256))
    print("All six synthetic screen decisions pass, plus three equal-price witnesses against exact losses.")


def check_screen_boundaries():
    m, b, r = 2**39, 8, 64
    value = F(65025, 2**19) + F(1, 2**90)
    c = lattice.headroom(m, b, r, value**2, value**2, [value**2]*2)
    assert gamma_square(m, r) == 1 and F(c["step"]) == 1
    assert not fits(m, b, r, value**2, value**2, F(1))
    assert fits(m, b, r, value**2, value**2, F(257, 256))

    value = F(256)
    c = lattice.headroom(64, 8, 1, value**2, value**2, [2*value**2]*2)
    assert F(c["step"]) == F(223, 512) and c["guaranteed"]
    assert value**2 > (2*value**2) / 4
    print("At capped gamma the pinned helper returns 1, while exact headroom first passes at 257/256.")
    print("For a two-mode signal the direct width-one helper claims a quarter, while its rank tail costs half.")


if __name__ == "__main__":
    assert __debug__
    earlier = BASE / "reviews/wrap-challenge/check.py"
    result = subprocess.run([sys.executable, "-B", earlier], cwd=ROOT, capture_output=True, check=True)
    assert result.stdout == earlier.with_suffix(".txt").read_bytes() and not result.stderr
    print("The prior wrapping replay matches its saved output byte for byte.")
    check_six_bits()
    geometry.check()
    geometry.check_products()
    check_rank()
    check_screen()
    check_screen_boundaries()
