"""Independent finite-field domain, all-address digital replay, moments and seed boundary."""
import argparse
from fractions import Fraction
from functools import reduce
import hashlib
import itertools
import json
import math
from operator import xor
from pathlib import Path
import struct

import numpy as np


MODULUS = (1 << 32) | (1 << 7) | (1 << 3) | (1 << 2) | 1
GRID = 1 << 16
SEED_TEXT = b"sufficient-work K Li, degree 11 shared dither, first fixed replay v1"
SEED = hashlib.sha512(SEED_TEXT).digest()[:48]


def remainder(poly, modulus):
    while poly.bit_length() >= modulus.bit_length():
        poly ^= modulus << (poly.bit_length() - modulus.bit_length())
    return poly


def multiply(a, b):
    """Unreduced carryless product computed in Python integers."""
    terms = []
    while b:
        least = b & -b
        terms.append(a << (least.bit_length() - 1))
        b ^= least
    return remainder(reduce(xor, terms, 0), MODULUS)


def exponentiate(a, exponent):
    out = 1
    while exponent:
        if exponent & 1:
            out = multiply(out, a)
        a = multiply(a, a)
        exponent >>= 1
    return out


def gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def polynomial(address, coefficients):
    # Build all powers by their four Frobenius powers. This is independent of Horner.
    powers = [1]
    frobenius = address
    for _ in range(4):
        powers += [multiply(p, frobenius) for p in powers]
        frobenius = multiply(frobenius, frobenius)
    return reduce(xor, (multiply(c, p) for c, p in zip(coefficients, powers)), 0)


def digit_table(seed, address_bits=23, base=0):
    """Evaluate the low bits on a cube by the degree-three Boolean expansion."""
    assert base % (1 << address_bits) == 0 and 0 <= base <= (1 << 32)-(1 << address_bits)
    coefficients = struct.unpack("<12I", seed)
    values = np.zeros(1 << address_bits, dtype="<u2")
    for degree in range(4):
        for subset in itertools.combinations(range(address_bits), degree):
            address = sum(1 << i for i in subset)
            coeff = polynomial(base+address, coefficients) & 65535
            for size in range(degree):
                for sub in itertools.combinations(subset, size):
                    coeff ^= int(values[sum(1 << i for i in sub)])
            values[address] = coeff
    # Low GF(2) bits are linear. x^k factors as a product of popcount(k) linear
    # Frobenius maps x^(2^i). Every k from 0 to 11 has popcount at most three.
    for bit in range(address_bits):
        slabs = values.reshape(-1, 2, 1 << bit)
        slabs[:, 1] ^= slabs[:, 0]
    return values


def interpolate(points, targets):
    """Lagrange interpolation at 12 distinct full-width addresses."""
    out = [0] * len(points)
    for i, (xi, yi) in enumerate(zip(points, targets)):
        base = [1]
        denom = 1
        for j, xj in enumerate(points):
            if j == i:
                continue
            denom = multiply(denom, xi ^ xj)
            base = [v ^ w for v, w in zip([0] + base, [multiply(xj, c) for c in base] + [0])]
        factor = multiply(yi, exponentiate(denom, (1 << 32) - 2))
        out = [v ^ multiply(factor, c) for v, c in zip(out, base)]
    return out


def exponential_interval(x):
    """Exact rational Taylor bounds for x in [0,7]."""
    assert 0 <= x <= 7
    term = total = Fraction(1)
    for i in range(1, 51):
        term *= x / i
        total += term
    next_term = term*x/51
    return total, total + next_term/(1 - x/52)


def check_moments():
    midpoints = list(range(1-GRID, GRID, 2))
    for j in range(1, 7):
        assert sum(t**(2*j-1) for t in midpoints) == 0
        uniform = Fraction(3**j, 2*j+1)
        finite = Fraction(3**j * sum(t**(2*j) for t in midpoints), GRID**(2*j+1))
        assert finite < uniform <= math.prod(range(1, 2*j, 2))
    a, lower_radius = Fraction(2,5), Fraction(73,20)
    assert exponential_interval(lower_radius**2/2)[1] < 800
    # An upper radius is also convenient for the deterministic zero-seed failure.
    upper_radius = Fraction(183,50)
    assert exponential_interval(upper_radius**2/2)[0] > 800
    normal = [Fraction(1), a]
    for m in range(2,13):
        normal.append(a*normal[-1] + (m-1)*normal[-2])
    risk = normal[12]/(a+lower_radius)**12
    assert risk < Fraction(1,800)
    assert Fraction(1,25)+Fraction(3,400)+Fraction(2,800) == Fraction(1,20)
    # Five coordinates with snapped residue zero and coefficient -1. For zero
    # seed, u=0 at all positions, so W=-sqrt(15)(1-1/N) using the Delta²/12 proxy.
    zero_seed_W_squared = 15*(1-Fraction(1,GRID))**2
    assert zero_seed_W_squared > upper_radius**2
    for degree in range(12):
        assert polynomial(degree, [0]*12) == 0
    return dict(markov_fraction=str(risk), markov_probability=float(risk),
                admissible_radius_lower=str(lower_radius), zero_seed_W_squared=str(zero_seed_W_squared),
                zero_seed_W=-math.sqrt(zero_seed_W_squared))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("candidate", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    assert __debug__
    receipt = json.loads((args.candidate / "field.json").read_bytes())
    assert receipt["seed"] == SEED.hex() and receipt["field_modulus"] == hex(MODULUS)
    # A reducible degree-32 polynomial would have some irreducible divisor of
    # degree <=16. The product X^(2^d)-X contains every irreducible of degree d.
    x = 2
    all_gcds = []
    for d in range(1,33):
        x = multiply(x, x)
        if d <= 16:
            all_gcds.append(gcd(x ^ 2, MODULUS))
    assert all_gcds == [1]*16 and x == 2
    points = [0, 1, 2, 3, 127, 128, 16383, 16384, 8372223, 1 << 31, 0xDEADBEEF, 0xFFFFFFFF]
    coeff = list(struct.unpack("<12I", SEED))
    yy = [polynomial(i, coeff) for i in points]
    assert interpolate(points, yy) == coeff
    table = digit_table(SEED)
    for i in (0, 1, 17, 1337, 16383, 16384, 65024*128-1, 8372223, (1<<23)-1):
        assert int(table[i]) == polynomial(i, coeff) & 65535
    n = 65408*128
    h = hashlib.sha256(table[:n].tobytes()).hexdigest()
    assert (n,h) == (receipt["compared_digits"],receipt["digits_sha256"])
    moments = check_moments()
    assert moments["markov_fraction"] == receipt["markov_fraction"]
    result = dict(field_modulus=hex(MODULUS), all_degree_1_to_16_gcds=all_gcds,
                  full_frobenius=x, seed_hex=SEED.hex(), compared_digits=n, digits_sha256=h,
                  interpolation_points=points, **moments)
    with args.out.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
