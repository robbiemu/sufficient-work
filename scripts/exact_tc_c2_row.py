#!/usr/bin/env python3
"""One-row rounding certificate and exact tests against feature-space suffix solves.

All inputs are rational. The bound uses the unretained rows only at setup.
The demo fixes a unit diagonal proxy and a 1/20 operator norm allowance.
"""
from fractions import Fraction as F
from itertools import product
import json
from random import Random

from exact_tc_c2_directional import fallback
from exact_tc_c2_schur import cell_margin, code, dot, ref_keys, ref_path, transpose

EPS = F(1, 20)


def summary(rows):
    """One dense row, a certificate bit, and no access to X at readout."""
    rows = iter(rows)
    y = list(map(F, next(rows)))
    d = len(y)
    diag = [F(0)] * d
    gap = diag.copy()
    energy = dot(y, y)
    for row in rows:
        mag = list(map(abs, row))
        norm = sum(mag)
        if len(mag) != d:
            raise ValueError("ragged rows")
        for j, a in enumerate(mag):
            diag[j] += a*a
            gap[j] += a*(norm-a)
            energy += a*a
    if not energy:
        raise ValueError("positive energy required")
    lam = energy/(50*d)
    if any(abs(a+lam-1)+g > EPS for a, g in zip(diag, gap, strict=True)):
        return None
    return y


def scale(raw):
    width = F(max(map(abs, raw))) or 1
    return [3*F(z)/width for z in raw]


def interval(weight, y, s, v, f2, sharp):
    # s includes the current coordinate, v and f2 use the frozen prefix.
    if not sharp:
        return weight-y*v/(1+s), (f2+v*v/4)/19**2
    lo, hi = 1-EPS, 1+EPS
    # Scalar specialization of the sharp two-form interval.
    gap = (hi-lo)*(f2 + s*v*v/((hi+s)*(lo+s)))
    bl = (1-y*y/(lo+s))/lo
    bu = (1-y*y/(hi+s))/hi
    return weight-y*v*(1/(lo+s)+1/(hi+s))/2, gap*(bl-bu)/4


def screen(y, raw, sharp=False):
    w = scale(raw)
    if y is None:
        return [code(w[0])], []
    s, v, f2 = dot(y, y), F(0), F(0)
    out, visits = [], []
    for j, (a, b) in enumerate(zip(y, w, strict=True)):
        c, r2 = interval(b, a, s, v, f2, sharp)
        q = code(c)
        margin = cell_margin(c, q)
        visits.append((c, r2))
        if j and (margin <= 0 or margin**2 <= r2):
            break
        out.append(q)
        e = q-b
        v += e*a
        f2 += e*e
        s -= a*a
    return out, visits


def instance(signs, rng):
    d = 2*len(signs) + 1
    unit = 1 << (256*d-1).bit_length()
    y = [F(z) for sign in signs for z in (sign, 0)] + [F(1)]
    r = [[F(rng.choice((-1, 1)), 1 if i == j else unit) for j in range(d)] for i in range(d)]
    raw = []
    for i in range(len(signs)):
        row = [0]*d
        row[2*i], row[1], row[-1] = 5, 60, 8
        raw.append(row)
    return [y, *r], raw


def check(rows, bank):
    columns = transpose(rows)
    d = len(columns)
    lam = sum(dot(a, a) for a in columns)/(50*d)
    keys = ref_keys(columns, lam)
    y = summary(rows)
    out = []
    screened = []
    count = 0
    for raw in bank:
        weights = scale(raw)
        ref, vals = ref_path(keys, weights)
        prefixes = []
        for sharp in (False, True):
            prefix, visits = screen(y, raw, sharp)
            assert prefix == ref[:len(prefix)]
            for (c, r2), a in zip(visits, vals):
                assert 0 <= (a-c)**2 <= r2
                count += 1
            prefixes.append(prefix)
        out.append((ref, *map(len, prefixes)))
        screened.append((weights, ref, prefixes))
    for mode in (0, 1):
        cut = min(len(pair[mode]) for _, _, pair in screened)
        for weights, ref, pair in screened:
            if len(pair[mode]) < d:
                assert fallback(columns, lam, weights, pair[mode][:cut]) == ref
    return out, count


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    count = codes = families = 0
    for h in range(1, 5):
        observed = set()
        statistics = set()
        for signs in product((-1, 1), repeat=h):
            # Hold the entire unretained part fixed as the signs vary.
            rows, bank = instance(signs, Random(677+h))
            x = transpose(rows)
            statistics.add((tuple(dot(a, a) for a in x),
                            tuple(dot(a, b) for a, b in zip(x, x[1:]))))
            output, tests = check(rows, bank)
            assert all(k == l == len(x) for _, k, l in output)
            bits = tuple(row[-1] for row, _, _ in output)
            assert bits == tuple(int(sign > 0) for sign in signs)
            observed.add(bits)
            count += tests
            codes += len(bank)*len(x)
            families += 1
        assert len(observed) == 2**h and len(statistics) == 1
    # The sharp interval can save a rounding test when the common norm test fails.
    rows, _ = instance([1], Random(12))
    stronger = [[50, 600, 73]]
    example, tests = check(rows, stronger)
    count += tests
    assert example == [([0, 3, 0], 2, 3)]
    # A true even tie forces a stop. A failed diagonal check also stops at one.
    eye = [[F(i == j) for i in range(3)] for j in range(3)]
    tied, tests = check([[F(0)]*3, *eye], [[1, -3, 6]])
    count += tests
    assert tied == [([0, -2, 3], 1, 1)]
    # Post-first clearance exactly equals 1/40. A binary64 division in
    # the reference used to change strict abstention into acceptance.
    for raw in ([19, 19, 120], [19., 19., 120.]):
        prefix, visits = screen([F(0)]*3, raw)
        assert prefix == [0] and visits[-1] == (F(19, 40), F(1, 1600))
    assert summary([[1, 0], [1, 1]]) is None
    assert check([[1, 0], [1, 1]], [[1, 6]])[0][0][1:] == (1, 1)
    # Small rational inputs beyond the special family, including abstentions.
    rng = Random(17931)
    direct = sharp = 0
    for i in range(48):
        d = 2+i % 5
        rows = [[F(rng.randint(-3, 3), 3) for _ in range(d)]]
        rows.extend([[F(j == k)+F(rng.randint(-2, 2), 2048) for k in range(d)]
                     for j in range(d)])
        bank = [[rng.randint(-20, 20) for _ in range(d)] for _ in range(4)]
        result, tests = check(rows, bank)
        count += tests
        direct += sum(k for _, k, _ in result)
        sharp += sum(k for _, _, k in result)
    print(json.dumps(dict(family_instances=families, family_codes=codes, enclosure_checks=count,
                          random_banks=48, norm_prefix_codes=direct, sharp_prefix_codes=sharp,
                          sharp_example=example, tie_example=tied), indent=2))


if __name__ == "__main__":
    main()
