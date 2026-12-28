#!/usr/bin/env python3
"""Exact C2 short-tail continuation from an already certified common prefix.

Only the lower Gram rows for unresolved columns are needed. The budget is a
structural work proxy, distinct from the legacy sample-space solve estimate.
"""
import argparse
import json
from itertools import islice
from math import isfinite
from time import monotonic

MAX_DIM = 1024
MAX_MINOR_BITS = 32768


def estimate(n, d, m, cut):
    """Count encodings, product terms, remaining multiplications and divmods."""
    if (any(type(k) is not int or not 1 <= k <= MAX_DIM for k in (n, d, m))
            or type(cut) is not int or not 0 <= cut <= d):
        raise ValueError("invalid dimensions or common cut")
    w = d - cut
    entries = w*(2*d-w+1)//2
    updates = cut*w*(w-1)//2 + (w+1)*w*(w-1)//6
    counts = dict(input_lifts=(n+m)*d, prefix_codes=m*cut, energy_terms=n*d,
                  gram_terms=n*entries, gram_scales=entries,
                  update_muls=2*updates, update_divisions=updates,
                  weight_muls=m*d if w else 0, residual_muls=m*(d-1) if w else 0,
                  contraction_terms=m*(entries-w), score_muls=2*m*w,
                  round_divisions=m*w)
    return dict(n=n, d=d, m=m, cut=cut, width=w, counts=counts, work=sum(counts.values()),
                legacy_estimate=m*w*n*n*(n+w))


def _bounded(seq):
    if isinstance(seq, (str, bytes, bytearray, dict, set, frozenset)):
        raise ValueError("expected an ordered numeric sequence")
    values = list(islice(seq, MAX_DIM+1))
    if len(values) > MAX_DIM:
        raise ValueError("dimension too large")
    return values


def _row(row):
    # Widen standard NumPy binary16/32/64 entries exactly, without requiring NumPy.
    if type(row).__module__ == "numpy" and type(row).__name__ == "ndarray":
        if (row.ndim != 1 or len(row) > MAX_DIM
                or not (row.dtype.kind in "iu" or
                        (row.dtype.kind == "f" and row.dtype.itemsize in (2, 4, 8)))):
            raise ValueError("unsupported array row")
        return row.tolist()
    return _bounded(row)


def _matrix(rows):
    # A streaming producer may reuse a row buffer or yield generators that
    # close over its current index. Snapshot each before requesting the next.
    if type(rows) in (list, tuple) or (
            type(rows).__module__ == "numpy" and type(rows).__name__ == "ndarray"):
        return _bounded(rows)
    if isinstance(rows, (str, bytes, bytearray, dict, set, frozenset)):
        raise ValueError("expected an ordered matrix")
    return _bounded(_row(row) for row in rows)


def _ratio(v):
    if type(v) is float and isfinite(v):
        return v.as_integer_ratio()
    if type(v) is int and v.bit_length() <= 1024:
        return v, 1
    raise ValueError("need finite binary floats or bounded integers")


def _lift(rows, d, check):
    """Replace each input row by integer numerators on one common binary grid."""
    scale = 1
    for i, row in enumerate(rows):
        check()
        values = _row(row)
        if len(values) != d:
            raise ValueError("incompatible widths")
        rows[i] = [_ratio(z) for z in values]
        scale = max(scale, max(b for _, b in rows[i]))
    shift = scale.bit_length()-1
    bits = 0
    for i, ratios in enumerate(rows):
        check()
        rows[i] = [a << (shift+1-b.bit_length()) for a, b in ratios]
        bits = max(bits, max(map(int.bit_length, rows[i])))
    return shift, bits


def _round(num, den):
    q, r = divmod(num, den)
    twice = r << 1
    if twice > den or (twice == den and q % 2):
        q += 1
    return min(3, max(-3, q))


def _triangle(a, energy, cut, bits, check):
    columns = list(zip(*a, strict=True))
    d = len(columns)
    scale = 50*d
    h = {}
    for j in range(cut, d):
        col = columns[j]
        row = []
        for i in range(j+1):
            check()
            row.append(scale*sum(x*y for x, y in zip(col, columns[i])))
        row[j] += energy
        bits["gram"] = max(bits["gram"], max(map(int.bit_length, row)))
        h[j] = row
    old = 1
    for j in reversed(range(cut, d)):
        r = h[j]
        pivot = r[j]
        if pivot <= 0:
            raise ArithmeticError("nonpositive Gram pivot")
        bits["pivot"] = max(bits["pivot"], pivot.bit_length())
        for i in range(cut, j):
            row = h[i]
            for l in range(i+1):
                if l % 32 == 0:
                    check()
                num = pivot*row[l] - r[i]*r[l]
                bits["update_num"] = max(bits["update_num"], num.bit_length())
                row[l], rem = divmod(num, old)
                if rem:
                    raise ArithmeticError("inexact Bareiss division")
        old = pivot
    return h


def repair(x, raw, prefix, cap, *, timeout=5.0):
    """Return full integer codes and a JSON ledger, or raise with no answer.

    Prefix validity on these inputs is a caller obligation. Accept iterables of
    rows of Python ints/floats, or NumPy numeric matrices. Stored inputs
    must remain stable. Snapshot streams before the shape preflight and check
    the operation cap before lifting. Timeout is cooperative, so use a process limit as well.
    """
    if type(cap) is not int or cap < 0:
        raise ValueError("need a nonnegative integer cap")
    if type(timeout) not in (int, float) or not 0 < timeout < float("inf"):
        raise ValueError("need a finite positive timeout")
    end = monotonic() + timeout

    def check():
        if monotonic() >= end:
            raise TimeoutError("exact repair timed out")

    a, weights, codes = map(_matrix, (x, raw, prefix))
    n, m = len(a), len(weights)
    if not n or not m or len(codes) != m:
        raise ValueError("empty or incompatible bank")
    a[0], codes[0] = _row(a[0]), _row(codes[0])
    d, cut = len(a[0]), len(codes[0])
    stats = estimate(n, d, m, cut)
    if stats["work"] > cap:
        raise RuntimeError(f"exact repair exceeds budget: {stats['work']} > {cap}")
    for r, row in enumerate(codes):
        check()
        codes[r] = _row(row)
        if len(codes[r]) != cut or any(type(q) is not int or abs(q) > 3 for q in codes[r]):
            raise ValueError("need a common prefix of integer grid codes")
    sx, xb = _lift(a, d, check)
    sb, wb = _lift(weights, d, check)
    energy = 0
    for row in a:
        check()
        energy += sum(x*x for x in row)
    if not energy:
        raise ValueError("need positive activation energy")
    # Positive definite H has diagonal at most (1+50d)E. Cauchy-Schwarz
    # on Gram minors bounds each k-minor by ((1+50d)E)^k.
    bound = (d-cut)*((1+50*d)*energy).bit_length()
    if bound > MAX_MINOR_BITS:
        raise RuntimeError("exact repair exceeds minor bit limit")
    bits = dict(activation=xb, weight=wb, energy=energy.bit_length(), gram=0,
                update_num=0, pivot=0, score_num=0, score_den=0)
    stats.update(cap=cap, x_shift=sx, raw_shift=sb, bit_lengths=bits, minor_bit_bound=bound)
    if cut < d:
        h = _triangle(a, energy, cut, bits, check)
        for b, q in zip(weights, codes, strict=True):
            peak = max(map(abs, b)) or 1
            u = [3*z for z in b]
            f = [peak*z-u[i] for i, z in enumerate(q)]
            for j in range(cut, d):
                check()
                row = h[j]
                num = u[j]*row[j] - sum(row[i]*z for i, z in enumerate(f))
                den = peak*row[j]
                bits["score_num"] = max(bits["score_num"], num.bit_length())
                bits["score_den"] = max(bits["score_den"], den.bit_length())
                q.append(_round(num, den))
                if j+1 < d:
                    f.append(peak*q[-1]-u[j])
    check()
    return codes, stats


def self_test():
    """Compare every cut and all emitted slopes to independent Fraction solves."""
    from fractions import Fraction as F
    from math import nextafter
    from random import Random
    from sys import float_info
    from exact_tc_c2_independent import dot, outer_sum, sample_path, solve

    if not __debug__:
        raise RuntimeError("enable assertions")
    tiny = float.fromhex("0x1p-1074")
    high = float_info.max
    cases = [
        ([[3, 1]], [[z, 180.] for z in (nextafter(169., 0.), 169., nextafter(169., 200.))]
         + [[-169, -180], [0, 0]]),
        ([[3, 1, 0]], [[127, 135, 0], [-127, -135, 0]]),
        ([[0, 0, 0, 0, 0, 0, 1]], [[1, 3, 5, -1, -3, -5, 6]]),
        ([[tiny, high]], [[high, tiny], [-tiny, -high]]),
        ([[tiny]], [[-tiny], [tiny], [-0.]]),
    ]
    rng = Random(77119)
    for _ in range(32):
        n, d, m = rng.randint(1, 4), rng.randint(1, 7), rng.randint(1, 3)

        def row():
            return [rng.randint(-9, 9)*2.**rng.randint(-9, 5) for _ in range(d)]

        x = [row() for _ in range(n)]
        if not any(map(any, x)):
            x[0][0] = 1
        cases.append((x, [row() for _ in range(m)]))
    calls = slopes = repaired = ties = 0
    for x, raw in cases:
        n, d, m = len(x), len(x[0]), len(raw)
        cols = [list(map(F, col)) for col in zip(*x, strict=True)]
        lam = sum(dot(c, c) for c in cols)/(50*d)
        truth = []
        for b in raw:
            peak = max(map(abs, map(F, b))) or 1
            q, scores = sample_path(cols, [3*F(v)/peak for v in b], lam)
            truth.append(q)
            ties += sum(v.denominator == 2 and abs(v) < 3 for v in scores)
        a = x.copy()
        _lift(a, d, lambda: None)
        h = _triangle(a, sum(v*v for row in a for v in row), 0,
                      dict(gram=0, pivot=0, update_num=0), lambda: None)
        for j, col in enumerate(cols):
            key = solve(outer_sum(cols[j:], [F(1)]*(d-j), lam), col)
            for i in range(j):
                assert F(h[j][i], h[j][j]) == dot(cols[i], key)
                slopes += 1
        for cut in range(d+1):
            p = [row[:cut] for row in truth]
            plan = estimate(n, d, m, cut)
            got, stats = repair(x, raw, p, plan["work"])
            assert got == truth and p == [row[:cut] for row in truth]
            assert all(stats[k] == value for k, value in plan.items())
            assert stats["counts"]["update_divisions"] == sum(
                i+1 for j in range(cut, d) for i in range(cut, j))
            try:
                repair(x, raw, p, plan["work"]-1)
            except RuntimeError as exc:
                assert "exceeds budget" in str(exc)
            else:
                raise AssertionError("cap ignored")
            calls += 1
            repaired += m*(d-cut)
    assert repair(*cases[0], [[3]]*3+[[-3], [0]], 1000)[0] == [
        [3, 2], [3, 2], [3, 3], [-3, -2], [0, 0]]
    raw = [[169, 180], [170, 180]]
    def buffered():
        buf = []
        for pair in raw:
            buf[:] = pair
            yield buf

    for stream in (buffered(), ((raw[i][j] for j in range(2)) for i in range(2))):
        assert repair([[3, 1]], stream, [[3], [3]], 100)[0] == [[3, 2], [3, 3]]
    for denominator in range(1, 10):
        for z in range(-6*denominator, 6*denominator+1):
            assert _round(z, denominator) == max(-3, min(3, round(F(z, denominator))))
    bad = [
        ([[0]], [[1]], [[]]), ([[1]], [[float("nan")]], [[]]),
        ([[float("inf")]], [[1]], [[]]), ([[F(1, 3)]], [[1]], [[]]),
        ([[1]], [[1]], [[True]]), ([[1]], [[1]], [[4]]),
        ([[1]], [[1], [1]], [[1], []]), ([[1]], [[1, 0]], [[]]),
        ([[1], []], [[1]], [[]]), ([], [[1]], [[]]), ([[1]], [], []),
    ]
    for args in bad:
        try:
            repair(*args, 1000)
        except ValueError:
            pass
        else:
            raise AssertionError("bad input accepted")
    try:
        # A bad value in the second row may not be lifted before checking cap.
        repair([[1], [float("inf")]], [[2]], [[]], 0)
    except RuntimeError as exc:
        assert "exceeds budget" in str(exc)
    else:
        raise AssertionError("missing preflight stop")
    try:
        repair([[1]], [[1]], [[]], 100, timeout=tiny)
    except TimeoutError:
        pass
    else:
        raise AssertionError("timeout ignored")
    try:
        repair([[tiny, high]*4], [[1]*8], [[]], 10000)
    except RuntimeError as exc:
        assert "minor bit limit" in str(exc)
    else:
        raise AssertionError("minor bit limit ignored")
    return dict(seed=77119, banks=len(cases), slope_checks=slopes, calls=calls,
                cap_stops=calls, repaired_codes=repaired, reference_ties=ties,
                invalid_stops=len(bad), streaming_banks=2, preflight_stop=True, timeout_stop=True,
                minor_bit_stop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--estimate", nargs=4, type=int, metavar=("N", "D", "M", "CUT"))
    args = parser.parse_args()
    print(json.dumps(self_test() if args.self_test else estimate(*args.estimate), sort_keys=True))


if __name__ == "__main__":
    main()
