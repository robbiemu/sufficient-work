"""Small CPU replays against direct integer reference products."""
import argparse
import json

import numpy as np

from products import Engine, SIDES
import dyadic as dy


def _reference(w, x):
    # Exact BF16 lattice integers. No digit split, floating GEMM or compiled
    # reconstruction enters the target. Use the archived reference quantizer.
    lift = np.frompyfunc(lambda v: int(float(v)*2.**133), 1, 1)
    target = lift(w) @ lift(x).T
    qx, sx, _ = dy.quantize(dy.checked(x), 127, 127)
    cells = []
    for divisor in (7, 8):
        qw, sw, _ = dy.quantize(dy.checked(w), 7, divisor)
        dots = qw.astype(np.int64) @ qx.astype(np.int64).T
        z = dots.astype(object)*sw.astype(object)[:, None]*sx.astype(object)
        cells.append((target-z*(1 << 218))**2)
    return np.stack(cells, axis=1)


def _table(w, x):
    sq = _reference(w, x)
    return sq.reshape(-1, 64, 2, 2, 32).sum((1, 4)).tolist()


def _check_codes(a):
    for q, divisor in enumerate(a.divisors):
        words, units, _ = dy.quantize(dy.checked(a.raw), a.peak, divisor)
        assert np.array_equal(a.words[q], words)
        assert np.array_equal(a.units[q], units)
    if not a.failed:
        back = np.ldexp(np.ldexp(a.hi, a.info[:, 1, None])+a.lo, a.info[:, 0, None])
        assert np.array_equal(a.raw, back)


def _compare(engine, w, x, table, side, mask, modes):
    reports = {}
    centers = {}
    for mode in modes:
        rows, report = engine.run(w, x, mode, side, mask)
        json.dumps(report, allow_nan=False)
        times = report["ns"]
        assert sum(v for k, v in times.items() if k != "total") <= times["total"]
        assert report["n"] == 32*len(SIDES[side])
        assert report["choices"] == (2 if mask is None else 1)
        assert len(rows) == len(table)
        for i, tile in enumerate(rows):
            assert len(tile) == 2 and (mask is None or tile[0] == tile[1])
            for q, opt in enumerate(tile):
                recipe = q if mask is None else (mask >> i) & 1
                for task, (center, err) in zip(SIDES[side], opt, strict=True):
                    assert type(center) is int and type(err) is int and min(center, err) >= 0
                    if mode != "bounds":
                        assert err == 0
                    if mode != "float":
                        assert abs(center-table[i][recipe][task]) <= err
        reports[mode] = report
        centers[mode] = [c for tile in rows for opt in tile for c, _ in opt]
    if "bounds" in modes and "float" in modes:
        assert centers["bounds"] == centers["float"]
    return reports


def _cases():
    rng = np.random.default_rng(20261227)
    z = np.zeros((64, 16), np.float32)
    yield "zero", z, z.copy(), "repair"
    w, x = z.copy(), z.copy()
    w[0, :2], x[32, 1] = (8, 1), 127
    assert _table(w, x) == [[[0, (127*73)**2 << 514], [0, 0]]]
    yield "equal first prices", w, x, "repair"
    w, x = z.copy(), z.copy()
    w[0, :6] = [7, .5, -1.5, 2.5, 3.5, -6.5]
    w[1:5, 0] = np.array([17.5, 24.5, 20, 28])*2.**-24
    x[:, :6] = [127, -.5, 1.5, -2.5, -3.5, 126.5]
    yield "ties", w, x, "repair"
    for dense in (False, True):
        w = rng.integers(-12, 13, size=(128, 64)).astype(np.float32)
        x = rng.integers(-60, 61, size=(64, 64)).astype(np.float32)
        for a in (w, x):
            if dense:
                a[:, ::2] = np.ldexp(a[:, ::2], -26)
            a[0, 0] = -2.**-26
            a[1, 0] = 2.**-23
        yield "mixed tails", w, x, "compact" if dense else "repair"
    yield "four limbs", np.full_like(z, -2.**64), np.ones_like(z), "repair"
    for name, small, large, reason in [
            ("subnormal", 2.**-133, 2.**-133, "digits"),
            ("wide spread", 2.**-100, 1., "digits"),
            ("large shift", 2.**-90, 2.**-90, "decoded"),
            ("lift overflow", 2.**72, 2.**72, "original"),
            ("BF16 maximum", 255*2.**120, 255*2.**120, "original")]:
        w = np.full_like(z, large)
        w[:, 0] = small
        yield name, w, -w, reason


def _domain(engine):
    z = np.zeros((64, 16), np.float32)
    for val in (.1, 2.**-140, np.inf, np.nan):
        for mode in ("exact", "bounds"):
            bad = z.copy()
            bad[-1, -1] = val
            try:
                engine.run(engine.weights(bad), engine.inputs(z), mode)
            except (ArithmeticError, ValueError):
                pass
            else:
                raise AssertionError((mode, val))
    for a in (z.T, z.astype(float), z[:, ::2], z[:32], np.zeros((64, 17), np.float32)):
        try:
            engine.weights(a)
        except ValueError:
            pass
        else:
            raise AssertionError(a.shape)
    for mask in (-1, 2, True, 1.5):
        try:
            engine.run(engine.weights(z), engine.inputs(z), mask=mask)
        except ValueError:
            pass
        else:
            raise AssertionError(mask)


def _wide(path, kernel):
    # One repeated pair of rows suffices for a full-width test. The maximum
    # code product exceeds 2^24. Change coordinates on both sides of cuts.
    widths = []

    class Checked:
        def base(self, left, right):
            assert left.flags.c_contiguous and right.flags.c_contiguous
            widths.append(left.shape[1])
            if kernel is None:
                return left.astype(np.int32) @ right.astype(np.int32).T
            return kernel.base(left, right)

    engine = Engine(path, Checked())
    a = np.full((1, 18944), 7, np.float32)
    b = np.full_like(a, 127)
    a[0, [8191, 8192, 16383, 16384]] = [-3.5, -7, 2.**-22, 3]
    b[0, [8191, 8192, 16383, 16384]] = [127, -127, -2.**-24, 126]
    ref = _reference(a, b)[0, :, 0]
    table = [[[v*2048]*2 for v in ref]]
    w = engine.weights(np.repeat(a, 64, axis=0))
    x = engine.inputs(np.repeat(b, 64, axis=0))
    reports = _compare(engine, w, x, table, "second", None, ("exact", "bounds"))
    assert widths == [8192, 8192, 2560]*2
    assert reports["exact"]["route"] == "repair"
    assert w.width == 19 and x.coded == {1}
    assert int(w.words[0, 0].astype(np.int64) @ x.words[0, 32]) > 1 << 24


def _vary_exponents(engine):
    rng = np.random.default_rng(271216)
    for i in range(20):
        k = int(rng.choice([16, 32, 48, 80, 128]))

        def sample():
            q = rng.integers(-255, 256, size=(64, k))
            high = int(rng.integers(-50, 50))
            shift = high - rng.integers(0, (i % 7)*8 + 1, size=q.shape)
            return np.ldexp(q, shift).astype(np.float32)

        a, b = sample(), sample()
        modes = ("exact", "bounds", "float")
        _compare(engine, engine.weights(a), engine.inputs(b), _table(a, b),
                 "both", None, modes[::-1] if i % 2 else modes)


def run(libpath, kernel=None):
    engine = Engine(libpath, kernel)
    compact = Engine(libpath, kernel, "compact")
    _domain(engine)
    cases = 0
    for name, raw, inputs, expected in _cases():
        cases += 1
        ref = _table(raw, inputs)
        w, x = engine.weights(raw), engine.inputs(inputs)
        initial = w.nbytes + x.nbytes
        reports = _compare(engine, w, x, ref, "both", None, ("exact", "bounds", "float"))
        report = reports["exact"]
        assert report.get("reason", report["route"]) == expected, (name, report)
        assert report["fallback"] == (expected in ("digits", "decoded", "original"))
        _check_codes(w)
        _check_codes(x)
        after = w.nbytes + x.nbytes
        assert after > initial
        for side in ("first", "second"):
            reports = _compare(engine, w, x, ref, side, None, ("bounds", "exact"))
            for data in reports.values():
                assert all(data["ns"][k] == 0 for k in ("code", "split", "widen"))
        assert after == w.nbytes + x.nbytes
        if name == "mixed tails":
            for side in SIDES:
                for mask in range(4):
                    _compare(engine, w, x, ref, side, mask, ("float", "bounds", "exact"))
                forced = _compare(compact, w, x, ref, side, None, ("exact",))
                assert forced["exact"]["route"] == "compact"
            # Fresh bounded screen, then a masked exact price on one side.
            w, x = engine.weights(raw), engine.inputs(inputs)
            _compare(engine, w, x, ref, "second", None, ("bounds",))
            assert x.coded == {1} and not x.split
            reply = _compare(engine, w, x, ref, "second", 2, ("exact",))
            assert x.split == {1} and reply["exact"]["ns"]["code"] == 0
            _compare(engine, w, x, ref, "both", None, ("exact", "bounds"))
            _check_codes(x)
            for i in range(2):
                piece = engine.weights(raw[64*i:64*(i+1)])
                _compare(engine, piece, x, [ref[i]], "both", None, ("exact", "bounds"))
    _vary_exponents(engine)
    _wide(libpath, kernel)
    return dict(small_cases=cases, varied=20, wide_k=18944, kernel="i8mm" if kernel else "numpy")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library")
    parser.add_argument("--i8mm", action="store_true")
    args = parser.parse_args()
    kernel = None
    if args.i8mm:
        from int_products import Kernels
        kernel = Kernels()
    print(json.dumps(run(args.library, kernel), sort_keys=True))
