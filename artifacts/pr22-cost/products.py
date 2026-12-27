"""Checked W4A8 products for one or both tasks. See products.md for the bounds.

Inputs borrow immutable, C-contiguous float32 arrays containing BF16 values.
There is one activation column per row. A caller owns all cache lifetimes.
"""
from ctypes import c_int
from math import isqrt
from pathlib import Path
import sys
from time import perf_counter_ns as clock

import numpy as np

# A worker has the pinned modules next to this one. Use the same originals
# directly in a source checkout so the small CPU check needs no copied files.
HERE = Path(__file__).resolve().parent
if not (HERE/"repair.py").is_file() and (HERE.parent/"tc-followup").is_dir():
    sys.path[:0] = [str(HERE.parent/d) for d in
                    ("tc-followup/calibration", "tc-overnight/shared", "tc-overnight/checks")]
import dyadic as dy
import repair


SIDES = {"first": (0,), "second": (1,), "both": (0, 1)}


def _load(path):
    def array(dtype, ndim, write=False):
        flags = ("C_CONTIGUOUS", "ALIGNED") + (("WRITEABLE",) if write else ())
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags=flags)

    lib = repair.load(path)
    raw, grid = array(np.float32, 2), array(np.float64, 2)
    ix, info = array(np.int32, 1), array(np.int32, 2)
    codes = [info, array(np.int64, 2), array(np.int64, 1)]
    lib.nearest_bf.argtypes = []
    lib.split_full.argtypes = lib.split_bf.argtypes
    lib.encode_full.argtypes = lib.encode_bf.argtypes[:-1]
    lib.widen_bf.argtypes = [raw, c_int, c_int, array(np.float64, 2, True),
                             array(np.float64, 1, True)]
    lib.approx_bf.argtypes = [c_int]*3 + [grid] + codes + [array(np.float64, 3, True)]
    lib.exact_bf.argtypes = ([c_int]*6 + [grid, c_int, info, info, ix, ix] +
                             [grid]*4 + codes + [array(np.uint64, 4, True)])
    for f in (lib.nearest_bf, lib.widen_bf, lib.split_full, lib.encode_full,
              lib.approx_bf, lib.exact_bf):
        f.restype = c_int
    tiny = np.array([0x10000], dtype=np.uint32).view(np.float32)
    if not lib.nearest_bf() or tiny.astype(np.float64)[0] != 2.**-133:
        raise ArithmeticError("Require round-to-nearest and gradual underflow")
    return lib


class _Source:
    def __init__(self, raw, peak):
        if (not isinstance(raw, np.ndarray) or raw.ndim != 2 or raw.dtype != np.float32
                or not raw.flags.c_contiguous or not raw.flags.aligned):
            raise ValueError("Require a contiguous aligned float32 BF16 matrix")
        m, k = raw.shape
        if (not 1 <= k <= 18944 or k % 16 or not 1 <= m <= 8192 or m % 64
                or (peak == 127 and m != 64)):
            raise ValueError("Unexpected projection or activation shape")
        self.raw, self.peak = raw, peak
        self.divisors = (7, 8) if peak == 7 else (127,)
        self.width = (53-(k-1).bit_length())//2
        assert k*((1 << self.width)-1)**2 < 1 << 53
        self.mx = np.empty(m, np.float64)
        self.words = np.empty((len(self.divisors), m, k), np.int8)
        self.units = np.empty((len(self.divisors), m), np.int64)
        self.hi = self.lo = self.info = self.fp = None
        self.target = None
        self.coded, self.split, self.wide, self.failed = set(), set(), set(), set()

    @property
    def nbytes(self):
        """Allocated array payload excluding the borrowed source."""
        return sum(v.nbytes for name, v in vars(self).items()
                   if isinstance(v, np.ndarray) and name != "raw")

    def prepare(self, lib, part, exact, ns):
        if part in self.coded and part in (self.split if exact else self.wide):
            return
        s = slice(None) if self.peak == 7 else slice(32*part, 32*(part+1))
        a = self.raw[s]
        start = clock()
        if exact:
            if self.hi is None:
                self.hi = np.empty(self.raw.shape, np.float64)
                self.lo = np.empty_like(self.hi)
                self.info = np.empty((len(self.raw), 3), np.int32)
            rc = lib.split_full(a, *a.shape, self.width, self.hi[s], self.lo[s],
                                self.mx[s], self.info[s])
            if rc == 1:
                # Subnormal or over two digits. The failed scan may have
                # returned early, so validate the entire requested region.
                self.failed.add(part)
                self.mx[s] = np.max(np.abs(dy.checked(a)), axis=1)
            else:
                repair.status(rc)
            self.split.add(part)
            ns["split"] += clock()-start
        else:
            if self.fp is None:
                self.fp = np.empty(self.raw.shape, np.float64)
            repair.status(lib.widen_bf(a, *a.shape, self.fp[s], self.mx[s]))
            self.wide.add(part)
            ns["widen"] += clock()-start
        if part not in self.coded:
            start = clock()
            for q, divisor in enumerate(self.divisors):
                if part in self.failed:
                    words, units, _ = dy.quantize(a.astype(np.float64), self.peak, divisor)
                    self.words[q, s], self.units[q, s] = words, units
                else:
                    step, units = repair.scales(self.mx[s], divisor)
                    self.units[q, s] = units
                    repair.status(lib.encode_full(a, step, *a.shape, self.peak,
                                                  self.words[q, s]))
            self.coded.add(part)
            ns["code"] += clock()-start


def _select(w, mask):
    m, k = w.raw.shape
    if mask is None:
        return w.words.reshape(2*m, k), w.units
    if mask in (0, (1 << (m//64))-1):
        q = int(bool(mask))
        return w.words[q], w.units[q:q+1]
    q = [(mask >> i) & 1 for i in range(m//64)]
    tile = np.arange(m//64)
    words = w.words.reshape(2, -1, 64, k)[q, tile].reshape(m, k)
    units = w.units.reshape(2, -1, 64)[q, tile].reshape(1, m)
    return words, units


def _compact(hi, lo, info):
    index = np.flatnonzero(info[:, 2])
    loc = np.full(len(hi), -1, np.int32)
    loc[index] = np.arange(len(index)) + len(hi)
    return (np.vstack((hi, lo[index])) if len(index) else hi), loc


def _ticks(v, bits):
    num, den = float(v).as_integer_ratio()
    shift = bits + 1 - den.bit_length()
    assert num >= 0 and shift >= 0
    return num << shift


def _approx_rows(sums, w, x, s, bounded):
    if bounded:
        k = w.raw.shape[1]
        wm = [_ticks(v, 133) for v in w.mx.reshape(-1, 64).max(1)]
        xm = [_ticks(v, 133) for v in x.mx[s].reshape(-1, 32).max(1)]

    def cell(t, j, total):
        center = _ticks(total, 532)
        if not bounded:
            return center, 0
        # Outward rounding in 2^-266 units for each dot, 2^-532 for each sum.
        delta = (wm[t]*xm[j]*k*k + (1 << 52)-1) >> 52
        a = (center + (1 << 39)-1) >> 39
        cross = 2*delta*(1 + isqrt(2048*(center+a)))
        return center, a + cross + 2048*delta*delta

    return [[[cell(t, j, v) for j, v in enumerate(option)] for option in tile]
            for t, tile in enumerate(sums.tolist())]


def _exact_rows(sums, e):
    return [[[(v << (532+2*e), 0) for v in option] for option in tile]
            for tile in sums.tolist()]


def _fallback(w, x, s, dots, sw, sx, report):
    """Arbitrary-width archived reference, using the same checked code dots."""
    y, e, meta = dy.exact_target(dy.checked(w.raw), dy.checked(x.raw[s]))
    m, n = y.shape
    sums = np.empty((m//64, len(sw), n//32), dtype=object)
    for q, code in enumerate(dots.reshape(len(sw), m, n)):
        z = code.astype(object)*sw[q].astype(object)[:, None]*sx.astype(object)
        err = y - z*(1 << (-48-e))
        sums[:, q] = (err*err).reshape(m//64, 64, n//32, 32).sum((1, 3))
    report.update(route="dyadic", fallback=True, unit=e, gemms=meta["exact_gemms"])
    return _exact_rows(sums, e)


class Engine:
    def __init__(self, libpath, kernel, route="repair"):
        if route not in ("repair", "compact"):
            raise ValueError("Unknown exact product route")
        self.lib, self.kernel, self.route = _load(libpath), kernel, route

    def weights(self, raw):
        return _Source(raw, 7)

    def inputs(self, raw):
        return _Source(raw, 127)

    def _short(self, w, x, s, dots, sw, sx, report):
        ns = report["ns"]
        m, k = w.raw.shape
        n, choices = len(sx), len(sw)
        start = clock()
        ai, bi = w.info, x.info[s]
        e = min(-48, int(ai[:, 0].min())+int(bi[:, 0].min()))
        # Safe even for the entire int32 range of the integer kernel.
        shift = -48-e
        bound = (1 << 31)*int(sw.max())*int(sx.max())
        if shift > 117 or (bound << shift) >= 1 << 118:
            ns["original"] += clock()-start
            raise repair.Fallback("decoded")
        a, b = int(ai[:, 2].sum()), int(bi[:, 2].sum())
        work = 2*n*a + m*b
        sparse = self.route == "repair" and 64*work <= m*n*k
        # The original product is independent of the chosen recipe. Keep the
        # digit dot grid on the weight chunk when more masks can be requested.
        # The caller owns immutable sources throughout this private service.
        reused = (choices == 1 and w.target is not None and w.target[0] is x
                  and w.target[1:] == (s, sparse))
        if reused:
            grid, ar, br = w.grid, w.ar, w.br
        else:
            if sparse:
                u, v = w.hi, x.hi[s]
                ar = br = np.empty(0, np.int32)
            else:
                u, ar = _compact(w.hi, w.lo, ai)
                v, br = _compact(x.hi[s], x.lo[s], bi)
            grid = u @ v.T
            if choices == 1:
                w.grid, w.ar, w.br, w.target = grid, ar, br, (x, s, sparse)
        report.update(route="repair" if sparse else "compact", nnz=[a, b], unit=e,
                      repair_products=work if sparse else 0, shape=[*grid.shape, k],
                      reused_target=reused)
        ns["original"] += clock()-start
        start = clock()
        digits = np.zeros((m//64, choices, n//32, 4), np.uint64)
        rc = self.lib.exact_bf(m, n, k, choices, e, int(sparse), grid, grid.shape[1],
                               ai, bi, ar, br, w.hi, w.lo, x.hi[s], x.lo[s],
                               dots, sw, sx, digits)
        if rc == 1:
            ns["losses"] += clock()-start
            raise repair.Fallback("original")
        repair.status(rc)
        sums = digits[..., 3].astype(object)
        for j in (2, 1, 0):
            sums = sums*(1 << 64) + digits[..., j]
        rows = _exact_rows(sums, e)
        ns["losses"] += clock()-start
        return rows

    def run(self, w, x, mode="exact", side="both", mask=None):
        """Rows indexed by tile, recipe, task, then (center, error) integer ticks.

        A requested mask contracts one word per row and duplicates its result
        into both recipe slots. A single requested task has task index zero.
        """
        begin = clock()
        if mode not in ("exact", "bounds", "float") or side not in SIDES:
            raise ValueError("Unknown product request")
        m, k = w.raw.shape
        if (w.peak, x.peak, x.raw.shape) != (7, 127, (64, k)):
            raise ValueError("Incompatible operands")
        if mask is not None and (type(mask) is not int or not 0 <= mask < 1 << (m//64)):
            raise ValueError("Mask outside projection")
        parts = SIDES[side]
        s = slice(32*parts[0], 32*(parts[-1]+1))
        n = 32*len(parts)
        ns = dict(split=0, widen=0, code=0, original=0, losses=0, fallback=0)
        report = dict(mode=mode, side=side, n=n, choices=1 if mask is not None else 2,
                      fallback=False, ns=ns)
        w.prepare(self.lib, 0, mode == "exact", ns)
        for part in parts:
            x.prepare(self.lib, part, mode == "exact", ns)
        start = clock()
        left, sw = _select(w, mask)
        right, sx = x.words[0, s], x.units[0, s]
        ns["packing"] = clock()-start
        start = clock()
        assert k*128*128 < 1 << 31
        if self.kernel is None:  # Portable small tests only.
            dots = left.astype(np.int32) @ right.astype(np.int32).T
        elif k <= 8192:
            dots = self.kernel.base(left, right)
        else:
            # The int8 kernel accepts k <= 8192. Every signed partial sum
            # fits int32 even under the unrestricted int8 bound above.
            dots = np.zeros((len(sw)*m, n), np.int32)
            for start_col in range(0, k, 8192):
                cols = slice(start_col, start_col+8192)
                dots += self.kernel.base(np.ascontiguousarray(left[:, cols]),
                                         np.ascontiguousarray(right[:, cols]))
        assert dots.shape == (len(sw)*m, n) and dots.dtype == np.int32
        ns["encoded"] = clock()-start
        if mode == "exact":
            try:
                if w.failed or x.failed.intersection(parts):
                    raise repair.Fallback("digits")
                rows = self._short(w, x, s, dots, sw, sx, report)
            except repair.Fallback as exc:
                start = clock()
                report["reason"] = str(exc)
                rows = _fallback(w, x, s, dots, sw, sx, report)
                ns["fallback"] = clock()-start
        else:
            start = clock()
            grid = w.fp @ x.fp[s].T
            report.update(route="fp64", shape=[m, n, k])
            ns["original"] = clock()-start
            start = clock()
            sums = np.empty((m//64, len(sw), len(parts)), np.float64)
            repair.status(self.lib.approx_bf(m, n, len(sw), grid, dots, sw, sx, sums))
            rows = _approx_rows(sums, w, x, s, mode == "bounds")
            ns["losses"] = clock()-start
        if mask is not None:
            for tile in rows:
                tile.append(tile[0].copy())
        ns["total"] = clock()-begin
        return rows, report
