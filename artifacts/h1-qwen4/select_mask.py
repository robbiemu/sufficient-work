"""Certified shared masks for supplied sign tables. All rows and the table are charged."""

import ctypes
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
from pathlib import Path
from time import perf_counter_ns

import gmpy2
import numpy as np

BETA_DEN = 4096
LIB = Path(__file__).resolve().with_name("greedy.so")


def log_bounds(num, den, terms):
    """Positive atanh series with a geometric remainder, 1 <= num/den <= 2."""
    v = Fraction(num - den, num + den)
    if not 0 <= v <= Fraction(1, 3):
        raise ArithmeticError("bad reduction")
    power = 2 * terms + 1
    partial = 2 * sum(v**k / k for k in range(1, power, 2))
    return partial, partial + 2 * v**power / (power * (1 - v * v))


def floor_root(x):
    return isqrt(x.numerator // x.denominator)


@dataclass(frozen=True)
class Scale:
    q: int
    limit: int
    beta: int


def scale(m, d):
    """Q, floor(Q lambda), floor(4096 lambda), with no floating logarithm."""
    if not (1 <= m <= 16384 and 1 <= d <= 512):
        raise ValueError("bank outside finite implementation")
    n = 4 * int(m) * int(d)
    k = n.bit_length() - 1

    def parameters(x):
        q = 32 * d + floor_root(x * (32 * d) ** 2) + 1
        return Scale(q, floor_root(x * q**2), floor_root(x * BETA_DEN**2))

    terms = 24
    while True:
        lo, hi = [2 * (k * a + b) for a, b in zip(log_bounds(2, 1, terms), log_bounds(n, 1 << k, terms))]
        p = parameters(lo)
        if p == parameters(hi) and 0 <= hi - Fraction(p.beta, BETA_DEN) ** 2 <= Fraction(1, 8):
            return p
        terms *= 2


def exact_row(row, q):
    # Decode raw words in units of 2^-149 even if arithmetic flushes subnormals.
    ints = []
    for bits in row.view(np.uint32).tolist():
        exp = (bits >> 23) & 255
        frac = bits & 0x7FFFFF
        n = ((frac | 0x800000) << (exp - 1)) if exp else frac
        ints.append(-n if bits >> 31 else n)
    norm2 = sum(x * x for x in ints)
    if not norm2:
        return [0] * len(ints)
    return [(-1 if x < 0 else 1) * isqrt((q * x) ** 2 // norm2) for x in ints]


def rounded(x, q):
    """Fast binary64 enclosure for binary32 data, then exact integer resolution of near ties."""
    if x.dtype != np.float32 or not np.isfinite(x).all() or x.shape[1] > 512 or not 0 < q <= 2**20:
        raise ValueError("bad input")
    y = x.astype(np.float64)
    norms = np.sqrt((y * y).sum(axis=1, keepdims=True))
    y *= q
    y /= np.where(norms == 0, 1.0, norms)
    close = (y != 0) & (np.abs(y - np.rint(y)) <= 2**-20)
    raw = x.view(np.uint32) & 0x7FFFFFFF
    tiny = (raw != 0) & (raw < 0x800000)
    ambiguous = np.flatnonzero((close | tiny).any(axis=1))
    result = y.astype(np.int32, order="C")
    for i in ambiguous:
        result[i] = exact_row(x[i], q)
    return result, len(ambiguous)


def load_greedy():
    func = ctypes.CDLL(str(LIB)).greedy
    array = np.ctypeslib.ndpointer
    it = ctypes.c_int
    func.argtypes = [
        it,
        it,
        array(dtype=np.int8, ndim=2, flags="C_CONTIGUOUS"),
        array(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS"),
        it,
        it,
        it,
        array(dtype=np.int8, ndim=1, flags="C_CONTIGUOUS"),
    ]
    func.restype = it
    return func


def coordinate(func, table, r, params):
    m, d = r.shape
    if table.shape != (d, d) or not (1 <= m <= 16384 and 1 <= d <= 512):
        raise ValueError("invalid dimensions")
    signs = np.empty(d, np.int8)
    status = func(m, d, table, r, params.q, params.beta, BETA_DEN, signs)
    if status != 0:
        raise ArithmeticError(f"greedy rejected input, code {status}")
    return signs


class Packed:
    """One degree-one request. Each signed column is a base-2^32 integer."""

    def __init__(self, table, q):
        d = self.d = len(table)
        if d * q >= 1 << 31:
            raise ArithmeticError("packing width too small")
        ones = gmpy2.mpz.from_bytes(b"\x01\x00\x00\x00" * d, "little")
        self.bias = ones << 31
        self.columns = tuple(
            gmpy2.mpz.from_bytes(row.tobytes(), "little") - ones
            for row in np.ascontiguousarray(table.T + 1, dtype="<u4")
        )

    def __call__(self, signed):
        # Convert once per vector. Each multiply acts on all output positions.
        from operator import mul

        raw = bytearray()
        for row in signed:
            total = sum(map(mul, self.columns, row.tolist()), self.bias)
            raw.extend(total.to_bytes(4 * self.d, "little"))
        unsigned = np.frombuffer(raw, "<u4").reshape(signed.shape)
        return (unsigned ^ np.uint32(1 << 31)).view("<i4")


class Dense:
    """Control. All partial sums are integers below 2^31 in binary64."""

    def __init__(self, table, q):
        self.transpose = table.T.astype(np.float64)

    def __call__(self, signed):
        return (signed.astype(np.float64) @ self.transpose).astype(np.int32)


def sign_text(s):
    if not ((s == 1) | (s == -1)).all():
        raise ValueError("invalid signs")
    return "".join("+" if z == 1 else "-" for z in s)


def select(table, x, func, method="packed", seed=104729):
    """Return one checked mask, with a complete log of attempts. Random is a single draw."""
    start = perf_counter_ns()
    m, d = x.shape
    if method not in ("packed", "dense", "greedy", "random", "random_dense"):
        raise ValueError(method)
    if (
        table.shape != (d, d)
        or table.dtype != np.int8
        or not table.flags.c_contiguous
        or not ((table == 1) | (table == -1)).all()
    ):
        raise ValueError("need the actual contiguous sign table")
    params = scale(m, d)
    r, exact = rounded(x, params.q)
    prepared = perf_counter_ns()
    query = (Packed if method in ("packed", "random") else Dense)(table, params.q)
    installed = perf_counter_ns()
    attempts, active = [], []
    fallback = False
    budget = (m + d - 1) // d

    def test(signs, kind):
        begin = perf_counter_ns()
        z = query(r * signs)
        peaks = np.max(np.abs(z), axis=1)
        failures = np.flatnonzero(peaks > params.limit - d)
        attempts.append(
            dict(
                kind=kind,
                signs=sign_text(signs),
                peak=int(peaks.max()),
                failures=len(failures),
                active=active.copy(),
                query_ns=perf_counter_ns() - begin,
            )
        )
        return failures

    if method == "greedy":
        signs = coordinate(func, table, r, params)
        failures = test(signs, "full")
    elif method.startswith("random"):
        signs = (1 - 2 * np.random.default_rng(seed).integers(0, 2, d)).astype(np.int8)
        failures = test(signs, "single")
    else:
        signs = np.ones(d, dtype=np.int8)
        failures = test(signs, "plain")
        for _ in range(3):
            if not len(failures):
                break
            if set(active).intersection(failures):
                raise ArithmeticError("a protected row failed")
            active.extend(failures[:budget].tolist())
            signs = coordinate(func, table, r[active], params)
            failures = test(signs, "repair")
        if len(failures):
            fallback = True
            signs = coordinate(func, table, r, params)
            failures = test(signs, "fallback")
    if len(failures) and not method.startswith("random"):
        raise ArithmeticError("uncertified deterministic output")
    end = perf_counter_ns()
    return dict(
        method=method,
        m=m,
        d=d,
        **vars(params),
        exact_rows=exact,
        attempts=attempts,
        fallback=fallback,
        passed=not len(failures),
        prepare_ns=prepared - start,
        setup_ns=installed - prepared,
        total_ns=end - start,
    )
