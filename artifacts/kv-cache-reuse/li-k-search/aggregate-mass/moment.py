"""Query-independent block spectra and directed aggregate exponential bounds."""
from dataclasses import dataclass
from math import isqrt
from pathlib import Path
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "local-envelope"))
sys.path.insert(0, str(HERE.parent / "review" / "local-envelope"))
from common import T, Tickets
from geometry import DIM, I64, LEAF, LINE, aligned, integers, native_grid, unpack_codes

AMPLITUDE = 256
BINS = 32


def ceil_div(a, b):
    return -(-a // b)


def fourth_root_up(x):
    root = isqrt(isqrt(x))
    return root + (root**4 < x)


def integer_dot(a, b):
    """Exact matrix product, promoting when the uniform absolute bound requires it."""
    if not a.size or not b.size:
        return a @ b
    budget = a.shape[-1] * int(np.max(np.abs(a))) * int(np.max(np.abs(b)))
    if budget <= I64 and a.dtype != object and b.dtype != object:
        return a @ b
    return a.astype(object) @ b.astype(object)


def block_summary(words, block, cells):
    """Everything in this writer routine is local to the block currently sealed."""
    e = native_grid(words)
    k = integers(words, e)
    lo, hi = integers(np.frombuffer(block.endpoints, "<u2").reshape(2, DIM), e)
    span = hi - lo
    c = unpack_codes(block.high, 2, LEAF).astype("i8")
    if cells == 16:
        c = 4*c + unpack_codes(block.low, 2, LEAF)
    else:
        assert cells == 4
    # r = numerator / span, with zero contribution on each constant coordinate.
    assert (2*cells + 1) * 4 * max(1, int(np.abs(k).max())) < I64
    num = 2*cells*(k-lo) - (2*c+1)*span
    assert np.all(np.abs(num) <= span)
    den = np.maximum(span, 1)
    assert 2*AMPLITUDE*LEAF*max(1, int(span.max())) + LEAF*max(1, int(span.max())) <= I64
    mean = (2*AMPLITUDE*num.sum(axis=0) + LEAF*den) // (2*LEAF*den)
    approximate = (2*AMPLITUDE*num + den) // (2*den) - mean
    assert int(np.abs(approximate).max()) <= 2*AMPLITUDE
    gram = integer_dot(approximate.T, approximate)
    square = integer_dot(gram, gram)
    if DIM * int(np.abs(square).max()) <= I64:
        norm = int(np.abs(square).sum(axis=1).max())
    else:
        norm = max(sum(abs(int(x)) for x in row) for row in square)
    # sqrt(128*128) times 1/2 is the Frobenius increment in these units.
    radius = fourth_root_up(norm) + 64
    assert radius < 65536 and np.max(np.abs(mean)) <= AMPLITUDE
    return mean.astype("<i2").tobytes(), struct.pack("<H", radius)


@dataclass(frozen=True)
class Wire:
    header: bytes
    means: bytes
    radii: bytes

    def decode(self):
        magic, cells, dimension, blocks = struct.unpack_from("<4sHHI", self.header)
        assert magic == b"SM01" and cells in (4, 16) and dimension == DIM
        assert len(self.means) == 2*DIM*blocks and len(self.radii) == ceil_div(2*blocks, LINE)*LINE
        return (cells, np.frombuffer(self.means, "<i2").reshape(blocks, DIM),
                np.frombuffer(self.radii, "<u2", count=blocks))

    @property
    def size(self):
        return len(self.header) + len(self.means) + len(self.radii)


def wire(cells, data):
    header = aligned(struct.pack("<4sHHI", b"SM01", cells, DIM, len(data)))
    return Wire(header, b"".join(m for m, _ in data), aligned(b"".join(r for _, r in data)))


def ticket_bounds(tickets, scores, maxima):
    lo = tickets.floors(np.asarray(scores), maxima)
    return lo, np.minimum(T, lo+1)


def mass_at_knots(numbers, raw_proxy, native_limit, maximum, length, scale):
    """Lower/upper ticket bounds at all 33 clipped points, with one exp per row.

    Directed 160-bit enclosures for exp(-gap) come from the pinned independent
    dyadic factorization. The positive knot shift uses division by exp(-shift).
    """
    cut = [min(int(x), maximum)*scale for x in native_limit]
    top = maximum*scale
    proxy = list(map(int, raw_proxy))
    thresholds = [ceil_div(k*length, BINS) for k in range(BINS+1)]
    lcap, hcap = [], []
    bases = []
    for v, z in zip(proxy, cut):
        cap, _, _ = numbers.point(top-z)
        lcap.append(cap)
        hcap.append(min(T, cap+1))
        bases.append(numbers.point(top-v)[1:])
    last_lower = None
    upper_at_zero = None
    gains = []
    for j, threshold in enumerate(thresholds):
        _, factor_low, factor_high = numbers.point(threshold)
        current_low, current_high = [], []
        for i, (left, right) in enumerate(bases):
            if proxy[i]+threshold >= cut[i]:
                low, high = lcap[i], hcap[i]
            elif factor_low == 0:
                # A very large knot can require an absolute gap evaluation.
                tick, _, _ = numbers.point(top-proxy[i]-threshold)
                low, high = tick, min(T, tick+1)
            else:
                low = min(lcap[i], T*left // factor_high)
                high = min(hcap[i], ceil_div(T*right, factor_low))
            assert 0 <= low <= high <= T
            current_low.append(low)
            current_high.append(high)
        if j == 0:
            upper_at_zero = current_high
        else:
            old = thresholds[j-1]
            gains.append([0 if old == threshold or proxy[i]+old >= cut[i]
                          else max(0, current_high[i]-last_lower[i]) for i in range(LEAF)])
        last_lower = current_low
    return (np.array(hcap, dtype="i8"), np.array(upper_at_zero, dtype="i8"),
            np.array(gains, dtype="i8"), thresholds)


@dataclass
class Group:
    raw_proxy: tuple
    scale: int
    energy: int
    caps: np.ndarray
    bases: np.ndarray
    jumps: np.ndarray
    thresholds: tuple

    def unknown(self, seen, native_dots, norms, squared_norms=False):
        ids = np.flatnonzero(~seen)
        if not len(ids):
            return (0, 0, 0), (0, 0, 0)
        residual = self.energy
        for i in np.flatnonzero(seen):
            x = self.scale * int(native_dots[i]) - self.raw_proxy[i]
            residual -= x*x
        assert residual >= 0
        allowances = np.array([min(len(ids), residual // (t+1)**2)
                               for t in self.thresholds[:-1]], dtype=int)
        cap, base, jumps = self.caps[ids], self.bases[ids], self.jumps[:,ids]
        factors = [None]
        if norms is not None:
            factors.append(norms[ids])
            if squared_norms:
                factors.append(norms[ids].astype(object)**2)
        rowwise, aggregate = [], []
        columns = np.arange(len(ids))[None,:]
        take = columns < allowances[:,None]
        for factors_i in factors:
            largest_factor = 1 if factors_i is None else int(max(factors_i, default=0))
            wide = len(ids) * int(max(cap)) * largest_factor > I64
            if wide:
                c, b, inc = cap.astype(object), base.astype(object), jumps.astype(object)
            else:
                c, b, inc = cap, base, jumps
            if factors_i is not None:
                z = np.array(factors_i, dtype=object if wide or largest_factor>I64 else "i8")
                c, b, inc = c*z, b*z, inc*z
            simple = int(c.sum())
            if simple and np.any(take):
                ordered = np.sort(inc,axis=1)[:,::-1]
                # Each bin fits the checked array width, but the sum of all 32
                # outward increments is accumulated using unbounded integers.
                charged = sum(map(int, np.sum(ordered,axis=1,where=take,initial=0)))
            else:
                charged = 0
            rowwise.append(simple)
            aggregate.append(min(simple, int(b.sum())+charged))
        return tuple(rowwise+[0]*(3-len(rowwise))), tuple(aggregate+[0]*(3-len(aggregate)))


def group_bounds(summary, reader, maxima, q_exp):
    cells, means, radii = summary.decode()
    scale = 2*cells*AMPLITUDE
    extra_bits = scale.bit_length()-1
    assert 1 << extra_bits == scale
    numbers = Tickets(reader.grid + q_exp - extra_bits)
    out = [[] for _ in range(len(maxima))]
    for g, block in enumerate(reader.blocks):
        lo, hi = integers(np.frombuffer(block.endpoints,"<u2").reshape(2,DIM), reader.grid)
        s = hi-lo
        code = unpack_codes(block.high,2,LEAF).astype("i8")
        if cells == 16:
            assert np.all(reader.paid[g*(LEAF//4):(g+1)*(LEAF//4)])
            code = 4*code + unpack_codes(block.low,2,LEAF)
        m = means[g].astype("i8")
        for h, query in enumerate(reader.q):
            assert int(np.abs(s).max())*int(np.abs(query).max()) <= I64
            v = query*s
            p0 = scale*int(integer_dot(lo, query)) + int(integer_dot(AMPLITUDE+m, v))
            part = integer_dot(code, v)
            p = tuple(p0 + 2*AMPLITUDE*int(x) for x in part)
            cap = reader.upper[g*LEAF:(g+1)*LEAF,h]
            maxdot = int(maxima[h])
            length = max(0, max(min(int(c),maxdot)*scale - x for c,x in zip(cap,p)))
            upper, baseline, jumps, thresholds = mass_at_knots(numbers,p,cap,maxdot,length,scale)
            energy = int(radii[g])**2 * sum(int(x)**2 for x in v)
            out[h].append(Group(p,scale,energy,upper,baseline,jumps,tuple(thresholds)))
    return out
