"""Causal writer. All index streams start on 128-byte boundaries."""
from dataclasses import dataclass

import numpy as np

from calibrate import BASE, PHASE, PHASES, unpack
from inputs import decode, iv, prior
from support import lattice

LINE, ROW, DIM = 128, 256, 128
align = prior.align


class Unsupported(ArithmeticError):
    """The raw backing remains usable when a projected format cannot be certified."""


def check(condition, reason):
    if not condition:
        raise Unsupported(reason)


def layout(n):
    # One aligned frontier of a chronological binary forest. A large partial
    # page is carried into the exact suffix rather than padded into the pool.
    visible = max(0, n - 64)
    width = 1 << max(2, (visible.bit_length() - 1) // 2 - 4)
    page = max(128, width)
    return visible // page * page, width, page


def up16(values):
    with np.errstate(over="ignore"):
        rounded = values.astype("<f2")
        result = np.where(rounded < values, np.nextafter(rounded, np.float16(np.inf)), rounded)
    check(np.all(np.isfinite(result) & (result >= values)), "FP16 support range")
    return result


def dot_bounds(left, right):
    """Enclose every row-pair dot. Inputs have at most 128 columns.

    The endpoints allow arbitrary ordinary binary64 FMA or multiply/add
    reduction trees. The second product bounds absolute conditioning.
    """
    assert left.shape[1] == right.shape[1] <= DIM
    dot = left @ right.T
    mag = np.abs(left) @ np.abs(right).T
    # 2^-41 exceeds four times gamma_(2*128). The additive floor
    # covers a whole reduction of underflow errors, including gradual
    # underflow in the magnitude estimate.
    err = iv.up(mag * 2.**-41 + 2.**-900)
    check(np.isfinite(err).all() and np.isfinite(dot).all(), "dot overflow")
    return iv.down(dot - err), iv.up(dot + err)


def exact_project(words, basis):
    """The integer lattice test precedes any use of the fast contraction."""
    x = decode(words)
    try:
        grid, exponent = lattice(x)
    except (AssertionError, OverflowError) as exc:
        raise Unsupported("BF16 grid range") from exc
    peak = int(np.abs(grid).max()) * int(np.abs(basis.astype("i8")).max()) * DIM
    check(exponent >= -31 and peak < 2**53, "projection lattice range")
    d = x @ (basis.astype(float).T / 4096.)
    check(np.isfinite(d).all() and (np.abs(d) < 512.).all(), "rail range")
    return d, float(np.max(np.abs(x)))


def pack(codes, sizes):
    """Independent row bit strings in little bit order, no cross-line rows."""
    take = np.repeat(np.arange(DIM), sizes)
    offsets = np.arange(len(take)) - np.repeat(np.cumsum(sizes) - sizes, sizes)
    bits = (codes[:, take] >> offsets.astype("u1")) & 1
    return np.packbits(bits, axis=1, bitorder="little")


def unpack_codes(wire, sizes):
    starts = np.cumsum(sizes) - sizes
    result = np.zeros((len(wire), DIM), "u1")
    for j in range(7):
        use = sizes > j
        off = starts[use] + j
        result[:, use] |= ((wire[:, off // 8] >> (off % 8).astype("u1")) & 1) << j
    return result


def encode(d, rails, bits):
    """Fit both refinements, then certify the actually serialized cells."""
    low, high = rails[:, 0].astype(float) / 64., rails[:, 1].astype(float) / 64.
    span = high - low
    scale = np.maximum(span, 2.**-20)
    fraction = (d - low[:, None]) / scale[:, None]
    codes = np.minimum(np.maximum(0., np.floor(np.ldexp(fraction, bits[1]))),
                       (1 << bits[1]) - 1).astype("u1").reshape(-1, DIM)
    extra = (bits[1] - bits[0]).astype("u1")
    high_codes = codes >> extra
    wires = (pack(high_codes, bits[0]), pack(codes, extra.astype(int)))
    decoded = unpack_codes(wires[0], bits[0])
    radii = []
    for t in range(2):
        if t:
            decoded = (decoded << extra) | unpack_codes(wires[1], extra.astype(int))
        labels = decoded.reshape(d.shape).astype(float)
        step = np.ldexp(span, -bits[t])
        this_low = low[:, None] + labels * step[:, None]
        mid = this_low + .5 * step[:, None]
        check(np.all((this_low <= d) & (d <= this_low + step[:, None])), "cell membership")
        # Both the midpoint and the step are exact. Zero-span coordinates
        # contribute zero to the normalized residual and to every live radius.
        residual = iv.up(np.abs(d - mid))
        normalized = iv.up(np.divide(residual, .5 * step[:, None],
                                     out=np.zeros_like(residual), where=step[:, None] > 0))
        normalized = np.where(step[:, None] == 0., 0., normalized)
        radii.append(up16(iv.norm_bounds(normalized)[1].max(axis=1)))
    check(np.array_equal(codes, decoded), "cell wire mismatch")
    return wires, np.stack(radii, axis=1)


def summarize(delta, phase, width):
    a, g, pi = (phase[k].astype(float) for k in ("a", "g", "pi"))
    norms = iv.norm_bounds(iv.up(np.abs(delta) * g).reshape(-1, 4, 32))[1]
    projection = dot_bounds(delta, a)[1]
    tilt = iv.positive_sum_bounds(iv.up(norms[:, None] * pi))[1]
    support = iv.up(projection + tilt)
    data = np.concatenate((norms, support), axis=1).reshape(-1, width, 8)
    return up16(data.max(axis=1))


def publish(words, begin, base, phases, width, page):
    """One segment. In the very first region the exact sink is excluded."""
    d, peak = exact_project(words, base["basis"])
    if begin == 0:
        d[0] = d[1]
    block = d.reshape(-1, page, DIM)
    rails = np.stack((np.floor(block.min(axis=1)*64.), np.ceil(block.max(axis=1)*64.)), axis=1)
    check((rails >= -32768).all() and (rails <= 32767).all(), "rounded rail range")
    rails = rails.astype("<i2")
    # The common denominator of projected coordinates and center is at most
    # 2^43 and all magnitudes after subtraction are strictly below 2^10.
    center = rails.astype(float).sum(axis=1) / 128.
    delta = (block - center[:, None]).reshape(-1, DIM)
    bits = base["bits"].astype(int)
    stages, balls = encode(block, rails, bits)
    nodes = {p: summarize(delta, phase, width) for p, phase in phases.items()}
    return peak, rails, balls, stages, nodes


def changed(old, new):
    """Charge dirty 128-byte lines, including any read-modify-write boundary."""
    if new == old:
        return 0, 0
    return LINE * int(old % LINE != 0), align(new) - old // LINE * LINE


@dataclass
class Writer:
    """Reference append-only writer. Arrays are wire-equivalent logical extents."""
    capacity: int
    bank: bytes
    targets: tuple

    def __post_init__(self):
        self.base, records = unpack(self.bank)
        self.phases = {p: records[PHASES.index(p)] for p in self.targets}
        assert self.targets and len(self.phases) == len(self.targets)
        self.k = np.empty((self.capacity, DIM), "<u2")
        self.v = np.empty_like(self.k)
        self.n = self.m = self.width = self.page = 0
        self.max_k = self.max_v = 0.
        self.rails = np.empty((self.capacity // 128, 2, DIM), "<i2")
        self.balls = np.empty((self.capacity // 128, 2), "<f2")
        self.stages = [np.empty((self.capacity, 32), "u1") for _ in range(2)]
        self.nodes = {p: np.empty((self.capacity // 4, 8), "<f2") for p in self.phases}
        self.seals = []
        self.disabled = None

    def append(self, keys, values):
        """Append a chronological batch. Call once per seal, or once per row."""
        assert keys.shape == values.shape == (len(keys), DIM)
        assert keys.dtype == values.dtype == np.dtype("<u2")
        assert ((keys & 0x7f80) != 0x7f80).all() and ((values & 0x7f80) != 0x7f80).all()
        n = self.n + len(keys)
        assert self.n < n <= self.capacity
        self.k[self.n:n], self.v[self.n:n] = keys, values
        self.n = n
        m, width, page = layout(n)
        if m == self.m or self.disabled:
            return
        old, prev = self.m, self.width
        rebuild = old > 0 and self.page != page
        combine = old > 0 and prev != width and not rebuild
        assert m > old and width >= prev
        begin = 0 if rebuild else old
        # All completed seals keep one descriptor and the common norm.
        phase_count = len(self.phases)
        bank_B = BASE.itemsize + phase_count * PHASE.itemsize
        node_start = 0 if combine else begin
        ar, aw = changed(node_start // width * 16, m // width * 16)
        br, bw = changed(begin // page * 4, m // page * 4)
        at = dict(pool=m, visible=n, old_pool=old, width=width, page=page,
                  combine=combine, rebuild=rebuild, phase_count=phase_count,
                  calibration_write_B=bank_B * int(old == 0), calibration_read_B=bank_B,
                  descriptor_read_B=LINE * int(old > 0), descriptor_write_B=LINE,
                  norm_read_B=LINE * int(old > 0), norm_write_B=LINE,
                  old_node_read_B=(align(old // prev * 16) if combine else ar) * phase_count,
                  node_write_B=aw * phase_count, ball_read_B=br, ball_write_B=bw,
                  rail_write_B=(m-begin)//page*512, prefix_write_B=(m-begin)*64,
                  rebuild_K_B=old * ROW if rebuild else 0,
                  unfused_new_K_B=(m-old)*ROW, unfused_new_V_B=(m-old)*ROW)
        self.seals.append(at)
        try:
            peak, rails, balls, stages, nodes = publish(self.k[begin:m], begin, self.base,
                                                       self.phases, width, page)
            self.max_v = max(self.max_v, float(iv.norm_bounds(decode(self.v[old:m]))[1].max()))
            self.max_k = max(self.max_k, peak)
            self.rails[begin // page:m // page] = rails
            self.balls[begin // page:m // page] = balls
            for t in range(2):
                self.stages[t][begin:m] = stages[t]
            for p, part in nodes.items():
                plane = self.nodes[p]
                if combine:
                    plane[:old // width] = plane[:old // prev].reshape(-1, width // prev, 8).max(axis=1)
                plane[begin // width:m // width] = part
        except Unsupported as exc:
            # Keep the conservative full attempted seal bill on a range exit.
            self.disabled = at["disabled"] = str(exc)
        self.m, self.width, self.page = m, width, page

    def lifecycle(self):
        def total(seq):
            return sum(sum(at[key] for key in seq) for at in self.seals)
        write = total(["calibration_write_B", "descriptor_write_B", "rail_write_B",
                       "ball_write_B", "prefix_write_B", "node_write_B"])
        read = total(["calibration_read_B", "descriptor_read_B", "old_node_read_B",
                      "ball_read_B", "rebuild_K_B"])
        norm = total(["norm_read_B", "norm_write_B"])
        raw = self.n * ROW
        fused = 2 * raw + write + read + norm
        extra = total(["unfused_new_K_B", "unfused_new_V_B"])
        return dict(raw_K_append_B=raw, raw_V_append_B=raw, index_write_B=write,
                    index_read_B=read, common_norm_B=norm, fused_B=fused,
                    unfused_B=fused + extra, seals=self.seals.copy())
