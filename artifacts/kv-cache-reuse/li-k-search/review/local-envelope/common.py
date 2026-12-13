"""Independent integer/BF16 arithmetic and cold 128-byte backing ports."""
from functools import cache, lru_cache
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).resolve().parent
SUBJECT = HERE.parents[1] / "local-envelope"
CAPTURE = HERE.parents[1] / "native-screen" / "capture"
MANIFEST = "a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686"
LINE = DIM = BLOCK = 128
ROW = 256
T = 1 << 53
PREC = 160
UNIT = 1 << PREC
LIMIT = (1 << 63) - 1


def digest(b):
    return sha256(b).hexdigest()


def pad(b):
    return b + bytes((-len(b)) % LINE)


def ids_hash(ids):
    return digest(np.asarray(ids, dtype="<u4").tobytes())


def read_layer(layer):
    mb = (CAPTURE / "manifest.json").read_bytes()
    assert digest(mb) == MANIFEST
    name = f"layer-{layer:02}.npz"
    doc = json.loads(mb)["captures"][name]
    assert digest((CAPTURE / name).read_bytes()) == doc["file_sha256"]
    with np.load(CAPTURE / name, allow_pickle=False) as archive:
        data = {k: archive[k] for k in archive.files}
    for key, ar in data.items():
        assert digest(ar.tobytes()) == doc["arrays"][key]["sha256"]
    assert data["query_positions"].tolist() == [4096, 4097, 16384, 16385]
    return data


def bf_units(w):
    """Signed multiples of the smallest BF16 subnormal, using bit fields."""
    sign, magnitude = divmod(w, 32768)
    e, f = divmod(magnitude, 128)
    if e == 255:
        return None
    a = f if e == 0 else (128 + f) << (e - 1)
    return -a if sign else a


BF = tuple(bf_units(w) for w in range(65536))
VALUATIONS = np.array([-999 if v is None else
                       ((v & -v).bit_length() - 134 if v else 999)
                       for v in BF], dtype=np.int16)


def grid(words):
    v = int(VALUATIONS[words].min())
    if v == -999:
        raise ValueError("nonfinite source word")
    return 127 if v == 999 else v


@cache
def word_table(e):
    step = 1 << (133 + e)
    return np.array([v // step if v is not None and v % step == 0 and abs(v // step) <= LIMIT
                     else -LIMIT - 1 for v in BF], dtype=np.int64)


def decode(words, e):
    values = word_table(e)[words]
    assert not np.any(values == -LIMIT - 1)
    return values


def native_word(v):
    s, a = (32768, -v) if v < 0 else (0, v)
    if a < 128:
        return s + a
    shift = a.bit_length() - 8
    assert a == ((a >> shift) << shift)
    return s + 128 * (shift + 1) + (a >> shift) - 128


def sqnorms(rows, axis=1):
    limit = rows.shape[axis] * int(np.abs(rows).max())**2
    if limit <= LIMIT:
        return (rows * rows).sum(axis=axis).astype(object)
    a = rows.astype(object)
    return (a * a).sum(axis=axis)


def integer_dot(keys, q):
    assert int(np.abs(keys).max()) * int(np.abs(q).sum(axis=1).max()) < LIMIT
    return keys @ q.T


def pack(code, width):
    bits = ((code[..., None] >> np.arange(width)) & 1).astype(np.uint8)
    return np.packbits(bits, bitorder="little").tobytes()


def unpack(wire, width, rows):
    bits = np.unpackbits(np.frombuffer(wire, np.uint8), bitorder="little")
    assert len(bits) == rows * DIM * width
    return bits.reshape(rows, DIM, width) @ (1 << np.arange(width, dtype=np.uint8))


class Port:
    """Read-only backing, charging distinct physical line addresses."""
    def __init__(self, wire):
        assert len(wire) % LINE == 0
        self._wire = memoryview(wire)
        self.lines = set()

    def read(self, start, size):
        assert start >= 0 and size >= 0 and start + size <= len(self._wire)
        self.lines.update(range(start // LINE, (start + size + LINE - 1) // LINE))
        return bytes(self._wire[start:start + size])

    @property
    def charged(self):
        return LINE * len(self.lines)


class Source:
    """Original K and V are separately aligned, addressed by chronological ID."""
    def __init__(self, key_wire, value_wire, n):
        self.k, self.v = Port(key_wire), Port(value_wire)
        self.n = n
        self.seen = {}
        self.bought_v = {}

    def row(self, i):
        i = int(i)
        assert 0 <= i < self.n
        if i not in self.seen:
            self.seen[i] = np.frombuffer(self.k.read(ROW * i, ROW), "<u2")
        return self.seen[i]

    def values(self, ids):
        out = []
        for i in map(int, ids):
            assert 0 <= i < self.n
            if i not in self.bought_v:
                self.bought_v[i] = self.v.read(ROW * i, ROW)
            out.append(self.bought_v[i])
        return b"".join(out)

    def tail(self, pool):
        return np.array([self.row(i) for i in range(pool, self.n)])


def directed_product(a, b):
    return (a[0] * b[0] // UNIT, -(-a[1] * b[1] // UNIT))


def base_factor(e):
    """Prove one dyadic exp factor by rational alternating Taylor sums."""
    # Split off squarings until the reduced magnitude is at most one.
    squarings = max(0, e)
    shift = 2 * (PREC + e - squarings) - 7
    ratio = Fraction(2) ** shift
    k = isqrt(ratio.numerator // ratio.denominator)
    exact = k*k*ratio.denominator == ratio.numerator
    left = Fraction(k, UNIT)
    right = Fraction(k + int(not exact), UNIT)
    assert 0 <= left <= right <= 1
    lo, hi = Fraction(1), Fraction(1)
    tlo, thi = Fraction(1), Fraction(1)
    j = 0
    while True:
        j += 1
        tlo *= -right / j
        thi *= -left / j
        lo += tlo
        hi += thi
        if j % 2 and abs(thi) + abs(tlo) <= Fraction(1, UNIT):
            # S_odd(right) is lower, S_even(left) is upper.
            upper = hi - thi
            break
    result = (int(lo * UNIT), -int((-upper * UNIT) // 1))
    assert 0 <= result[0] <= result[1] <= UNIT
    for _ in range(squarings):
        result = directed_product(result, result)
    return result


class Tickets:
    """Bound exp(-gap * 2^e / sqrt(128)) by binary factorization."""
    def __init__(self, e):
        base = base_factor(e)
        self.tables = []
        for _ in range(8):
            a = [(UNIT, UNIT)]
            for _ in range(255):
                a.append(directed_product(a[-1], base))
            self.tables.append(a)
            base = directed_product(a[255], base)
        self.point = lru_cache(maxsize=300000)(self._point)

    def _point(self, gap):
        if gap <= 0:
            return T, UNIT, UNIT
        interval = (UNIT, UNIT)
        j = 0
        while gap:
            gap, digit = divmod(gap, 256)
            if digit:
                interval = directed_product(interval, self.tables[j][digit])
            j += 1
        low, high = interval
        tick = low >> (PREC - 53)
        assert tick == high >> (PREC - 53)
        return tick, low, high

    def floors(self, scores, maximum):
        # Python subtraction avoids int64 wraparound before taking the gap.
        r = np.empty(scores.shape, dtype=np.int64)
        for h, top in enumerate(maximum):
            m = int(top)
            r[:, h] = [self.point(m - int(x))[0] for x in scores[:, h]]
        return r


def tape(layer, n, pool):
    """Store mark-1 in a real, contiguous 53-bit tape. Decode the charged bytes."""
    original = np.array([int(digest(f"local-envelope-v1/{layer}/{n}/{i}".encode())[:16], 16) >> 11
                         for i in range(pool)], dtype="<u8")
    bits = np.unpackbits(original.view("u1").reshape(pool, 8), axis=1, bitorder="little")[:, :53]
    raw = pad(np.packbits(bits, bitorder="little").tobytes())
    port = Port(raw)
    recovered = np.unpackbits(np.frombuffer(port.read(0, len(raw)), "u1"), bitorder="little")[:pool*53]
    words = np.pad(recovered.reshape(pool, 53), ((0, 0), (0, 11)))
    marks = np.packbits(words, axis=1, bitorder="little").copy().view("<u8").reshape(pool) + 1
    assert np.array_equal(original + 1, marks)
    return marks.astype(np.int64), port.charged, digest(raw)


def dumps(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
