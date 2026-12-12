"""Packed static chain summaries for an append-only binary forest. Run from repo root."""
from bisect import bisect_right
from functools import lru_cache
from pathlib import Path
import struct
import sys

import numpy as np

DYADIC = Path(__file__).resolve().parents[2] / "rolling-pilots/length-scaled-regions/dyadic"
sys.path.insert(0, str(DYADIC))
from terminal import _slow_coefficient, fp32_word

DIMENSION = 128
LINE = 128
GRID = 4096
ETA_DENOMINATOR = 64
BF_UNIT = 1 << 133
FP_UNIT = 1 << 149
ROOT_DESC = struct.Struct("<7Q")
SNAPSHOT = struct.Struct("<QQ")
SOURCE_ROW = np.dtype([("key", "<u2", 128), ("value", "<u2", 128)])
RECORD = np.dtype([("count", "<u4"), ("key", "<u2", 128), ("mean", "<u4", 128)])
nearest = lru_cache(maxsize=262144)(fp32_word)
coefficient = lru_cache(maxsize=131072)(_slow_coefficient)


def bf_units(word):
    word = int(word)
    exponent, fraction = divmod(word & 0x7fff, 128)
    if exponent == 255:
        raise ValueError("a native input word must be finite")
    magnitude = (128 + fraction) << (exponent - 1) if exponent else fraction
    return -magnitude if word >> 15 else magnitude


def fp_units(word):
    word = int(word)
    exponent, fraction = divmod(word & 0x7fffffff, 1 << 23)
    if exponent == 255:
        raise ValueError("a stored summary mean must be finite")
    magnitude = ((1 << 23) + fraction) << (exponent - 1) if exponent else fraction
    return -magnitude if word >> 31 else magnitude


cached_fp_units = lru_cache(maxsize=262144)(fp_units)


def _scaled_matrix(words, kind):
    """Strip a common exact power of two; choose int64 only after an overflow bound."""
    if words.ndim != 2 or words.dtype != np.dtype("<u2") or words.shape[1] != DIMENSION:
        raise ValueError("expected an original little-endian finite BF16 matrix")
    unique = np.unique(words)
    native = {int(v): bf_units(v) for v in unique}
    nonzero = [abs(i) for i in native.values() if i]
    shift = min(((i & -i).bit_length() - 1 for i in nonzero), default=0)
    maximum = max(nonzero, default=0) >> shift
    bits = maximum.bit_length()
    if kind == "key":
        # Includes adjacent differences times GRID and 128-term sorting projection.
        wide = bits + GRID.bit_length() + 2 >= 63
    else:
        # Includes the sum of all squared norms and all signed coordinate sums.
        wide = 2 * bits + (max(1, len(words)) * DIMENSION).bit_length() >= 63
    table = np.zeros(65536, dtype=object if wide else np.int64)
    for word, value in native.items():
        table[word] = value >> shift
    return table[words], shift


class Blob:
    """An aligned byte address space. Pads each published object to a full line."""
    def __init__(self):
        self.data = bytearray()

    def add(self, payload):
        address = len(self.data)
        if address % LINE:
            raise ValueError("alignment was lost")
        self.data.extend(payload)
        self.data.extend(b"\0" * (-len(self.data) % LINE))
        return address


class Purchaser:
    """Every reader-facing input comes from one of these copies of protocol bytes."""
    def __init__(self, data):
        self.data = memoryview(data)
        self.lines = set()
        self.requested_bytes = 0

    def get(self, address, size):
        if address < 0 or size < 0 or address + size > len(self.data):
            raise IndexError("unpublished backing address")
        if size:
            self.lines.update(range(address // LINE, (address + size - 1) // LINE + 1))
        self.requested_bytes += size
        return bytes(self.data[address:address + size])

    def paid(self):
        return LINE * len(self.lines)


def slope_box(ordered):
    """Outward grid boxes for normalized nonzero successive differences."""
    if len(ordered) > 1:
        delta = ordered[1:] - ordered[:-1]
        magnitude = np.max(np.abs(delta), axis=1)
        delta = delta[magnitude != 0]
        magnitude = magnitude[magnitude != 0]
        if len(delta):
            lower = np.min((GRID * delta) // magnitude[:, None], axis=0)
            upper = np.max(-((-GRID * delta) // magnitude[:, None]), axis=0)
            return np.stack([lower, upper]).astype("<i2")
    return np.zeros((2, DIMENSION), dtype="<i2")


def boundaries(energy, eta_denominator=ETA_DENOMINATOR):
    """Each proper block prefix fits both relative budgets at the preceding endpoint."""
    prefix = np.concatenate([np.zeros(1, dtype=energy.dtype), np.cumsum(energy)])
    count = len(energy)
    start = 0
    ends = []
    while start < count:
        total = int(prefix[start])
        first_large_count = start + start // eta_denominator + 1
        first_large_energy = bisect_right(prefix, total + total // eta_denominator, start + 1)
        end = min(count, first_large_count, first_large_energy)
        ends.append(end)
        start = end
    return ends


def orientation(ordered_keys, ordered_values, energies, value_shift):
    ends = boundaries(energies)
    starts = np.asarray([0, *ends[:-1]])
    counts = np.asarray(ends) - starts
    totals = np.add.reduceat(ordered_values, starts, axis=0)
    records = np.empty(len(ends), dtype=RECORD)
    records["count"] = counts
    records["key"] = ordered_keys[np.asarray(ends) - 1]
    for index, count in enumerate(counts):
        denominator = int(count) * BF_UNIT
        records["mean"][index] = [
            nearest(int(s) << value_shift, denominator) for s in totals[index]
        ]
    return records


def seal(index, fetched, row_start):
    """Build one immutable root. Source K/V rows have already been purchased together."""
    if len(fetched) == 0 or row_start + len(fetched) >= 1 << 32:
        raise ValueError("the packed replay uses 32-bit original row IDs")
    keys, _ = _scaled_matrix(fetched["key"], "key")
    values, value_shift = _scaled_matrix(fetched["value"], "value")
    # Stable sorting makes the original row ID the tiebreaker in this chronological root.
    slots = np.argsort(np.sum(keys, axis=1), kind="stable")
    gate = slope_box(keys[slots])
    ordered_keys = fetched["key"][slots]
    ordered_values = values[slots]
    energy = np.sum(ordered_values * ordered_values, axis=1)
    forward = orientation(ordered_keys, ordered_values, energy, value_shift)
    backward = orientation(ordered_keys[::-1], ordered_values[::-1], energy[::-1], value_shift)
    gate_offset = index.add(gate.tobytes())
    forward_offset = index.add(forward.tobytes())
    backward_offset = index.add(backward.tobytes())
    perm_offset = index.add(np.asarray(row_start + slots, dtype="<u4").tobytes())
    return (len(fetched), gate_offset, forward_offset, len(forward),
            backward_offset, len(backward), perm_offset)


def snapshot(source_rows, all_carries=False):
    """Materialize the published forest. Optionally perform and bill every prior append/carry."""
    if source_rows.dtype != SOURCE_ROW or not len(source_rows):
        raise ValueError("one or more original key/value rows required")
    count = len(source_rows)
    raw = source_rows.tobytes()
    retained = {}
    reads = index_writes = directory_writes = header_reads = sealings = 0

    def buy_and_seal(start, size):
        nonlocal reads, index_writes, sealings
        purchased = Purchaser(raw)
        block = np.frombuffer(purchased.get(start * SOURCE_ROW.itemsize, size * SOURCE_ROW.itemsize),
                              dtype=SOURCE_ROW)
        local = Blob()
        descriptor = seal(local, block, start)
        reads += purchased.paid()
        index_writes += len(local.data)
        sealings += 1
        retained[size] = (descriptor, local)

    if all_carries:
        for ending in range(1, count + 1):
            if ending > 1:
                previous_roots = (ending - 1).bit_count()
                header_reads += LINE * ((SNAPSHOT.size + ROOT_DESC.size * previous_roots + LINE - 1) // LINE)
            size = 1
            while True:
                # A carry retires the two children before publishing the new prefix.
                old_root = retained.pop(size, None)
                buy_and_seal(ending - size, size)
                if old_root is None:
                    break
                retained.pop(size)
                size *= 2
            directory_writes += LINE * ((SNAPSHOT.size + ROOT_DESC.size * ending.bit_count() + LINE - 1) // LINE)
    else:
        start = 0
        for bit in reversed(range(count.bit_length())):
            size = 1 << bit
            if count & size:
                buy_and_seal(start, size)
                start += size
        directory_writes = LINE * ((SNAPSHOT.size + ROOT_DESC.size * count.bit_count() + LINE - 1) // LINE)

    # For reproducible local handles, relocate *only in this fixture export*.
    # Publication itself uses stable per-block addresses plus the charged new directory.
    published = Blob()
    directory_length = SNAPSHOT.size + ROOT_DESC.size * len(retained)
    published.add(bytes(directory_length))
    directory = bytearray(SNAPSHOT.pack(count, len(retained)))
    for size in sorted(retained, reverse=True):
        descriptor, local = retained[size]
        base = published.add(local.data)
        n, gate, fwd, nf, bwd, nb, perm = descriptor
        directory.extend(ROOT_DESC.pack(n, base + gate, base + fwd, nf, base + bwd, nb, base + perm))
    published.data[:len(directory)] = directory
    directory_extent = LINE * ((directory_length + LINE - 1) // LINE)
    return raw, published.data, {
        "scope": "every append and carry from empty" if all_carries else "seal only the displayed prefix roots",
        "incoming_KV_read_B": len(raw), "source_KV_read_B": reads, "retained_raw_source_write_B": len(raw),
        "summary_and_rankmap_write_B": index_writes, "directory_write_B": directory_writes,
        "previous_directory_read_B": header_reads, "sealed_roots_including_retired": sealings,
        "resident_source_B": len(raw), "resident_index_including_rankmap_B": len(published.data),
        "fixture_export_root_read_B": len(published.data) - directory_extent,
        "fixture_export_write_B_including_zeroed_and_rewritten_directory": len(published.data) + directory_extent,
    }


def buy_headers(index, q):
    count, root_count = SNAPSHOT.unpack(index.get(0, SNAPSHOT.size))
    data = index.get(SNAPSHOT.size, ROOT_DESC.size * root_count)
    roots = []
    for n, gate, forward, nf, backward, nb, perm in ROOT_DESC.iter_unpack(data):
        bounds = np.frombuffer(index.get(gate, 4 * DIMENSION), dtype="<i2").reshape(2, DIMENSION)
        lower = sum(int(bounds[int(a < 0), j]) * a for j, a in enumerate(q))
        upper = sum(int(bounds[int(a >= 0), j]) * a for j, a in enumerate(q))
        if lower >= 0:
            roots.append((n, backward, nb, perm, True))
        elif upper <= 0:
            roots.append((n, forward, nf, perm, False))
        else:
            return count, None
    return count, roots


def exact_dot(q, words):
    return sum(a * bf_units(w) for a, w in zip(q, words, strict=True) if a)


def emit(weighted, denominator, unit):
    return np.asarray([nearest(int(v), denominator * unit) for v in weighted], dtype="<u4")


def dense(raw, count, q):
    rows = np.frombuffer(raw.get(0, SOURCE_ROW.itemsize * count), dtype=SOURCE_ROW)
    dots = [exact_dot(q, row) for row in rows["key"]]
    best = max(dots)
    precision = count.bit_length() + 32
    weights = [coefficient(a - best, precision) for a in dots]
    value, shift = _scaled_matrix(rows["value"], "value")
    weighted = np.asarray(weights, dtype=object) @ value
    return emit([int(v) << shift for v in weighted], sum(weights), BF_UNIT)


def query(raw, index, q):
    """q is supplied in exact 2^-133 units. Only paid bytes reach this reader."""
    q = tuple(int(a) for a in q)
    if len(q) != DIMENSION:
        raise ValueError("a query has 128 coordinates")
    count, roots = buy_headers(index, q)
    if roots is None:
        return dense(raw, count, q), {"branch": "dense", "blocks": 0}
    summaries = []
    best = None
    for _, address, size, _, _ in roots:
        records = np.frombuffer(index.get(address, size * RECORD.itemsize), dtype=RECORD)
        dots = [exact_dot(q, row) for row in records["key"]]
        if any(a < b for a, b in zip(dots, dots[1:])):
            raise ValueError("a published chain is malformed")
        best = dots[0] if best is None else max(best, dots[0])
        summaries.append((records, dots))
    precision = count.bit_length() + 32
    denominator = 0
    weighted_vector = [0] * DIMENSION
    for records, dots in summaries:
        for record, dot in zip(records, dots, strict=True):
            mass = int(record["count"]) * coefficient(dot - best, precision)
            denominator += mass
            if mass:
                for j, x in enumerate(record["mean"]):
                    weighted_vector[j] += mass * cached_fp_units(int(x))
    output = emit(weighted_vector, denominator, FP_UNIT)
    return output, {"branch": "chain", "blocks": sum(len(d) for _, d in summaries)}
