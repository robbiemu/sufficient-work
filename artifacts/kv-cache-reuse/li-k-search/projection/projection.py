"""Paid native BF16 readers for a supplied, fixed key coordinate."""
from collections import Counter
from operator import index as integer_index
from pathlib import Path
import struct
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "alternatives"))
from chain import (BF_UNIT, DIMENSION, GRID, LINE, ROOT_DESC, SNAPSHOT, SOURCE_ROW,
                   Blob, Purchaser, _scaled_matrix, bf_units, coefficient, dense, emit)
from prefix_compare import adaptive_query, signed_width


COMMON_HEADER = struct.Struct("<QQQ")  # n, original axis, common exact-sum shift
GROUP_ROOT = struct.Struct("<6Q")  # rows, distinct keys, entries, widths, sums, sum shift
GROUP_ENTRY = struct.Struct("<HI")  # BF16 scalar word, multiplicity
MEAN_ADDRESS = ((COMMON_HEADER.size + 4 * DIMENSION + LINE - 1) // LINE) * LINE
ZERO_SUFFIX = bytes(2 * (DIMENSION - 1))


class TaggedBlob(Blob):
    """The layout is exported to the accountant only. Query ports expose get()."""
    def __init__(self):
        super().__init__()
        self.objects = []

    def put(self, label, payload):
        a = self.add(payload)
        self.objects.append((label, a, len(self.data)))
        return a


def ordinal(words):
    """Monotonically ordered uint16s, with equal signed zeros canonicalized."""
    if np.any((words & 0x7F80) == 0x7F80):
        raise ValueError("only finite BF16 source rows are supported")
    canonical = np.where((words & 0x7FFF) == 0, np.uint16(0), words)
    return np.where(canonical & 0x8000, ~canonical, canonical ^ 0x8000).astype("<u2")


def words_from_ordinal(codes):
    return np.where(codes & 0x8000, codes ^ 0x8000, ~codes).astype("<u2")


def pack_vectors(vectors):
    """Per-coordinate signed fields. Each stored integer is exact."""
    widths = [signed_width(lo, hi) for lo, hi in zip(vectors.min(axis=0), vectors.max(axis=0))]
    encoded = np.empty((len(vectors), sum(widths)), dtype=np.uint8)
    start = 0
    for j, width in enumerate(widths):
        for byte in range(width):
            encoded[:, start + byte] = (vectors[:, j] >> (8 * byte)) & 255
        start += width
    return bytes(widths), encoded.tobytes()


def unpack_vector(data, widths):
    out = []
    start = 0
    for width in widths:
        out.append(int.from_bytes(data[start:start + width], "little", signed=True))
        start += width
    return np.array(out, dtype=object)


def nonempty_roots(n):
    start = 0
    for bit in reversed(range(n.bit_length())):
        size = 1 << bit
        if n & size:
            yield start, size
            start += size


def publish_common(count, axis, low, high, total):
    common = TaggedBlob()
    nonzeros = [abs(int(t)) for t in total if t]
    shift = min(((t & -t).bit_length() - 1 for t in nonzeros), default=0)
    endpoints = words_from_ordinal(np.stack([low, high])).tobytes()
    common.put("count_axis_extrema", COMMON_HEADER.pack(count, axis, shift) + endpoints)
    mean_address = common.put("global_mean_FP32", emit(total, count, BF_UNIT).tobytes())
    assert mean_address == MEAN_ADDRESS
    widths, payload = pack_vectors(np.asarray(total, dtype=object)[None, :] >> shift)
    common.put("writer_exact_total_widths", widths)
    common.put("writer_exact_total", payload)
    return common


def write_root(method, aux, start, rows, codes, values, shift, axis, spacing, proxy_gate):
    size = len(rows)
    # Stable original row ID breaks scalar ties. The chronological scalar copy is separate.
    order = np.argsort(codes[:, axis], kind="stable")
    ranked = values[order]
    if method == "adaptive":
        permutation = aux.put("rank_to_original_ID", np.asarray(order + start, dtype="<u4").tobytes())
        ends = list(range(spacing, size + 1, spacing))
        if not ends or ends[-1] != size:
            ends.append(size)
        vectors = np.cumsum(ranked, axis=0)[np.asarray(ends) - 1]
        widths, data = pack_vectors(vectors)
        width_address = aux.put("checkpoint_widths", widths)
        sum_address = aux.put("signed_checkpoints", data)
        return ROOT_DESC.pack(size, proxy_gate, permutation, width_address, sum_address, shift, spacing)

    labels = codes[order, axis]
    starts = np.r_[0, 1 + np.flatnonzero(labels[1:] != labels[:-1])]
    counts = np.diff(np.r_[starts, size])
    words = words_from_ordinal(labels[starts])
    entries = b"".join(GROUP_ENTRY.pack(int(word), int(n)) for word, n in zip(words, counts, strict=True))
    widths, payload = pack_vectors(np.add.reduceat(ranked, starts, axis=0))
    entry_address = aux.put("scalar_and_count", entries)
    width_address = aux.put("group_sum_widths", widths)
    sum_address = aux.put("signed_group_sums", payload)
    return GROUP_ROOT.pack(size, len(starts), entry_address, width_address, sum_address, shift)


def seal(rows, method, spacing=64, axis=0):
    """Build one immutable native snapshot and price its actual source and index bytes."""
    if method not in ("adaptive", "adaptive_source", "groups", "mean"):
        raise ValueError("unknown reader")
    root_method = "adaptive" if method == "adaptive_source" else method
    if rows.dtype != SOURCE_ROW or not 0 < len(rows) < (1 << 32):
        raise ValueError("native snapshot needs 1 .. 2^32-1 BF16 rows")
    if not 0 <= axis < DIMENSION or not 0 < spacing < (1 << 64):
        raise ValueError("invalid axis or checkpoint spacing")
    n = len(rows)
    raw = rows.tobytes()
    purchase = Purchaser(raw)
    aux = TaggedBlob()
    scalar = TaggedBlob()
    directory_extent = 0
    proxy_gate = None
    directory = bytearray()
    if method != "mean":
        desc = ROOT_DESC if root_method == "adaptive" else GROUP_ROOT
        directory = bytearray(SNAPSHOT.pack(n, n.bit_count()))
        aux.put("root_directory", bytes(SNAPSHOT.size + n.bit_count() * desc.size))
        directory_extent = len(aux.data)
    if root_method == "adaptive":
        # Every nonzero successor of an ascending, single-coordinate proxy points along +e_0.
        bounds = np.zeros((2, DIMENSION), dtype="<i2")
        bounds[:, 0] = GRID
        proxy_gate = aux.put("shared_scalar_order_gate", bounds.tobytes())

    chronological_scalars = bytearray()
    total = np.zeros(DIMENSION, dtype=object)
    low = np.full(DIMENSION, 65535, dtype="<u2")
    high = np.zeros(DIMENSION, dtype="<u2")
    for start, size in nonempty_roots(n):
        block = np.frombuffer(purchase.get(start * SOURCE_ROW.itemsize, size * SOURCE_ROW.itemsize),
                              dtype=SOURCE_ROW)
        codes = ordinal(block["key"])
        values, shift = _scaled_matrix(block["value"], "value")
        low = np.minimum(low, codes.min(axis=0))
        high = np.maximum(high, codes.max(axis=0))
        total += np.asarray(values.sum(axis=0), dtype=object) << shift
        if method != "mean":
            directory.extend(write_root(root_method, aux, start, block, codes, values, shift,
                                        axis, spacing, proxy_gate))
        if method == "adaptive":
            chronological_scalars.extend(block["key"][:, axis].tobytes())

    if method == "adaptive":
        scalar.put("chronological_scalar_copy", chronological_scalars)
    if method != "mean":
        aux.data[:len(directory)] = directory
    common = publish_common(n, axis, low, high, total)
    blobs = {"common": common, "aux": aux, "scalar": scalar}
    objects = {name: blob.objects for name, blob in blobs.items()}
    files = {name: bytes(blob.data) for name, blob in blobs.items()} | {"source": raw}
    resident = Counter()
    for obj in objects.values():
        for label, left, right in obj:
            resident[label] += right - left
    writer = {
        "scope": "one seal of all live binary roots in the displayed prefix",
        "incoming_KV_read_B": len(raw), "retained_KV_write_B": len(raw),
        "seal_original_KV_read_B": purchase.paid(), "resident_retained_original_B": len(raw),
        "resident_index_objects_B": dict(sorted(resident.items())),
        "resident_index_B": sum(resident.values()),
        "index_write_B_including_zeroed_and_rewritten_root_directory": sum(resident.values()) + directory_extent,
    }
    return files, objects, writer


def supplied_query(q):
    q = tuple(integer_index(x) for x in q)
    if len(q) != DIMENSION:
        raise ValueError("query must have 128 exact coordinates in units of 2^-133")
    return q


def buy_widths(common, q):
    n, axis, _ = COMMON_HEADER.unpack(common.get(0, COMMON_HEADER.size))
    words = np.frombuffer(common.get(COMMON_HEADER.size, 4 * DIMENSION), dtype="<u2").reshape(2, DIMENSION)
    contributions = [abs(a) * (bf_units(hi) - bf_units(lo))
                     for a, lo, hi in zip(q, words[0], words[1], strict=True)]
    full = sum(contributions)
    return n, axis, full, full - contributions[axis]


def halfwidth_at_most(width, numerator, denominator):
    """Range is in raw dot units; compare range/(2*2^266*sqrt(128)) exactly."""
    return (denominator * width)**2 <= DIMENSION * (2 * numerator * BF_UNIT**2)**2


class ProjectedSource:
    """Virtual zero-filled 128-vector. Only its stored scalar and original values are physical."""
    def __init__(self, source, scalar, axis):
        self.source, self.scalar, self.axis = source, scalar, axis

    def get(self, address, size):
        row, offset = divmod(address, SOURCE_ROW.itemsize)
        if size != 2 * DIMENSION or offset not in (0, 2 * DIMENSION):
            raise ValueError("unexpected virtual row request")
        if offset:
            return self.source.get(address, size)
        if self.scalar is None:
            return self.source.get(address + 2 * self.axis, 2) + ZERO_SUFFIX
        return self.scalar.get(2 * row, 2) + ZERO_SUFFIX


def grouped_query(aux, n, scalar_q):
    n_stored, nr = SNAPSHOT.unpack(aux.get(0, SNAPSHOT.size))
    if n_stored != n:
        raise ValueError("mismatched snapshot")
    roots = list(GROUP_ROOT.iter_unpack(aux.get(SNAPSHOT.size, nr * GROUP_ROOT.size)))
    endpoint_dots = []
    for _, count, addr, _, _, _ in roots:
        slot = count - 1 if scalar_q >= 0 else 0
        word, _ = GROUP_ENTRY.unpack(aux.get(addr + slot * GROUP_ENTRY.size, GROUP_ENTRY.size))
        endpoint_dots.append(scalar_q * bf_units(word))
    maximum = max(endpoint_dots)
    accumulator = np.zeros(DIMENSION, dtype=object)
    mass = active = skipped = 0
    bits = n.bit_length() + 32
    for _, count, entries, width_address, sums, shift in roots:
        widths = None
        slots = reversed(range(count)) if scalar_q >= 0 else range(count)
        for visited, slot in enumerate(slots):
            word, copies = GROUP_ENTRY.unpack(aux.get(entries + GROUP_ENTRY.size * slot, GROUP_ENTRY.size))
            weight = coefficient(scalar_q * bf_units(word) - maximum, bits)
            if weight == 0:
                # The true first discarded weight is <= 2 ticks. Every subsequent one is smaller.
                skipped += count - visited
                break
            if widths is None:
                widths = aux.get(width_address, DIMENSION)
                stride = sum(widths)
            vector = unpack_vector(aux.get(sums + stride * slot, stride), widths)
            accumulator += weight * (vector << shift)
            mass += copies * weight
            active += 1
    return emit(accumulator, mass, BF_UNIT), {"branch": "projected_groups", "active_groups": active,
                                               "skipped_groups": skipped}


def query(ports, q, method):
    """Each port need only expose get(address, size). The writer and observer stay outside."""
    q = supplied_query(q)
    n, axis, full, residual = buy_widths(ports["common"], q)
    widths = {"full_width_dot_units": full, "residual_width_dot_units": residual}
    if halfwidth_at_most(full, 3, 64):
        words = np.frombuffer(ports["common"].get(MEAN_ADDRESS, 4 * DIMENSION), dtype="<u4").copy()
        return words, {"branch": "global_mean"} | widths
    if method == "mean":
        passing = False
    elif method in ("adaptive", "adaptive_source"):
        passing = halfwidth_at_most(residual, 1, 100)
    elif method == "groups":
        passing = halfwidth_at_most(residual, 3, 64)
    else:
        raise ValueError("unknown reader")
    if not passing:
        return dense(ports["source"], n, q), {"branch": "original_dense"} | widths
    if method == "groups":
        words, details = grouped_query(ports["aux"], n, q[axis])
    else:
        scalar = ports["scalar"] if method == "adaptive" else None
        source = ProjectedSource(ports["source"], scalar, axis)
        proxy_q = (q[axis],) + (0,) * (DIMENSION - 1)
        words, details = adaptive_query(source, ports["aux"], proxy_q)
        if details["branch"] != "adaptive":
            raise AssertionError("a writer-published scalar order must pass")
        details = details | {"branch": "projected_adaptive"}
    return words, details | widths


def ports_for(files):
    return {name: Purchaser(data) for name, data in files.items()}


def bill(ports, objects):
    counts = Counter()
    source_lines = ports["source"].lines
    counts["original_key"] = sum(i % 4 < 2 for i in source_lines) * LINE
    counts["original_value"] = len(source_lines) * LINE - counts["original_key"]
    for name, layout in objects.items():
        lines = ports[name].lines
        for label, left, right in layout:
            counts[label] += sum(left // LINE <= i < right // LINE for i in lines) * LINE
    total = sum(port.paid() for port in ports.values())
    assert sum(counts.values()) == total
    return {"objects_read_B": dict(sorted(counts.items())), "total_read_B": total}
