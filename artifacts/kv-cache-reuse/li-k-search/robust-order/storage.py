"""Stable publication of a single rank order, sheared bounds and exact value sums."""
from bisect import bisect_left, bisect_right
from pathlib import Path
import struct
import sys

import numpy as np

ALTERNATIVES = Path(__file__).resolve().parents[1] / "alternatives"
sys.path.insert(0, str(ALTERNATIVES))
from chain import BF_UNIT, DIMENSION, LINE, SOURCE_ROW, Blob, _scaled_matrix, bf_units
from prefix_compare import signed_width

GRAIN = 64
DIRECTORY = struct.Struct("<QQ")
ENTRY = struct.Struct("<QQQ")       # chronological start, number of rows, stable root base
HEADER = struct.Struct("<6Q")       # projection, permutation, widths, sums, boxes, value shift
BOX = np.dtype([("shift", "<u2"), ("low", "i1", DIMENSION-1), ("high", "i1", DIMENSION-1)])
assert BOX.itemsize == 2 * LINE


def align(size):
    return (size + LINE - 1) // LINE * LINE


class Arena:
    """Disjoint immutable extents in a flat, aligned, never-relocated address space."""
    def __init__(self):
        self.extents = {}
        self.starts = []
        self.next = LINE               # address zero denotes a directly retained small root
        self.resident = self.peak = 0

    def put(self, data):
        base = self.next
        data = bytes(data) + bytes(-len(data) % LINE)
        self.next += len(data)
        self.extents[base] = data
        self.starts.append(base)
        self.resident += len(data)
        self.peak = max(self.peak, self.resident)
        return base

    def drop(self, base):
        self.resident -= len(self.extents.pop(base))
        self.starts.pop(bisect_left(self.starts, base))

    def read(self, address, size):
        at = bisect_right(self.starts, address) - 1
        if at < 0 or size < 0:
            raise IndexError("unpublished address")
        base = self.starts[at]
        offset = address - base
        data = self.extents[base]
        if offset + size > len(data):
            raise IndexError("read outside a published object")
        return data[offset:offset + size]


class Meter:
    """Only get(address, size) is needed by the query. Lines persist for this call."""
    def __init__(self, read):
        self.read = read
        self.lines = set()

    def get(self, address, size):
        data = self.read(address, size)
        if len(data) != size or size < 0 or address < 0:
            raise IndexError("invalid backing read")
        if size:
            self.lines.update(range(address // LINE, (address + size - 1) // LINE + 1))
        return bytes(data)

    def paid(self):
        return LINE * len(self.lines)


def directory(handle, index):
    n, nr = DIRECTORY.unpack(index.get(handle, DIRECTORY.size))
    entries = list(ENTRY.iter_unpack(index.get(handle + DIRECTORY.size, nr * ENTRY.size)))
    return n, entries


def pack_boxes(ordered_keys, key_shift):
    """Enclose each coordinate of (K-K[0]*1) minus the first rank's same residual."""
    residual = ordered_keys[:, 1:] - ordered_keys[:, :1]
    residual -= residual[0].copy()
    pages = residual.reshape(-1, GRAIN, DIMENSION - 1)
    lows, highs = pages.min(axis=1), pages.max(axis=1)
    boxes = np.empty(2 * len(pages) - 1, dtype=BOX)
    while True:
        first = len(lows) - 1                 # zero-based heap positions for this level
        for i, (low, high) in enumerate(zip(lows, highs, strict=True)):
            max_abs = max(abs(int(low.min())), abs(int(high.max())))
            shift = max(0, max_abs.bit_length() - 7)
            if max_abs > 127 << shift:
                shift += 1
            stride = 1 << shift
            record = boxes[first + i]
            record["shift"] = key_shift + shift
            record["low"] = low // stride
            record["high"] = -((-high) // stride)
        if first == 0:
            return boxes
        lows = np.minimum(lows[::2], lows[1::2])
        highs = np.maximum(highs[::2], highs[1::2])


def packed_sums(values, slots):
    pages = values[slots].reshape(-1, GRAIN, DIMENSION)
    checks = np.cumsum(pages.sum(axis=1), axis=0)
    widths = [signed_width(lo, hi) for lo, hi in zip(checks.min(axis=0), checks.max(axis=0))]
    encoded = np.empty((len(checks), sum(widths)), dtype=np.uint8)
    offset = 0
    for j, width in enumerate(widths):
        for byte in range(width):
            encoded[:, offset + byte] = (checks[:, j] >> (byte * 8)) & 255
        offset += width
    return bytes(widths), encoded.tobytes()


def pack_root(raw, start):
    rows = np.frombuffer(raw, dtype=SOURCE_ROW)
    keys, key_shift = _scaled_matrix(rows["key"], "key")
    values, value_shift = _scaled_matrix(rows["value"], "value")
    # np.lexsort is stable. Original chronological ID breaks the remaining ties.
    slots = np.lexsort((np.sum(keys, axis=1), keys[:, 0]))
    boxes = pack_boxes(keys[slots], key_shift)
    widths, sums = packed_sums(values, slots)
    block = Blob()
    block.add(bytes(HEADER.size))
    projection = block.add(rows["key"][slots, 0].tobytes())
    permutation = block.add(np.asarray(start + slots, dtype="<u4").tobytes())
    width_off = block.add(widths)
    sums_off = block.add(sums)
    box_off = block.add(boxes.tobytes())
    block.data[:HEADER.size] = HEADER.pack(projection, permutation, width_off, sums_off,
                                          box_off, value_shift)
    return block.data


class Writer:
    """One writer. pin() retains a visible prefix; release() permits reclamation."""
    def __init__(self):
        self.raw = bytearray()
        self.arena = Arena()
        self.handle = None
        self.live_directories = {}
        self.root_refs = {}
        self.cost = dict(appends=0, sealed_large_roots=0, direct_small_roots=0,
                         incoming_KV_read_B=0, retained_KV_write_B=0, seal_source_read_B=0,
                         previous_directory_read_B=0, directory_write_B=0, root_write_B=0)

    def source_read(self, address, size):
        if address < 0 or size < 0 or address + size > len(self.raw):
            raise IndexError("unpublished source")
        return self.raw[address:address + size]

    def readers(self):
        return Meter(self.source_read), Meter(self.arena.read)

    def pin(self):
        if self.handle is None:
            raise ValueError("an empty prefix has no query handle")
        self.live_directories[self.handle][0] += 1
        return self.handle

    def release(self, handle):
        record = self.live_directories[handle]
        record[0] -= 1
        if record[0] == 0:
            for root in record[1]:
                self.root_refs[root] -= 1
                if not self.root_refs[root]:
                    self.arena.drop(root)
                    del self.root_refs[root]
            self.arena.drop(handle)
            del self.live_directories[handle]

    def append(self, row):
        if row.dtype != SOURCE_ROW or row.shape != ():
            raise TypeError("append one original native BF16 K/V record")
        if np.any((row["key"] & 0x7f80) == 0x7f80) or np.any((row["value"] & 0x7f80) == 0x7f80):
            raise ValueError("finite BF16 words required")
        previous = self.handle
        if previous is None:
            count, entries = 0, []
        else:
            bought = Meter(self.arena.read)
            count, entries = directory(previous, bought)
            self.cost["previous_directory_read_B"] += bought.paid()
        count += 1
        if count >= 1 << 32:
            raise ValueError("packed row IDs are uint32")
        self.raw.extend(row.tobytes())
        self.cost["appends"] += 1
        self.cost["incoming_KV_read_B"] += SOURCE_ROW.itemsize
        self.cost["retained_KV_write_B"] += SOURCE_ROW.itemsize
        size = 1
        while entries and entries[-1][1] == size:
            entries.pop()
            size *= 2
        start = count - size
        base = 0
        if size >= GRAIN:
            raw = self.source_read(start * SOURCE_ROW.itemsize, size * SOURCE_ROW.itemsize)
            self.cost["seal_source_read_B"] += len(raw)
            root = pack_root(raw, start)
            base = self.arena.put(root)
            self.cost["root_write_B"] += len(root)
            self.cost["sealed_large_roots"] += 1
        else:
            self.cost["direct_small_roots"] += 1
        entries.append((start, size, base))
        data = DIRECTORY.pack(count, len(entries)) + b"".join(ENTRY.pack(*e) for e in entries)
        handle = self.arena.put(data)
        roots = [r for _, _, r in entries if r]
        self.live_directories[handle] = [1, roots]
        for root in roots:
            self.root_refs[root] = self.root_refs.get(root, 0) + 1
        self.cost["directory_write_B"] += align(len(data))
        self.handle = handle
        if previous is not None:
            self.release(previous)
        return handle

    def receipt(self):
        return self.cost | dict(resident_source_B=len(self.raw), resident_index_B=self.arena.resident,
                                peak_published_index_B=self.arena.peak)
