"""Fixed-capacity exact Qwen layer-0 storage with an ordered raw spill stream."""

from collections import Counter, OrderedDict
from hashlib import sha256
import struct

import numpy as np

from append import LRU, MIN_TAIL, PAGE, PAIR, PENDING, RING, SLOT, TILE_BYTES, writer_traffic
from physical import DIM, GROUPS, KEY_BYTES, LINE, align, rotate


SPILL = 65535
MAGIC = b"QKVAPP02"
HEADER = struct.Struct("<8sIIIII")
PAIR_SHAPE = (2, GROUPS, DIM)


class Store:
    """Write raw ring rows, then append immutable prototype, ID and spill streams."""

    def __init__(self, slots):
        if slots < 2 or slots & (slots - 1) or slots // 2 > SPILL:
            raise ValueError("need a power-of-two table with usable 16-bit IDs")
        self.slots = slots
        self.n = self.pool = self.classes = self.published = 0
        self.table = bytearray(slots * SLOT.size)
        self.pending = bytearray(RING * PENDING)
        self.raw = bytearray(RING * PAIR)
        self.ids = bytearray()
        self.bank = bytearray()
        self.tokenbook = bytearray()
        self.spill = bytearray()
        self.header = b""
        self.work = Counter(table_initialize_bytes=len(self.table))

    def assign(self, token, prototype):
        self.work["hash_input_bytes"] += len(token) + len(prototype)
        tag = int.from_bytes(sha256(token + prototype).digest()[:8], "little")
        token_id = int.from_bytes(token, "little")
        index = tag % self.slots
        while True:
            self.work["table_line_reads"] += 1
            address = index * SLOT.size
            old_tag, stored_ref, old_token = SLOT.unpack_from(self.table, address)
            if stored_ref == 0:
                if self.classes * 2 >= self.slots:
                    return SPILL
                ref = self.classes
                self.classes += 1
                SLOT.pack_into(self.table, address, tag, ref + 1, token_id)
                self.bank.extend(prototype)
                self.work["table_line_writes"] += 1
                self.work["prototype_write_bytes"] += PAIR
                return ref
            if old_tag == tag and old_token == token_id:
                self.work["prototype_compare_reads"] += PAIR
                if self.bank[(stored_ref - 1) * PAIR:stored_ref * PAIR] == prototype:
                    return stored_ref - 1
            index = (index + 1) % self.slots

    def seal(self):
        assert self.n - self.pool == RING
        first_new = self.classes
        new_tokens = bytearray()
        refs = []
        for row in range(self.pool, self.pool + PAGE):
            ring_row = row % RING
            base = ring_row * PAIR
            slot = ring_row * PENDING
            pending = self.pending[slot:slot + KEY_BYTES + 4]
            token = pending[KEY_BYTES:]
            value = self.raw[base + KEY_BYTES:base + PAIR]
            before = self.classes
            ref = self.assign(token, pending[:KEY_BYTES] + value)
            refs.append(ref)
            if ref == SPILL:
                post = self.raw[base:base + KEY_BYTES]
                self.spill.extend(post + value)
                self.work["spill_key_read_bytes"] += KEY_BYTES
                self.work["spill_write_bytes"] += PAIR
            elif self.classes != before:
                new_tokens.extend(token)
        self.ids.extend(np.asarray(refs, dtype="<u2").tobytes())
        self.work["ids_write_bytes"] += 2 * PAGE
        self.work["seal_pending_read_bytes"] += PENDING * PAGE
        self.work["seal_raw_value_read_bytes"] += KEY_BYTES * PAGE
        if new_tokens:
            old_end = 4 * first_new
            changed_start = old_end // LINE * LINE
            if changed_start < old_end:
                self.work["tokenbook_read_bytes"] += LINE
            self.tokenbook[old_end:] = new_tokens
            self.tokenbook.extend(bytes(align(len(self.tokenbook)) - len(self.tokenbook)))
            self.work["tokenbook_write_bytes"] += len(self.tokenbook) - changed_start
        self.pool += PAGE
        return refs

    def append(self, token, pre, post, value):
        ring_row = self.n % RING
        observed = pre.tobytes() + struct.pack("<I", token)
        slot = ring_row * PENDING
        self.pending[slot:slot + PENDING] = observed.ljust(PENDING, b"\0")
        base = ring_row * PAIR
        self.raw[base:base + PAIR] = post.tobytes() + value.tobytes()
        self.work["pending_write_bytes"] += PENDING
        self.work["raw_append_write_bytes"] += PAIR
        self.n += 1
        if self.n - self.pool == RING:
            return self.seal()
        return None

    def publish(self):
        if self.n != self.published:
            self.header = HEADER.pack(MAGIC, self.n, self.pool, self.classes, len(self.spill) // PAIR, RING)
            self.header = self.header.ljust(LINE, b"\0")
            self.work["header_write_bytes"] += LINE
            self.published = self.n

    def writer_bytes(self):
        results = writer_traffic(self.work)
        results["read_bytes"] += self.work["spill_key_read_bytes"]
        results["written_bytes"] += self.work["spill_write_bytes"]
        return results

    def storage(self):
        entries = min(self.classes, LRU)
        bank = len(self.bank)
        persisted = LINE + len(self.ids) + bank + len(self.tokenbook) + len(self.spill) + len(self.raw)
        return dict(raw_tail_capacity_bytes=len(self.raw), pending_writer_ring_bytes=len(self.pending),
                    persisted_with_raw_tail_capacity_bytes=persisted, writer_table_bytes=len(self.table),
                    total_backing_reserved_bytes=persisted + len(self.table) + len(self.pending),
                    reader_header_bytes=LINE, position_id_bytes=len(self.ids), prototype_bytes=bank,
                    spill_bytes=len(self.spill), writer_tokenbook_bytes=len(self.tokenbook),
                    cold_reader_fast_peak_bytes=TILE_BYTES + bank,
                    bounded_reader_fast_peak_bytes=TILE_BYTES + entries * PAIR
                    + align(2 * self.classes) + align(6 * entries))


class ScanState:
    """Decode chronological pages with an optional bounded cache and spill cursor."""

    def __init__(self, capacity=None):
        self.capacity = capacity
        self.cache = OrderedDict()
        self.misses = 0
        self.spilled = 0

    def page(self, position, ids, bank, spill):
        refs = np.frombuffer(ids, dtype="<u2", count=PAGE, offset=position * 2)
        result = np.empty((PAGE, *PAIR_SHAPE), dtype="<u2")
        repeated = refs != SPILL
        for i, ref in enumerate(map(int, refs)):
            if ref == SPILL:
                raw = spill[self.spilled * PAIR:(self.spilled + 1) * PAIR]
                self.spilled += 1
            elif self.capacity is None:
                raw = bank[ref * PAIR:(ref + 1) * PAIR]
            elif ref in self.cache:
                self.cache.move_to_end(ref)
                raw = self.cache[ref]
            else:
                raw = bytes(bank[ref * PAIR:(ref + 1) * PAIR])
                self.misses += 1
                if len(self.cache) == self.capacity:
                    self.cache.popitem(last=False)
                self.cache[ref] = raw
            result[i] = np.frombuffer(raw, dtype="<u2").reshape(PAIR_SHAPE)
        if repeated.any():
            positions = position + np.flatnonzero(repeated)
            result[repeated, 0] = rotate(result[repeated, 0], positions)
        return result


def raw_tail(raw, pool, n):
    return np.frombuffer(raw, dtype="<u2").reshape(RING, *PAIR_SHAPE)[np.arange(pool, n) % RING]


def scan(header, ids, bank, spill, raw, capacity=None):
    magic, n, pool, classes, spill_rows, ring = HEADER.unpack_from(header)
    assert magic == MAGIC and ring == RING and pool == max(0, n - MIN_TAIL) // PAGE * PAGE
    assert len(ids) == 2 * pool and len(bank) == classes * PAIR and len(spill) == spill_rows * PAIR
    state = ScanState(capacity)
    payload = bytes(bank) if capacity is None else bank
    out = np.empty((n, *PAIR_SHAPE), dtype="<u2")
    for position in range(0, pool, PAGE):
        out[position:position + PAGE] = state.page(position, ids, payload, spill)
    out[pool:] = raw_tail(raw, pool, n)
    assert state.spilled == spill_rows
    return out, classes if capacity is None else state.misses
