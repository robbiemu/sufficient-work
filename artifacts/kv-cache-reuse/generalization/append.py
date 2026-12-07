"""Append-only exact layer-zero prototypes with a bounded raw tail."""

from collections import Counter, OrderedDict
from hashlib import sha256
import struct

import numpy as np

from physical import KEY_BYTES, LINE, align, digest, rotate


PAGE = 128
MIN_TAIL = 64
RING = PAGE + MIN_TAIL
PAIR = 2 * KEY_BYTES
PENDING = align(KEY_BYTES + 4)
SLOTS = 4096
LRU = 256
TILE_BYTES = 2 << 20
SLOT = struct.Struct("<QII")
HEADER = struct.Struct("<8sIIII")
MAGIC = b"QKVAPP01"


class AppendStore:
    def __init__(self):
        self.n = self.pool = self.classes = self.published = 0
        self.table = bytearray(SLOTS * SLOT.size)
        self.pending = bytearray(RING * PENDING)
        self.raw = bytearray(RING * PAIR)
        self.ids = bytearray()
        self.prototypes = bytearray()
        self.tokenbook = bytearray()
        self.header = b""
        self.work = Counter(table_initialize_bytes=len(self.table))

    def assign(self, token, prototype):
        tag = int.from_bytes(sha256(token + prototype).digest()[:8], "little")
        token_id = int.from_bytes(token, "little")
        entry = tag % SLOTS
        self.work["hash_input_bytes"] += 4 + PAIR
        while True:
            self.work["table_line_reads"] += 1
            address = entry * SLOT.size
            old_tag, old_ref, old_token = SLOT.unpack_from(self.table, address)
            if old_ref == 0:
                if 2 * self.classes >= SLOTS:
                    raise OverflowError("the fixed writer hash table exceeds its half-full limit")
                ref = self.classes
                self.classes += 1
                SLOT.pack_into(self.table, address, tag, ref + 1, token_id)
                self.prototypes.extend(prototype)
                self.work["table_line_writes"] += 1
                self.work["prototype_write_bytes"] += PAIR
                return ref
            if old_tag == tag and old_token == token_id:
                self.work["prototype_compare_reads"] += PAIR
                if self.prototypes[(old_ref - 1) * PAIR:old_ref * PAIR] == prototype:
                    return old_ref - 1
            entry = (entry + 1) % SLOTS

    def seal(self):
        assert self.n - self.pool == RING
        first_new = self.classes
        new_tokens = bytearray()
        refs = []
        for row in range(self.pool, self.pool + PAGE):
            i = row % RING
            pending = self.pending[i * PENDING:i * PENDING + KEY_BYTES + 4]
            token = pending[KEY_BYTES:]
            value = self.raw[i * PAIR + KEY_BYTES:(i + 1) * PAIR]
            before = self.classes
            refs.append(self.assign(token, pending[:KEY_BYTES] + value))
            if self.classes != before:
                new_tokens.extend(token)
        self.ids.extend(np.asarray(refs, dtype="<u2").tobytes())
        self.work["ids_write_bytes"] += align(2 * len(refs))
        self.work["seal_pending_read_bytes"] += PENDING * PAGE
        self.work["seal_raw_value_read_bytes"] += KEY_BYTES * PAGE
        if new_tokens:
            # Rewrite any shared final line to keep this durable append book aligned.
            old_end = 4 * first_new
            changed_start = old_end // LINE * LINE
            if changed_start < old_end:
                self.work["tokenbook_read_bytes"] += LINE
            self.tokenbook[old_end:] = new_tokens
            self.tokenbook.extend(bytes(align(len(self.tokenbook)) - len(self.tokenbook)))
            self.work["tokenbook_write_bytes"] += len(self.tokenbook) - changed_start
        self.pool += PAGE
        return first_new, refs

    def append_row(self, token, pre, post, value):
        i = self.n % RING
        observation = pre.tobytes() + struct.pack("<I", token)
        self.pending[i * PENDING:(i + 1) * PENDING] = observation.ljust(PENDING, b"\0")
        self.raw[i * PAIR:(i + 1) * PAIR] = post.tobytes() + value.tobytes()
        self.n += 1
        self.work["pending_write_bytes"] += PENDING
        self.work["raw_append_write_bytes"] += PAIR
        if self.n - self.pool == RING:
            return self.seal()

    def publish(self):
        if self.n != self.published:
            self.header = HEADER.pack(MAGIC, self.n, self.pool, self.classes, RING).ljust(LINE, b"\0")
            self.work["header_write_bytes"] += LINE
            self.published = self.n


def scan(header, serialized_ids, prototypes, raw, bounded):
    """A reader gets only the published header, IDs, prototypes and raw ring."""
    magic, n, pool, classes, cap = HEADER.unpack_from(header)
    assert magic == MAGIC and cap == RING and n - pool < cap
    assert len(serialized_ids) == 2 * pool and len(prototypes) == classes * PAIR
    ids = np.frombuffer(serialized_ids, dtype="<u2")
    cache = OrderedDict()
    if not bounded:
        bank = np.frombuffer(bytes(prototypes), dtype="<u2").reshape(classes, 2, 2, 128)
    misses = 0
    out = np.empty((n, 2, 2, 128), dtype="<u2")
    for start in range(0, pool, PAGE):
        stop = start + PAGE
        tile = out[start:stop]
        if bounded:
            for j, ref in enumerate(map(int, ids[start:stop])):
                if ref in cache:
                    cache.move_to_end(ref)
                else:
                    misses += 1
                    if len(cache) == LRU:
                        cache.popitem(last=False)
                    record = bytes(prototypes[ref * PAIR:(ref + 1) * PAIR])
                    cache[ref] = np.frombuffer(record, dtype="<u2").reshape(2, 2, 128)
                tile[j] = cache[ref]
        else:
            tile[:] = bank[ids[start:stop]]
        tile[:, 0] = rotate(tile[:, 0], np.arange(start, stop))
    for row in range(pool, n):
        i = row % cap
        out[row] = np.frombuffer(raw, dtype="<u2", count=PAIR // 2, offset=i * PAIR).reshape(2, 2, 128)
    return out, misses if bounded else classes


def writer_traffic(work):
    reads = sum(work[name] for name in ("seal_pending_read_bytes", "seal_raw_value_read_bytes",
                                        "prototype_compare_reads", "tokenbook_read_bytes"))
    writes = sum(work[name] for name in ("table_initialize_bytes", "prototype_write_bytes",
                                         "ids_write_bytes", "tokenbook_write_bytes",
                                         "pending_write_bytes", "raw_append_write_bytes", "header_write_bytes"))
    return dict(read_bytes=reads + LINE * work["table_line_reads"],
                written_bytes=writes + LINE * work["table_line_writes"])


def receipt(store, key, value, phase):
    assert store.pool == max(0, store.n - MIN_TAIL) // PAGE * PAGE
    common = LINE + align(2 * store.pool) + PAIR * (store.n - store.pool)
    reads = {}
    for bounded in (False, True):
        out, loads = scan(store.header, store.ids, store.prototypes, store.raw, bounded)
        np.testing.assert_array_equal(out[:, 0], key[:store.n])
        np.testing.assert_array_equal(out[:, 1], value[:store.n])
        reads["bounded" if bounded else "cold"] = dict(prototype_loads=loads,
                                                       read_bytes=common + PAIR * loads)
    return dict(phase=phase, visible_rows=store.n, sealed_rows=store.pool, raw_rows=store.n - store.pool,
                prototypes=store.classes, dense_read_bytes=store.n * PAIR, scans=reads,
                exact_words_each_reader=out.size, reconstructed_key_sha256_le_u16=digest(out[:, 0]),
                reconstructed_value_sha256_le_u16=digest(out[:, 1]), writer_line_traffic=writer_traffic(store.work))


def examples(store, tokens, pre, post, value, prefill):
    classes = np.frombuffer(store.ids, dtype="<u2")
    first_positions = {}
    reuse = variant = None
    for p, ref in enumerate(map(int, classes)):
        token = int(tokens[p])
        first = first_positions.setdefault(token, p)
        if p < prefill or first >= prefill:
            continue
        before = int(classes[first])
        if reuse is None and ref == before:
            g, c = map(int, np.argwhere(post[p] != post[first])[0])
            reuse = dict(token_id=token, first_position=first, decode_position=p, prototype=ref,
                         head=g, coordinate=c, same_pre_key_word=int(pre[p, g, c]),
                         first_post_key_word=int(post[first, g, c]), decode_post_key_word=int(post[p, g, c]))
        if variant is None and ref != before:
            operand = "key_pre" if np.any(pre[p] != pre[first]) else "value"
            words = pre if operand == "key_pre" else value
            g, c = map(int, np.argwhere(words[p] != words[first])[0])
            variant = dict(token_id=token, first_position=first, decode_position=p,
                           first_prototype=before, decode_prototype=ref, operand=operand,
                           head=g, coordinate=c, first_word=int(words[first, g, c]),
                           decode_word=int(words[p, g, c]))
    return dict(reuse=reuse, variant=variant)


def replay_growth(prompt, tokens, arrays):
    pre, key, value = (arrays[field] for field in ("key_pre", "key", "value"))
    store = AppendStore()
    snapshots = []
    decode_reads = Counter()
    for start, stop, phase in prompt["schedule"]:
        assert start == store.n and (phase == "prefill" or stop - start == 1)
        for row in range(start, stop):
            sealed = store.append_row(int(tokens[row]), pre[row], key[row], value[row])
            if sealed is None:
                continue
            previous_classes, refs = sealed
            store.publish()
            result = receipt(store, key, value, phase)
            distinct_tokens = np.frombuffer(bytes(store.tokenbook), dtype="<u4", count=store.classes)
            older_tokens = set(map(int, distinct_tokens[:previous_classes]))
            new_variants = generated_variants = generated_reuses = generated_rows = 0
            first_fresh_ref = previous_classes
            for position, ref in enumerate(refs, start=store.pool - PAGE):
                generated = position >= prompt["prefill_rows"]
                generated_rows += generated
                generated_reuses += generated and ref < previous_classes
                if ref != first_fresh_ref:
                    continue
                token = int(distinct_tokens[ref])
                new_variants += token in older_tokens
                generated_variants += generated and token in older_tokens
                older_tokens.add(token)
                first_fresh_ref += 1
            assert first_fresh_ref == store.classes
            result["new_prototypes"] = store.classes - previous_classes
            result["new_variant_prototypes"] = new_variants
            result["new_variant_prototypes_from_decode"] = generated_variants
            result["rows_reusing_older_prototypes"] = sum(ref < previous_classes for ref in refs)
            result["sealed_decode_rows"] = generated_rows
            result["sealed_decode_rows_reusing_older_prototypes"] = generated_reuses
            snapshots.append(result)
        store.publish()
        if phase == "decode":
            common = LINE + align(2 * store.pool) + PAIR * (store.n - store.pool)
            for name in ("cold", "bounded"):
                loads = snapshots[-1]["scans"][name]["prototype_loads"] if snapshots else 0
                decode_reads[name] += common + PAIR * loads
            decode_reads["dense"] += PAIR * store.n
    if not snapshots or snapshots[-1]["visible_rows"] != store.n:
        snapshots.append(receipt(store, key, value, "final"))
    assert store.n == len(tokens)
    return dict(snapshots=snapshots, total_writer_counts=dict(store.work), total_writer_line_traffic=writer_traffic(store.work),
                total_decode_read_bytes=dict(decode_reads), dense_append_bytes=PAIR * len(tokens),
                writer_allocated_ring_bytes=len(store.raw) + len(store.pending), writer_hash_table_bytes=len(store.table),
                final_sealed_index_bytes=len(store.ids), final_prototype_payload_bytes=len(store.prototypes),
                final_tokenbook_bytes=len(store.tokenbook),
                scan_workspace=dict(tile_reservation_bytes=TILE_BYTES, cold_payload_bytes=len(store.prototypes),
                                    bounded_payload_bytes=PAIR * LRU,
                                    bounded_compact_metadata_bytes=align(2 * store.classes) + align(6 * LRU)),
                per_sealed_row_operations=dict(phase_multiplies=64, f32_sines=64, f32_cosines=64,
                                               bf16_multiplies=512, bf16_adds=256),
                example=examples(store, tokens, pre, key, value, prompt["prefill_rows"]))
