"""Exact count and signed value sum per distinct numerical BF16 key.

The writer rebuilds one sequential dictionary from the native prefix at
each publication. A cold query gets only the serialized directory and arena.
"""
from bisect import bisect_left
from collections import Counter
from itertools import groupby

import numpy as np

from bucket import DIM, head, units
from range_tree import LINE, decode, dot, packet, unpack

KEY_B = 2*DIM
ROW_B = 2*KEY_B
CODECS = ("plain", "scaled")


def aggregate_packet(codec, count, sums):
    if codec == "plain":
        return packet((count, tuple(sums)))
    # Every component is an integer in units of 2^-133. Remove exactly
    # the largest common power of two; the all-zero vector uses shift 0.
    shift = min(((x & -x).bit_length()-1 for x in sums if x), default=0)
    return packet((count, shift, tuple(x >> shift for x in sums)))


class Writer:
    def __init__(self, codec):
        self.raw = bytearray()
        self.arena = b""
        self.directory = packet((0, CODECS.index(codec), ()))
        self.bill = Counter(directory_write_B=len(self.directory))

    def extend(self, keys, values):
        """Append a batch of native words and publish the complete prefix."""
        if keys.dtype != "<u2" or values.dtype != "<u2" or keys.shape != values.shape or \
                keys.ndim != 2 or keys.shape[1] != DIM:
            raise ValueError("expected matching n x 128 native BF16 arrays")
        if any(np.any((x & 0x7f80) == 0x7f80) for x in (keys, values)):
            raise ValueError("nonfinite input")
        n, codec, _ = decode(self.directory)
        self.bill["directory_read_B"] += len(self.directory)
        assert n*ROW_B == len(self.raw)
        for k, v in zip(keys, values):
            self.raw.extend(k.tobytes())
            self.raw.extend(v.tobytes())
        self.bill["native_write_B"] += len(keys)*ROW_B
        n += len(keys)

        # Numerical equality identifies +0 and -0. Keep the first actual
        # BF16 representative for the query and preserve all signed sums.
        groups = {}
        native = memoryview(self.raw)
        for start in range(0, len(native), ROW_B):
            row = native[start:start+ROW_B]
            k, v = unpack(row)
            if k not in groups:
                groups[k] = [bytes(row[:KEY_B]), 0, [0]*DIM]
            group = groups[k]
            group[1] += 1
            for j, y in enumerate(v):
                group[2][j] += y
        self.bill["native_read_B"] += len(native)

        arena = bytearray()
        lengths = []
        for raw_key, count, sums in groups.values():
            data = aggregate_packet(CODECS[codec], count, sums)
            arena.extend(raw_key)
            arena.extend(data)
            lengths.append(len(data)//LINE)
        runs = tuple((lines, sum(1 for _ in run)) for lines, run in groupby(lengths))
        self.arena = bytes(arena)
        self.directory = packet((n, codec, runs))
        self.bill["arena_write_B"] += len(arena)
        self.bill["directory_write_B"] += len(self.directory)
        self.bill["publications"] += 1

    def size(self):
        return dict(index_B=len(self.directory)+len(self.arena), native_B=len(self.raw))


def read_dictionary(directory, arena):
    """Parse the paid directory and transfer every aligned entry once."""
    n, codec, runs = decode(directory)
    assert codec in range(len(CODECS))
    bill = Counter(directory_B=len(directory), key_B=0, aggregate_B=0)
    entries = []
    offset = 0
    for lines, copies in runs:
        assert lines > 0 and copies > 0
        for _ in range(copies):
            raw_key = arena[offset:offset+KEY_B]
            assert len(raw_key) == KEY_B
            offset += len(raw_key)
            bill["key_B"] += len(raw_key)
            k = units(np.frombuffer(raw_key, dtype="<u2"))

            data = arena[offset:offset+LINE*lines]
            assert len(data) == LINE*lines
            offset += len(data)
            bill["aggregate_B"] += len(data)
            if CODECS[codec] == "plain":
                count, sums = decode(data)
            else:
                count, shift, mantissas = decode(data)
                assert shift >= 0
                sums = tuple(x << shift for x in mantissas)
            assert count > 0 and len(sums) == DIM
            entries.append((k, count, sums))
    assert offset == len(arena) and n == sum(m for _, m, _ in entries)
    bill["paid_B"] = bill["directory_B"]+bill["key_B"]+bill["aggregate_B"]
    return n, entries, bill


def query(directory, arena, queries):
    """One cold, multi-head call, sharing only its locally staged entries."""
    n, entries, bill = read_dictionary(directory, arena)
    answers = []
    for row in queries:
        q = units(row)
        ordered = sorted((dot(q, k), i) for i, (k, _, _) in enumerate(entries))
        scores = [s for s, _ in ordered]
        pos = len(scores)
        count, sums = 0, [0]*DIM
        bill["dot_products"] += len(scores)

        def ge(a, threshold):
            nonlocal pos, count
            assert a == q
            stop = bisect_left(scores, threshold)
            sign = 1 if stop < pos else -1
            bill["ranges"] += 1
            bill["cursor_entries"] += abs(stop-pos)
            for i in range(min(pos, stop), max(pos, stop)):
                _, m, v = entries[ordered[i][1]]
                count += sign*m
                for j, y in enumerate(v):
                    sums[j] += sign*y
            pos = stop
            return count, tuple(sums)

        answers.append(head(n, row, ge))
    return answers, dict(bill)
