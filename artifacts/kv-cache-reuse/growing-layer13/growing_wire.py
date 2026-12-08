"""Append-only coded value tape for the frozen cold line model."""
import struct

import numpy as np

import coded_value_stream as wire
import greedy_baselines as base


BLOCK = 128
RAW_ROW_BYTES = 256


class Values:
    def __init__(self, tolerance):
        self.tolerance = tolerance
        self.stream = bytearray()
        self.entries = [0]

    @property
    def pool(self):
        return (len(self.entries) - 1) * BLOCK

    def directory(self):
        header = struct.pack("<8sQQQ", b"KVVAL001", self.pool, BLOCK, 1)
        return wire.pad(header + np.asarray(self.entries, dtype="<u8").tobytes())

    @property
    def size(self):
        return len(self.stream) + len(self.directory())

    def append(self, words):
        restored = []
        widths = []
        for tile in words.reshape(-1, BLOCK, BLOCK):
            raw = base.li.decode(tile)
            bits, decoded = base.encode(raw, self.tolerance)
            tags = np.searchsorted(wire.WIDTHS, bits).astype("u1").reshape(32, 4)
            start, used = wire.starts(bits)
            data = np.zeros(base.align(used), dtype="u1")
            data[:32] = tags[:, 0] | (tags[:, 1] << 2) | (tags[:, 2] << 4) | (tags[:, 3] << 6)
            for width in wire.WIDTHS:
                at = np.flatnonzero(bits == width)
                offsets = start[at, None]
                if width == 16:
                    payload = tile[at].astype("<u2").view("u1")
                else:
                    values = raw[at]
                    codes, scales = base.quantize(values, np.abs(values).max(1), width)
                    data[offsets + np.arange(4)] = scales.astype("<f4").view("u1").reshape(-1, 4)
                    payload = base.pack(codes, width)
                    offsets = offsets + 4
                data[offsets + np.arange(16 * width)] = payload
            self.stream.extend(data.tobytes())
            self.entries.append(len(self.stream))

            # Round-trip through the archived physical reader before using the values.
            check = wire.WireCache.__new__(wire.WireCache)
            check.values, check.offsets = self.stream, self.entries
            check.pool, check.vread = self.pool, 0
            actual = check.value(self.pool - BLOCK, self.pool)
            assert np.array_equal(decoded, actual) and check.vread == len(data)
            restored.append(actual)
            widths.append(bits)
        return np.concatenate(restored), np.concatenate(widths)

    def reader(self, keys, tail_keys, tail_values):
        cache = wire.WireCache.__new__(wire.WireCache)
        cache.keys, cache.values, cache.pool = keys, self.stream, self.pool
        cache.directory = self.directory()
        cache.tail_k, cache.tail_v = tail_keys, tail_values
        return cache


def seal_ledger(old_pool, pool, key_before, key_after, key_directory, value_before, value_after,
                value_directory, static_write, initial_n):
    count = pool - old_pool
    ledger = {
        "seal_raw_pair_read": 2 * RAW_ROW_BYTES * count,
        "seal_key_data_write": key_after - key_before,
        "seal_value_data_write": value_after - value_before,
        "seal_key_directory_write": key_directory,
        "seal_value_directory_write": value_directory,
        "seal_static_write": static_write,
    }
    if old_pool:
        # Rebuilding these small flat directories consumes the existing prefix.
        ledger["seal_directory_read"] = key_directory + value_directory
    else:
        ledger["cold_raw_tail_write"] = 2 * RAW_ROW_BYTES * (initial_n - pool)
    return ledger
