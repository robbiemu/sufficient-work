"""Physical 5–7-bit channel-bin prefixes for lossless BF16 rank refinement."""

from dataclasses import dataclass

import numpy as np

from replay_kv_channel_bins import bin_endpoints
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import RECORD, WIDTH
from replay_kv_refined_key_scan import bf16_words


def pack_indices(codes, bits):
    expanded = (codes[..., None] >> np.arange(bits, dtype=np.uint16)) & 1
    flattened = expanded.reshape(*codes.shape[:-1], codes.shape[-1] * bits)
    return np.packbits(flattened, axis=-1, bitorder="little")


def unpack_indices(payload, bits):
    planes = np.unpackbits(payload, axis=-1, bitorder="little").reshape(*payload.shape[:-1], WIDTH, bits)
    return np.sum(planes.astype(np.uint16) << np.arange(bits, dtype=np.uint16), axis=-1, dtype=np.uint16)


@dataclass(frozen=True)
class NarrowBins:
    endpoints: np.ndarray
    low_byte: np.ndarray
    high_bits: np.ndarray
    raw_record: np.ndarray
    bits: int

    @classmethod
    def encode(cls, raw, bits):
        if bits not in (5, 6, 7) or raw.dtype != np.uint16 or raw.shape[1:] != (WIDTH,):
            raise ValueError("expected finite width-128 BF16 input and a supported narrower prefix")
        records = raw.reshape(-1, RECORD, WIDTH)
        keys = expand_bf16(records)
        low, high = keys.min(axis=1)[:, None, :], keys.max(axis=1)[:, None, :]
        span = high - low
        levels = (1 << bits) - 1
        ratio = np.divide((keys - low) * levels, span, out=np.zeros_like(keys), where=span > 0)
        codes = np.clip(np.rint(ratio), 0, levels).astype(np.uint16)
        lower, upper = bin_endpoints(low, high, codes, bits)
        raw_record = np.any((keys < lower) | (keys > upper), axis=(1, 2))
        payload = pack_indices(codes, bits)
        # Reserve the existing higher-plane field as an empty array. That
        # keeps raw-exception compaction identical to the 8-bit container.
        high_bits = np.empty((0, *records.shape[:-1], WIDTH//8), dtype=np.uint8)
        return cls(bf16_words(np.stack((low, high))), payload, high_bits, raw_record, bits)

    def fields(self, record_ids):
        low, high = expand_bf16(self.endpoints[:, record_ids])
        return low, high, unpack_indices(self.low_byte[record_ids], self.bits)
