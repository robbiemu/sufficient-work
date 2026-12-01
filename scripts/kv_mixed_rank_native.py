"""Native exact grouped BF16 suffix reads for the capped-bin replay."""

from ctypes import CDLL, byref, c_bool, c_size_t, c_void_p, POINTER
from dataclasses import dataclass, replace
from functools import cache

import numpy as np

from kv_bf16_rank_suffix import RankSuffix, bf16_bin_orders
from kv_narrow_bins import NarrowBins
from replay_kv_channel_bins import ChannelBins, bin_endpoints
from replay_kv_channel_rank_suffix import ALIGNMENT, RankedKeys, RECORD, WIDTH


class NativeMixedRanks:
    def __init__(self, path):
        self.lib = CDLL(str(path.resolve()))
        self.pack = self.lib.kv_mixed_rank_pack
        self.pack.argtypes = (c_void_p, c_void_p, c_void_p, c_size_t, c_void_p, c_size_t, POINTER(c_size_t))
        self.pack.restype = c_bool
        self.unpack = self.lib.kv_mixed_rank_unpack
        self.unpack.argtypes = (c_void_p, c_size_t, c_void_p, c_void_p, c_size_t, c_void_p)
        self.unpack.restype = c_bool

    def encode(self, words, lower, upper):
        """Produce the same bytes as the positional-integer reference."""
        words, lower, upper = (self.as_words(array) for array in (words, lower, upper))
        if words.shape != lower.shape or words.shape != upper.shape:
            raise ValueError("source and ordinal bounds must share a shape")
        payload = np.empty(words.nbytes, dtype=np.uint8)
        bits = c_size_t()
        ok = self.pack(words.ctypes.data, lower.ctypes.data, upper.ctypes.data, words.size,
                       payload.ctypes.data, len(payload), byref(bits))
        if not ok:
            raise ValueError("a BF16 key did not lie in a finite rank bin")
        return payload[:(bits.value + 7) // 8], bits.value

    def decode(self, payload, lower, upper):
        lower, upper = self.as_words(lower), self.as_words(upper)
        payload = np.asarray(payload)
        if lower.shape != upper.shape or payload.dtype != np.uint8 or payload.ndim != 1:
            raise ValueError("invalid shape or dtype in a mixed suffix record")
        payload = np.ascontiguousarray(payload)
        words = np.empty_like(lower)
        ok = self.unpack(payload.ctypes.data, len(payload), lower.ctypes.data, upper.ctypes.data, lower.size,
                         words.ctypes.data)
        if not ok:
            raise ValueError("a mixed suffix record has invalid bytes or bin bounds")
        return words

    @staticmethod
    def as_words(words):
        source = np.asarray(words)
        if source.dtype != np.uint16 or source.size % 8:
            raise ValueError("an ordinal array must contain full groups of eight uint16 words")
        return np.ascontiguousarray(source)


@cache
def mixed_codec(path):
    return NativeMixedRanks(path)


@dataclass(frozen=True)
class NativeMixedSuffix(RankSuffix):
    codec: NativeMixedRanks

    def read(self, record, lower, upper):
        if not 0 <= record < len(self.offsets) - 1:
            raise IndexError("mixed suffix record is outside the directory")
        start, stop = self.offsets[record:record + 2]
        return self.codec.decode(self.payload[start:stop], *bf16_bin_orders(lower, upper))


def aligned_rank_streams(suffix):
    """Give the tight payload and uint32 directory separate aligned stream origins."""
    def aligned_copy(array):
        padded_size = (array.nbytes + ALIGNMENT - 1) // ALIGNMENT * ALIGNMENT
        storage = np.zeros(padded_size + ALIGNMENT - 1, dtype=np.uint8)
        start = -storage.ctypes.data % ALIGNMENT
        view = storage[start:start + array.nbytes].view(array.dtype)
        np.copyto(view, array)
        if view.size and view.ctypes.data % ALIGNMENT:
            raise ArithmeticError("rank stream origin is unaligned")
        return view

    return replace(suffix, payload=aligned_copy(suffix.payload), offsets=aligned_copy(suffix.offsets))


def pack_keys(words, *, mixed_library=None, ordinary=None, bits=8):
    """Use the archived bin recipe with either one rank format or its byte-identical mixed implementation."""
    sealed = np.ascontiguousarray(words[:len(words) // RECORD * RECORD])
    if ordinary is None:
        enc = ChannelBins if bits == 8 else NarrowBins
        ordinary = RankedKeys.encode(sealed, enc.encode(sealed, bits))[0]
    if ordinary.fields.bits != bits:
        raise ValueError("ordinary input fields differ from the requested prefix width")
    if mixed_library is None:
        return ordinary
    codec = mixed_codec(mixed_library)
    coded = np.flatnonzero(~ordinary.raw_tag)
    lo, hi, ids = ordinary.fields.fields(slice(len(coded)))
    first, last = bf16_bin_orders(*bin_endpoints(lo, hi, ids, bits))
    records = sealed.reshape(-1, RECORD, WIDTH)
    encoded, offsets = [], [0]
    padding = size = t = 0
    for i, record in enumerate(records):
        if not ordinary.raw_tag[i]:
            payload, bits = codec.encode(record, first[t], last[t])
            encoded.append(payload)
            size += len(payload)
            padding += 8 * len(payload) - bits
            t += 1
        offsets.append(size)
    if t != len(coded) or size > np.iinfo(np.uint32).max:
        raise ArithmeticError("invalid mixed-rank directory")
    ordinary_lengths = np.diff(ordinary.suffix.offsets.astype(np.int64))
    if np.any(np.diff(offsets) > ordinary_lengths):
        raise ArithmeticError("a grouped rank record grew beyond the separate ranks")
    packed = np.concatenate(encoded) if encoded else np.empty(0, dtype=np.uint8)
    return replace(ordinary, suffix=NativeMixedSuffix(
        packed, np.asarray(offsets, dtype="<u4"), padding, codec,
    ))
