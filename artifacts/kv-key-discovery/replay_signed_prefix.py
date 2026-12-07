#!/usr/bin/env python3
"""Price centered exact exponents and losslessly compressed sign columns."""

from dataclasses import dataclass
import lzma
from pathlib import Path
import struct
import sys
import zlib

import numpy as np

import replay_split_prefix as base


SIGN_BYTES = base.D // 8
PAGE = base.PAGE
LINE = base.LINE
D = base.D
RAW_BYTES = PAGE * D * 2
MANTISSA_BYTES = PAGE * D * 7 // 8
HEADER = struct.Struct("<HHB")
SIGN_LZ = [{"id": lzma.FILTER_LZMA2, "preset": 1, "dict_size": 16384}]


def huffman(source):
    compressor = zlib.compressobj(level=6, wbits=-15, strategy=zlib.Z_HUFFMAN_ONLY)
    return compressor.compress(source) + compressor.flush()


@dataclass(frozen=True)
class SignedTile:
    head: bytes

    @classmethod
    def encode(cls, page):
        exponent = ((page >> 7) & 255).astype(np.uint8)
        counts = np.zeros((D, 256), dtype=np.uint8)
        np.add.at(counts, (np.arange(D)[None, :], exponent), 1)
        center = counts.argmax(1).astype(np.uint8)
        exp_data = huffman((exponent - center).tobytes())
        signs = (page >> 15).astype(np.uint8)
        dominant = (signs.sum(0) >= PAGE // 2).astype(np.uint8)
        residual = np.packbits((signs ^ dominant).T, axis=1, bitorder="little").tobytes()
        candidates = [
            residual,
            zlib.compress(residual, level=9),
            lzma.compress(residual, format=lzma.FORMAT_RAW, filters=SIGN_LZ),
        ]
        choice = min(range(len(candidates)), key=lambda i: len(candidates[i]))
        sign_data = candidates[choice]
        header = HEADER.pack(len(exp_data), len(sign_data), choice)
        predictor = np.packbits(dominant, bitorder="little").tobytes()
        payload = header + center.tobytes() + predictor + exp_data + sign_data
        return cls(base.packed.pad(payload))

    def decode(self):
        esize, ssize, codec = HEADER.unpack_from(self.head)
        start = HEADER.size
        center = np.frombuffer(self.head, dtype=np.uint8, count=D, offset=start)
        start += D
        predictor = np.unpackbits(
            np.frombuffer(self.head, dtype=np.uint8, count=SIGN_BYTES, offset=start),
            bitorder="little",
        )
        start += SIGN_BYTES
        exp_data = zlib.decompress(self.head[start:start + esize], wbits=-15)
        start += esize
        sign_data = self.head[start:start + ssize]
        if codec == 1:
            sign_data = zlib.decompress(sign_data)
        if codec == 2:
            sign_data = lzma.decompress(sign_data, format=lzma.FORMAT_RAW, filters=SIGN_LZ)
        assert codec in (0, 1, 2) and len(exp_data) == PAGE * D
        sign_columns = np.frombuffer(sign_data, dtype=np.uint8).reshape(D, PAGE // 8)
        sign = np.unpackbits(sign_columns, axis=1, bitorder="little").T ^ predictor
        exponent = np.frombuffer(exp_data, dtype=np.uint8).reshape(PAGE, D) + center
        return exponent, sign


@dataclass(frozen=True)
class SignedPlan:
    blocks: tuple
    raw_pages: np.ndarray
    bytes_by_page: np.ndarray
    full_bytes: int
    method: str = "signed"

    @classmethod
    def encode(cls, words):
        pages = words.reshape(-1, PAGE, D)
        tiles = tuple(SignedTile.encode(page) for page in pages)
        sizes = np.array([len(tile.head) for tile in tiles], dtype=np.int64)
        assert np.all(sizes % LINE == 0)
        raw_pages = sizes + MANTISSA_BYTES >= RAW_BYTES
        for i, tile in enumerate(tiles):
            if not raw_pages[i]:
                exponent, sign = tile.decode()
                assert np.array_equal(exponent, (pages[i] >> 7) & 255)
                assert np.array_equal(sign, pages[i] >> 15)
        total = np.where(raw_pages, RAW_BYTES, sizes + MANTISSA_BYTES)
        return cls(tiles, raw_pages, sizes, int(total.sum()))

    def fixed(self, first, rows):
        directory = base.directory_bytes(rows, self.method)
        raw = int(self.raw_pages.sum()) * RAW_BYTES
        exp_sign = int(self.bytes_by_page[~self.raw_pages].sum())
        mantissa = first * PAGE * D // 8 * int((~self.raw_pages).sum())
        assert self.full_bytes == raw + exp_sign + int((~self.raw_pages).sum()) * MANTISSA_BYTES
        return directory, raw, exp_sign, mantissa


@dataclass(frozen=True)
class SignedCache:
    metadata: bytes
    stream: bytes

    @classmethod
    def encode(cls, words, widths, plan, levels, allocation):
        mantissa = (words & 127).astype(np.uint8)
        stream, offsets = bytearray(), []
        for page, block in enumerate(plan.blocks):
            rows = slice(page * PAGE, (page + 1) * PAGE)
            start = len(stream)
            assert start % LINE == 0
            if plan.raw_pages[page]:
                stream.extend(words[rows].astype("<u2").tobytes())
                offsets.append((start << 16) | 65535)
                continue
            offsets.append((start << 16) | (len(block.head) // LINE))
            stream.extend(block.head)
            prev_level = 0
            prev_width = np.full((PAGE, D), 7, dtype=np.uint16)
            for lev in levels:
                if lev == prev_level:
                    continue
                width = widths[lev][rows]
                stream.extend(base.pack_band(mantissa[rows], base.band_mask(width, prev_width)))
                prev_level, prev_width = lev, width
        offsets.append(len(stream) << 16)
        layout = (base.ALLOCATION.index(allocation) << 8) | sum(1 << lev for lev in levels)
        header = struct.pack("<QQ", len(words), layout)
        metadata = base.packed.pad(header + np.array(offsets, dtype="<u8").tobytes())
        assert len(metadata) == base.directory_bytes(len(words), plan.method)
        assert len(stream) == plan.full_bytes
        return cls(metadata, bytes(stream))

    def read(self, refinement_lines=None):
        n, layout = struct.unpack_from("<QQ", self.metadata)
        allocation = base.ALLOCATION[(layout >> 8) & 7]
        levels = tuple(lev for lev in range(8) if layout & (1 << lev))
        entries = np.frombuffer(self.metadata, dtype="<u8", offset=16, count=n // PAGE + 1)
        words = np.empty((n, D), dtype=np.uint16)
        row_level = np.full(n, -1, dtype=np.int8)
        bytes_read = len(self.metadata)
        for page, entry in enumerate(entries[:-1]):
            start, size = divmod(int(entry), 65536)
            end = int(entries[page + 1]) >> 16
            rows = slice(page * PAGE, (page + 1) * PAGE)
            if size == 65535:
                assert end - start == RAW_BYTES
                words[rows] = np.frombuffer(self.stream, dtype="<u2", count=PAGE * D, offset=start).reshape(PAGE, D)
                bytes_read += RAW_BYTES
                row_level[rows] = 7
                continue
            band_start = start + size * LINE
            exponents, signs = SignedTile(self.stream[start:band_start]).decode()
            bytes_read += band_start - start
            widths = base.exact_widths(exponents, levels, allocation)
            live = np.ones(PAGE, dtype=bool)
            code = signs << 7
            previous_level = 0
            previous_width = np.full((PAGE, D), 7, dtype=np.uint16)
            for i, lev in enumerate(levels):
                width = D * (lev - previous_level) // 8
                if width == 0:
                    assert i == 0 and lev == 0
                    row_level[rows] = 0
                    continue
                band_end = band_start + PAGE * width
                if i == 0 or refinement_lines is None:
                    data = self.stream[band_start:band_end]
                    current = np.ones(PAGE, dtype=bool)
                    bytes_read += band_end - band_start
                else:
                    selected = refinement_lines[lev][page]
                    data = bytearray(PAGE * width)
                    for line in np.flatnonzero(selected):
                        a = int(line) * LINE
                        data[a:a + LINE] = self.stream[band_start + a:band_start + a + LINE]
                    bytes_read += int(selected.sum()) * LINE
                    first = np.arange(PAGE) * width // LINE
                    last = (np.arange(PAGE) * width + width - 1) // LINE
                    current = selected[first] & selected[last]
                live &= current
                row_level[rows][live] = lev
                decoded = base.unpack_band(data, base.band_mask(widths[lev], previous_width))
                code[live] |= decoded[live]
                previous_level, previous_width = lev, widths[lev]
                band_start = band_end
            assert band_start == end
            words[rows] = base.words_from_parts(exponents, code)
        assert np.all(row_level >= 0)
        return words, row_level, bytes_read


def main():
    exponent = base.ExponentPlan
    cache = base.PackedCache
    class ExponentPlan:
        @classmethod
        def encode(cls, words, method):
            if method == "signed":
                return SignedPlan.encode(words)
            return exponent.encode(words, method)

    class PackedCache:
        @classmethod
        def encode(cls, words, widths, plan, levels, allocation):
            if plan.method == "signed":
                return SignedCache.encode(words, widths, plan, levels, allocation)
            return cache.encode(words, widths, plan, levels, allocation)

    base.EXPONENTS += ("signed",)
    base.ExponentPlan = ExponentPlan
    base.PackedCache = PackedCache
    previous_write = base.write_gzip

    def output(path, receipt):
        receipt["base_source_sha256"] = base.sha(Path(base.__file__))
        receipt["source_sha256"] = base.sha(Path(__file__))
        receipt["format"] = "signed tile exponent_bytes include the exact signs"
        previous_write(path, receipt)

    base.write_gzip = output
    base.main()


if __name__ == "__main__":
    main()

