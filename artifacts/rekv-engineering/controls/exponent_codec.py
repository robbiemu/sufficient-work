"""Word-exact BF16 K/V records with exponent bitplanes and indexed escapes."""

from dataclasses import dataclass

import numpy as np

WIDTH = 128
WORDS_PER_CODE = 32
ALIGNMENT = 128


def align(size):
    return ((size + ALIGNMENT - 1) // ALIGNMENT) * ALIGNMENT


@dataclass(frozen=True)
class PackedOperand:
    stream: np.ndarray
    directory: np.ndarray
    suffix: np.ndarray
    tile_rows: int
    bits: int
    coded_records: int
    stored_escapes: int
    payload_bytes: int

    def ledger(self):
        return {
            "bits_per_exponent_code": self.bits,
            "rows_per_record": self.tile_rows,
            "raw_records": len(self.directory) - self.coded_records,
            "coded_records": self.coded_records,
            "stored_escape_exponents": self.stored_escapes,
            "record_payload_bytes": self.payload_bytes,
            "record_alignment_bytes": self.stream.nbytes - self.payload_bytes,
            "directory_bytes": self.directory.nbytes,
            "raw_suffix_bytes": self.suffix.nbytes,
            "resident_bytes": self.stream.nbytes + self.directory.nbytes + self.suffix.nbytes,
            "line_rounded_resident_bytes": sum(
                align(x.nbytes) for x in (self.stream, self.directory, self.suffix)
            ),
        }


def _encode_record(words, bits):
    flat = words.reshape(-1)
    raw = flat.astype("<u2", copy=False).tobytes()
    exp = ((flat >> 7) & 255).astype(np.int32)
    count = np.bincount(exp, minlength=256)
    cumulative = np.pad(np.cumsum(count), (1, 0))
    escape_code = (1 << bits) - 1
    # A sliding window finds the best consecutive exponent set on this sealed tile.
    bias = int(np.argmax(cumulative[escape_code:] - cumulative[:-escape_code]))
    in_range = (exp >= bias) & (exp < bias + escape_code)
    escapes = exp[~in_range].astype(np.uint8)
    # Each 32-word group uses one uint16 prefix into the local escape array.
    groups = len(flat) // WORDS_PER_CODE
    sign_bytes = len(flat)
    plane_bytes = 4 * bits * groups
    prefix_bytes = 2 * groups
    if (len(escapes) >= 1 << 16 or
            align(sign_bytes + plane_bytes + prefix_bytes + escapes.nbytes) >= len(raw)):
        return -1, raw, 0

    sm = ((flat & 127) | ((flat >> 8) & 128)).astype(np.uint8)
    codes = np.where(in_range, exp - bias, escape_code).reshape(groups, WORDS_PER_CODE)
    plane_shift = np.arange(WORDS_PER_CODE, dtype=np.uint32)
    planes = [
        np.bitwise_or.reduce((((codes >> p) & 1).astype(np.uint32)) << plane_shift, axis=1)
        for p in range(bits)
    ]
    run = (~in_range).reshape(groups, WORDS_PER_CODE).sum(axis=1)
    prefix = np.concatenate(([0], np.cumsum(run[:-1]))).astype("<u2")
    payload = b"".join((sm.tobytes(), np.asarray(planes, dtype="<u4").tobytes(),
                       prefix.tobytes(), escapes.tobytes()))
    return bias, payload, len(escapes)


def pack_operand(words, sealed_rows, tile_rows, bits):
    if words.dtype != np.uint16 or words.ndim != 2 or words.shape[1] != WIDTH:
        raise ValueError("expected token-major uint16 BF16 words")
    if tile_rows not in (64, 128, 256) or bits not in (3, 4):
        raise ValueError("unsupported lossless record layout")
    if not 0 <= sealed_rows < len(words):
        raise ValueError("the current row must be in the raw suffix")
    records = sealed_rows // tile_rows
    directory = np.empty((records, 2), dtype=np.int32)
    stream = bytearray()
    payload_bytes = coded_records = stored_escapes = 0
    for record in range(records):
        start = record * tile_rows
        bias, payload, escapes = _encode_record(words[start:start + tile_rows], bits)
        if len(stream) >= (1 << 31):
            raise ValueError("packed stream offset exceeds signed 32-bit directory")
        directory[record] = len(stream), bias
        payload_bytes += len(payload)
        coded_records += bias >= 0
        stored_escapes += escapes
        stream.extend(payload)
        stream.extend(bytes(align(len(payload)) - len(payload)))
    suffix = np.ascontiguousarray(words[records * tile_rows:])
    return PackedOperand(np.frombuffer(stream, dtype=np.uint8), directory, suffix,
                         tile_rows, bits, coded_records, stored_escapes, payload_bytes)


def unpack_operand(packed):
    """Reference decode with NumPy plane expansion and sequential escape checks."""
    words_per_tile = packed.tile_rows * WIDTH
    groups = words_per_tile // WORDS_PER_CODE
    escape_code = (1 << packed.bits) - 1
    raw = np.empty((len(packed.directory) * packed.tile_rows, WIDTH), dtype=np.uint16)
    for record, (offset, bias) in enumerate(packed.directory):
        at = slice(record * packed.tile_rows, (record + 1) * packed.tile_rows)
        if bias < 0:
            raw[at] = np.frombuffer(packed.stream, dtype="<u2", count=words_per_tile,
                                    offset=offset).reshape(-1, WIDTH)
            continue
        sm = np.frombuffer(packed.stream, dtype=np.uint8, count=words_per_tile, offset=offset)
        plane_offset = offset + words_per_tile
        planes = np.frombuffer(packed.stream, dtype="<u4", count=packed.bits * groups,
                               offset=plane_offset)
        planes = planes.reshape(packed.bits, groups)
        lanes = np.arange(WORDS_PER_CODE, dtype=np.uint32)
        codes = np.bitwise_or.reduce(
            (((planes[:, :, None] >> lanes) & 1) << np.arange(packed.bits, dtype=np.uint32)[:, None, None]),
            axis=0,
        ).reshape(-1)
        holes = codes == escape_code
        prefix_offset = plane_offset + planes.nbytes
        prefix = np.frombuffer(packed.stream, dtype="<u2", count=groups, offset=prefix_offset)
        counts = holes.reshape(groups, WORDS_PER_CODE).sum(axis=1)
        if not np.array_equal(prefix, np.concatenate(([0], np.cumsum(counts[:-1])))):
            raise ArithmeticError("wrong escape prefix")
        exps = (codes + bias).astype(np.uint16)
        escape_offset = prefix_offset + prefix.nbytes
        exps[holes] = np.frombuffer(packed.stream, dtype=np.uint8, count=int(holes.sum()),
                                    offset=escape_offset)
        sm = sm.astype(np.uint16)
        raw[at] = ((sm & 127) | ((sm & 128) << 8) | (exps << 7)).reshape(-1, WIDTH)
    return np.concatenate((raw, packed.suffix))


def pack_pair(k, v, sealed_rows, tile_rows, bits):
    if k.shape != v.shape:
        raise ValueError("K/V lengths differ")
    return tuple(pack_operand(words, sealed_rows, tile_rows, bits) for words in (k, v))
