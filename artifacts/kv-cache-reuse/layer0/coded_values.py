"""Physical mixed 4/6/8/16 value format used by the greedy comparator."""
import struct

import numpy as np

import kv_cert_intervals as ci
from replay_kv_coded_value_scan import pack, quantize, unpack
from physical import DIM, LINE, align, unpack as bf16_widen

TAG_WIDTHS = np.array((4, 6, 8, 16), dtype=np.uint8)
HEADER = struct.Struct("<8sQQQ")
MAGIC = b"MIXEDVL1"
BUDGET = 0.045


def pack_values(path, words):
    assert len(words) % LINE == 0
    values = bf16_widen(words).astype(np.float64)
    widths = np.full(len(words), 16, dtype=np.uint8)
    scales = np.zeros(len(words), dtype="<f4")
    field = np.zeros((len(words), DIM), dtype=np.uint8)
    reference = values.copy()
    peak = np.max(np.abs(values), axis=1)
    target = np.maximum(0, ci.down(ci.down(BUDGET) * ci.norm_bounds(values)[0]))
    for width in (4, 6, 8):
        remaining = np.flatnonzero(widths == 16)
        codes, scale = quantize(values[remaining], peak[remaining], width)
        restored = codes.astype(np.float64) * scale.astype(np.float64)[:, None]
        accept = (ci.distance_upper(restored, values[remaining]) <= target[remaining]) | (peak[remaining] == 0)
        accepted = remaining[accept]
        widths[accepted] = width
        scales[accepted] = scale[accept]
        packed = pack(codes[accept], width)
        field[accepted, :packed.shape[1]] = packed
        reference[accepted] = restored[accept]
    lengths = (DIM // 8) * widths.astype(np.int64) + 4 * (widths < 16)
    tags = np.searchsorted(TAG_WIDTHS, widths).astype(np.uint8).reshape(-1, 4)
    packed_tags = (tags[:, 0] | tags[:, 1] << 2 | tags[:, 2] << 4 | tags[:, 3] << 6).reshape(-1, LINE//4)
    records = []
    for page, track in enumerate(packed_tags):
        block = bytearray(track.tobytes())
        for p in range(page * LINE, (page + 1) * LINE):
            if widths[p] == 16:
                block.extend(words[p].tobytes())
            else:
                block.extend(scales[p:p+1].tobytes())
                block.extend(field[p, :lengths[p]-4].tobytes())
        records.append(block.ljust(align(len(block)), b"\0"))
    starts = np.r_[0, np.cumsum([len(rec) for rec in records])].astype("<u8")
    header = HEADER.pack(MAGIC, len(words), DIM, LINE) + starts.tobytes()
    header = header.ljust(align(len(header)), b"\0")
    with path.open("wb") as stream:
        stream.write(header)
        stream.writelines(records)
    assert path.stat().st_size == len(header) + int(starts[-1])
    np.testing.assert_array_equal(read_values(path), reference)
    counts = {str(width):int(np.count_nonzero(widths == width)) for width in TAG_WIDTHS}
    return dict(file_bytes=path.stat().st_size, widths=counts, metadata_bytes=len(header))


def read_values(path):
    blob = path.read_bytes()
    magic, n, dim, rows = HEADER.unpack_from(blob)
    assert magic == MAGIC and dim == DIM and rows == LINE
    directory = np.frombuffer(blob, dtype="<u8", count=n // LINE + 1, offset=HEADER.size)
    start = align(HEADER.size + directory.nbytes)
    out = np.empty((n, DIM), dtype=np.float64)
    for page in range(n // LINE):
        block = np.frombuffer(blob[start+int(directory[page]):start+int(directory[page+1])], dtype=np.uint8)
        tags = ((block[:LINE//4, None] >> np.arange(0, 8, 2, dtype=np.uint8)) & 3).ravel()
        width = TAG_WIDTHS[tags]
        length = (DIM // 8) * width.astype(np.int64) + 4 * (width < 16)
        row_start = LINE//4 + np.r_[0, np.cumsum(length[:-1])]
        output = out[page*LINE:(page+1)*LINE]
        for bits in TAG_WIDTHS:
            left = row_start[width == bits, None]
            if bits == 16:
                raw = block[left + np.arange(DIM * 2)].view("<u2")
                output[width == bits] = bf16_widen(raw)
            else:
                size = DIM * int(bits) // 8
                alpha = block[left + np.arange(4)].view("<f4").ravel().astype(np.float64)
                codes = unpack(block[left + 4 + np.arange(size)], int(bits))
                output[width == bits] = codes.astype(np.float64) * alpha[:, None]
    return out
