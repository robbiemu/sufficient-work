"""Exact chronological uint8 cells and append-only, self-describing frames."""
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import zlib

import numpy as np

from upstream8 import (END, FRAME, LEAF, LINE, MAX_COUNT, ROOT, ROW, SLOTS,
                       FormatError, aligned, digest, line_size, p, put, read_at, require)

DIM = 128
ENDPOINTS = 2 * DIM * 2
RAW = ENDPOINTS + LEAF * DIM
MAX_PAYLOAD = RAW + 128
I64 = (1 << 63) - 1


@dataclass(frozen=True)
class CellBlock:
    endpoints: bytes
    codes: bytes

    def canonical(self):
        return self.endpoints + self.codes


def seal8(words):
    require(words.shape == (LEAF, DIM) and words.dtype.str == "<u2", "original block shape or dtype")
    grid = p.native_grid(words)
    keys = p.integers(words, grid)
    lo, hi = keys.min(axis=0), keys.max(axis=0)
    # Each magnitude is below 2**53 after the frozen exact integer conversion.
    span = hi - lo
    require(256 * int(span.max()) <= I64, "uint8 seal numerator range")
    codes = np.minimum(255, 256 * (keys-lo) // np.maximum(1, span)).astype(np.uint8)
    columns = np.arange(DIM)
    endpoints = np.stack((words[np.argmin(keys, axis=0), columns],
                          words[np.argmax(keys, axis=0), columns])).astype("<u2").tobytes()
    return CellBlock(endpoints, codes.tobytes()), grid


def root_bytes(count, grid, extent):
    return aligned(ROOT.pack(b"C8D1", 1, END.size, LEAF, DIM, grid, count, extent, line_size(count*END.size)))


def parse_root(data):
    require(len(data) == LINE and not any(data[ROOT.size:]), "descriptor size or padding")
    magic, version, ptr, rows, dim, grid, count, extent, directory = ROOT.unpack_from(data)
    require((magic, version, ptr, rows, dim) == (b"C8D1", 1, END.size, LEAF, DIM), "descriptor type")
    require(count <= MAX_COUNT and -133 <= grid <= 127, "descriptor count or grid")
    require(count or (grid == 0 and extent == 0), "empty descriptor fields")
    require(extent % LINE == 0 and directory == line_size(count*END.size), "descriptor extents")
    require(2*LINE*count <= extent <= count*(LINE+line_size(MAX_PAYLOAD)), "frame extent range")
    return count, grid, extent, directory


def transpose(codes):
    return np.frombuffer(codes, dtype=np.uint8).reshape(LEAF, DIM).T.tobytes()


def frame_bytes(ordinal, grid, layout, encoding, payload, checksum):
    extent = LINE + line_size(len(payload))
    header = FRAME.pack(b"C8F1", 1, layout, encoding, 8, LEAF, DIM, ordinal, grid, 0,
                        len(payload), RAW, extent, checksum)
    return aligned(header) + aligned(payload)


def restore_frame(frame, ordinal):
    view = memoryview(frame)
    require(len(view) >= LINE and len(view) % LINE == 0, "frame size")
    (magic, version, layout, encoding, bits, rows, dim, position, grid, reserved,
     length, raw_length, extent, checksum) = FRAME.unpack_from(view)
    require((magic, version, bits, rows, dim, reserved) == (b"C8F1", 1, 8, LEAF, DIM, 0), "frame schema")
    require(layout in (0,1) and encoding in (0,1), "unknown layout or encoding")
    require(position == ordinal and -133 <= grid <= 127, "frame ordinal or grid")
    require(raw_length == RAW and 0 < length <= MAX_PAYLOAD and
            len(view) == extent == LINE + line_size(length), "frame extents")
    require(not any(view[FRAME.size:LINE]) and not any(view[LINE+length:]), "frame padding")
    payload = view[LINE:LINE+length]
    if encoding:
        decoder = zlib.decompressobj()
        try:
            raw = decoder.decompress(payload, RAW+1)
        except zlib.error as exc:
            raise FormatError("invalid zlib stream") from exc
        require(decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail, "zlib stream extent")
        require(len(raw) == RAW, "zlib output extent")
        raw = memoryview(raw)
    else:
        require(length == RAW, "literal extent")
        raw = payload
    body = raw[ENDPOINTS:]
    block = CellBlock(bytes(raw[:ENDPOINTS]), transpose(body) if layout else bytes(body))
    require(sha256(block.canonical()).digest() == checksum, "canonical checksum")
    return block, grid, (layout, encoding, length)


def choose(block, ordinal, grid):
    require((len(block.endpoints), len(block.codes)) == (ENDPOINTS, LEAF*DIM), "canonical input shape")
    canonical = block.canonical()
    checksum = sha256(canonical).digest()
    candidates, winner = [], None
    for layout, raw in enumerate((canonical, block.endpoints+transpose(block.codes))):
        for encoding, payload in enumerate((raw, zlib.compress(raw, 9))):
            frame = frame_bytes(ordinal, grid, layout, encoding, payload, checksum)
            require(restore_frame(frame, ordinal) == (block, grid, (layout, encoding, len(payload))),
                    "candidate inversion")
            item = {"layout":layout, "encoding":encoding, "payload_B":len(payload),
                    "frame_B":len(frame), "frame_sha256":digest(frame)}
            key = (len(frame), layout, encoding)
            candidates.append(item)
            if winner is None or key < winner[0]:
                winner = key, frame, item
    return winner[1], {"selected":winner[2], "candidates":candidates,
                       "canonical_sha256":checksum.hex(), "two_deflate_input_B":2*RAW,
                       "four_inverse_output_B":4*RAW,
                       "four_inverse_payload_input_B":sum(v["payload_B"] for v in candidates)}


class Writer:
    def __init__(self, path):
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        self.root, self.ends, self.body = (path/n for n in ("root.bin", "ends.bin", "frames.bin"))
        self.initial_B = self.root.write_bytes(root_bytes(0,0,0))
        self.ends.write_bytes(b"")
        self.body.write_bytes(b"")

    def append(self, block, block_grid, source_bytes):
        with self.root.open("r+b", buffering=0) as desc, self.ends.open("r+b", buffering=0) as directory:
            root = read_at(desc, 0, LINE)
            count, grid, start, dir_size = parse_root(root)
            require(source_bytes == LEAF*ROW and count < MAX_COUNT, "input extent or block count")
            frame, rec = choose(block, count, block_grid)
            with self.body.open("ab", buffering=0) as stream:
                require(stream.tell() == start, "frame append pointer")
                written = stream.write(frame)
                require(written == len(frame), "short frame write")
            stop = start+written
            page, slot = divmod(count, SLOTS)
            require(dir_size == (page+bool(slot))*LINE, "directory append extent")
            prior = read_at(directory, page*LINE, LINE) if slot else b""
            line = bytearray(prior) if slot else bytearray(LINE)
            require(not any(line[slot*END.size:]), "occupied unallocated slot")
            if slot:
                require(END.unpack_from(line, (slot-1)*END.size)[0] == start, "previous pointer")
            END.pack_into(line, slot*END.size, stop)
            count_write = put(directory, page*LINE, line)
            prefix_grid = min(grid, block_grid) if count else block_grid
            root_write = put(desc, 0, root_bytes(count+1, prefix_grid, stop))
        rec.update({"seal":count+1, "first_row":count*LEAF, "block_grid":block_grid,
                    "prefix_grid":prefix_grid, "start_B":start, "end_B":stop,
                    "directory_extent_B":line_size((count+1)*END.size),
                    "writer":{"original_sealed_K_B":source_bytes, "frame_write_B":written,
                              "descriptor_prior_read_B":len(root), "descriptor_write_B":root_write,
                              "directory_prior_line_read_B":len(prior), "directory_line_write_B":count_write}})
        return rec


def read_view(root_path, ends_path, body_path, expected_count):
    root = Path(root_path).read_bytes()
    count, grid, extent, dir_size = parse_root(root)
    require(count == expected_count, "unexpected eligible block count")
    directory = Path(ends_path).read_bytes()
    require(len(directory) == dir_size and not any(directory[END.size*count:]), "directory extent or padding")
    state = sha256(root)
    state.update(directory)
    canonical = sha256()
    blocks, grids = [], []
    start = biggest = deflated = literals = transpositions = 0
    with Path(body_path).open("rb", buffering=0) as body:
        for ordinal in range(count):
            stop, = END.unpack_from(directory, ordinal*END.size)
            require(start < stop <= extent and stop % LINE == 0 and
                    stop-start <= LINE+line_size(MAX_PAYLOAD), "directory pointer")
            frame = read_at(body, start, stop-start)
            block, block_grid, (layout, encoding, length) = restore_frame(frame, ordinal)
            state.update(frame)
            canonical.update(block.canonical())
            blocks.append(block)
            grids.append(block_grid)
            biggest = max(biggest, len(frame))
            deflated += length if encoding else 0
            literals += int(encoding == 0)
            transpositions += layout
            start = stop
    require(start == extent and (not count or min(grids) == grid), "final extent or cumulative grid")
    sources = {"fine_descriptor_B":len(root), "fine_directory_B":len(directory), "fine_frames_B":extent}
    rec = {"count":count, "prefix_grid":grid, "source_bytes":sources, "cold_fine_B":sum(sources.values()),
           "stored_prefix_sha256":state.hexdigest(), "canonical_blocks_sha256":canonical.hexdigest(),
           "retained_decoded_block_payload_B":count*RAW, "largest_frame_B":biggest,
           "literal_frames":literals, "coordinate_major_frames":transpositions,
           "zlib_payload_input_B":deflated,"decoded_canonical_output_B":count*RAW,
           "descriptor_plus_directory_while_decoding_B":len(root)+len(directory)}
    return blocks, rec
