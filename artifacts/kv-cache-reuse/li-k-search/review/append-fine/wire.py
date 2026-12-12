"""Independent AFL1/AFF1 implementation, given the registered format and a byte source."""
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import zlib

import numpy as np

LINE = 128
DIM = 128
ROWS = 128
RAW = 8704
ENDPOINT = 512
PLANE = 4096


class Invalid(ValueError):
    pass


def need(ok, why):
    if not ok:
        raise Invalid(why)


def aligned(count):
    return LINE * ((count + LINE - 1) // LINE)


def filled(data, length):
    need(len(data) <= length, "extent too short")
    return data + bytes(length - len(data))


def uint(x, size):
    return x.to_bytes(size, "little")


def sint(x, size):
    return x.to_bytes(size, "little", signed=True)


def num(data, start, width, signed=False):
    return int.from_bytes(data[start:start+width], "little", signed=signed)


def sha(data):
    return sha256(data).hexdigest()


def valid_grid(grid):
    return -133 <= grid <= 127


def root_wire(count, grid, body_size):
    return filled(b"AFL1" + bytes((1, 8)) + uint(ROWS, 2) + uint(DIM, 2) + sint(grid, 2)
                  + uint(count, 4) + uint(body_size, 8) + uint(aligned(8*count), 8), LINE)


def root_fields(raw):
    need(len(raw) == LINE and raw[:10] == b"AFL1\x01\x08\x80\0\x80\0" and not any(raw[32:]),
         "root identity or fill")
    grid, count = num(raw, 10, 2, True), num(raw, 12, 4)
    extent, entries = num(raw, 16, 8), num(raw, 24, 8)
    need(entries == aligned(8*count) and extent % LINE == 0, "root extents")
    if count:
        need(valid_grid(grid) and extent >= 2*LINE*count, "nonempty root fields")
    else:
        need(grid == 0 and extent == 0, "empty root fields")
    return count, grid, extent, entries


def unpack_nibbles(layout):
    need(len(layout) == RAW, "nibble extent")
    positions = np.frombuffer(layout, "u1", offset=ENDPOINT)
    cells = np.empty((len(positions), 2), dtype="u1")
    cells[:, 0] = positions & 15
    cells[:, 1] = positions >> 4
    quads = cells.reshape(-1, 4)

    def pack_plane(values):
        return (values[:, 0] | (values[:, 1] << 2) | (values[:, 2] << 4) | (values[:, 3] << 6)).tobytes()

    return layout[:ENDPOINT] + pack_plane(quads >> 2) + pack_plane(quads & 3)


def to_nibbles(canonical):
    need(len(canonical) == RAW, "canonical extent")
    high = np.frombuffer(canonical, "u1", count=PLANE, offset=ENDPOINT)
    low = np.frombuffer(canonical, "u1", count=PLANE, offset=ENDPOINT+PLANE)
    # Each plane byte encodes four coordinates, from low to high bit-pair.
    codes = [(((high >> shift) & 3) << 2) | ((low >> shift) & 3) for shift in (0, 2, 4, 6)]
    output = np.empty((PLANE, 2), dtype="u1")
    output[:, 0] = codes[0] | (codes[1] << 4)
    output[:, 1] = codes[2] | (codes[3] << 4)
    return canonical[:ENDPOINT] + output.tobytes()


def compose_frame(seq, exponent, layout, codec, payload, canonical_digest):
    size = LINE + aligned(len(payload))
    head = (b"AFF1" + bytes((1, layout, codec, 0)) + uint(ROWS, 2) + uint(DIM, 2) + uint(seq, 4)
            + sint(exponent, 2) + bytes(2) + uint(len(payload), 4) + uint(RAW, 4)
            + uint(size, 4) + canonical_digest)
    return filled(head, LINE) + filled(payload, size-LINE)


def inverse(frame, seq):
    need(len(frame) >= 2*LINE and len(frame) % LINE == 0, "frame extent")
    need(frame[:5] == b"AFF1\x01" and frame[7:12] == b"\0\x80\0\x80\0", "frame identity or shape")
    layout, codec = frame[5:7]
    need(layout < 2 and codec < 2 and num(frame, 12, 4) == seq, "codec, layout or ordinal")
    exponent = num(frame, 16, 2, True)
    need(valid_grid(exponent) and not any(frame[18:20]) and not any(frame[64:LINE]), "grid or reserved")
    n, raw_size, frame_size = (num(frame, off, 4) for off in (20, 24, 28))
    need(n > 0 and raw_size == RAW and len(frame) == frame_size == LINE+aligned(n), "declared extents")
    need(not any(frame[LINE+n:]), "frame padding")
    payload = frame[LINE:LINE+n]
    if codec:
        try:
            stream = zlib.decompressobj()
            restored = stream.decompress(payload, RAW+1)
        except zlib.error as exc:
            raise Invalid("zlib stream") from exc
        need(stream.eof and not stream.unused_data and not stream.unconsumed_tail, "stream boundary")
    else:
        restored = payload
    need(len(restored) == RAW, "uncompressed length")
    canonical = unpack_nibbles(restored) if layout else restored
    need(sha256(canonical).digest() == frame[32:64], "canonical checksum")
    return canonical, exponent


def candidates(canonical, seq, exponent, native_nibbles=None):
    need(valid_grid(exponent) and len(canonical) == RAW, "candidate input")
    alternate = to_nibbles(canonical)
    if native_nibbles is not None:
        need(alternate == native_nibbles, "native independent nibble packing")
    digest = sha256(canonical).digest()
    selections = []
    for layout, data in enumerate((canonical, alternate)):
        for codec, payload in enumerate((data, zlib.compress(data, 9))):
            frame = compose_frame(seq, exponent, layout, codec, payload, digest)
            need(inverse(frame, seq) == (canonical, exponent), "candidate did not invert")
            result = {"layout":layout, "codec":codec, "payload_B":len(payload), "frame_B":len(frame),
                      "sha256":sha(frame)}
            selections.append(((len(frame), layout, codec), result, frame))
    _, chosen, frame = min(selections, key=lambda x:x[0])
    return frame, chosen, [x[1] for x in selections]


def directory(ends):
    entries = b"".join(uint(end, 8) for end in ends)
    return filled(entries, aligned(len(entries)))


def exact_read(port, start, length):
    port.seek(start)
    data = port.read(length)
    need(len(data) == length, "short read")
    return data


def exact_write(port, start, data):
    port.seek(start)
    need(port.write(data) == len(data), "short write")
    return len(data)


@dataclass(frozen=True)
class Block:
    endpoints: bytes
    high: bytes
    low: bytes


@dataclass(frozen=True)
class View:
    header: bytes
    blocks: tuple


def acquire(root, pointers, frames, call_blocks):
    desc = exact_read(root, 0, LINE)
    count, exponent, body_bytes, pointer_bytes = root_fields(desc)
    need(count == call_blocks, "prefix count")
    ends = exact_read(pointers, 0, pointer_bytes)
    need(not any(ends[8*count:]), "directory padding")
    pieces = []
    offset = 0
    minimum = None
    max_frame = 0
    captured = sha256(desc)
    captured.update(ends)
    legacy = filled(b"LP01" + uint(ROWS*count, 4) + sint(exponent, 2), LINE)
    canon_digest = sha256(legacy)
    for i in range(count):
        end = num(ends, i*8, 8)
        need(offset < end <= body_bytes and end % LINE == 0, "directory pointer")
        frame = exact_read(frames, offset, end-offset)
        raw, grid = inverse(frame, i)
        captured.update(frame)
        canon_digest.update(raw)
        pieces.append(Block(raw[:ENDPOINT], raw[ENDPOINT:ENDPOINT+PLANE], raw[ENDPOINT+PLANE:]))
        max_frame = max(max_frame, len(frame))
        minimum = grid if minimum is None else min(minimum, grid)
        offset = end
    need(offset == body_bytes and (0 if minimum is None else minimum) == exponent, "final root agreement")
    sources = {"descriptor_B":len(desc), "directory_B":len(ends), "frames_B":offset}
    report = {"sources":sources, "cold_B":sum(sources.values()), "wire_sha256":captured.hexdigest(),
              "canonical_sha256":canon_digest.hexdigest(), "canonical_B":LINE+RAW*count,
              "max_frame_B":max_frame, "blocks":count, "grid":exponent}
    return View(legacy, tuple(pieces)), report


def read_paths(paths, count):
    with Path(paths[0]).open("rb", buffering=0) as root, Path(paths[1]).open("rb", buffering=0) as directory_file, \
         Path(paths[2]).open("rb", buffering=0) as body:
        return acquire(root, directory_file, body, count)
