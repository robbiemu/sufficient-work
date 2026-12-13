"""Self-describing lossless fine cells in immutable block frames and a paid offset directory."""
from hashlib import sha256
from pathlib import Path
import struct
from types import SimpleNamespace
import zlib

from frozen import Block, DESC, LEAF, LINE, aligned, digest, packed_codes, unpack_codes

RAW = 8704
ENDPOINT = 512
PLANE = 4096
ROOT = struct.Struct("<4sBBHHhIQQ")
FRAME = struct.Struct("<4sBBBBHHIhHIII32s")
END = struct.Struct("<Q")
SLOTS = LINE // END.size
MAX_COUNT = (2**32 - 1) // LEAF
MAX_PAYLOAD = RAW + 128


class FormatError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise FormatError(message)


def line_size(n):
    return ((n + LINE - 1) // LINE) * LINE


def root_bytes(count, grid, extent):
    return aligned(ROOT.pack(b"AFL1", 1, 8, LEAF, 128, grid, count, extent, line_size(8*count)))


def parse_root(raw):
    require(len(raw) == LINE and not any(raw[ROOT.size:]), "descriptor size or padding")
    magic, version, ptr, rows, dim, grid, count, extent, directory = ROOT.unpack_from(raw)
    require((magic, version, ptr, rows, dim) == (b"AFL1", 1, 8, LEAF, 128), "descriptor type")
    require(count <= MAX_COUNT and -133 <= grid <= 127, "descriptor count or grid")
    require(count or (grid == 0 and extent == 0), "noncanonical empty descriptor")
    require(extent % LINE == 0 and directory == line_size(8*count), "descriptor extents")
    require(2*LINE*count <= extent <= count*(LINE+line_size(MAX_PAYLOAD)), "descriptor range")
    return count, grid, extent, directory


def canonical(block):
    return block.endpoints + block.high + block.low


def canonical_digest(block):
    hasher = sha256(block.endpoints)
    hasher.update(block.high)
    hasher.update(block.low)
    return hasher.digest()


def layouts(block):
    if (len(block.endpoints), len(block.high), len(block.low)) != (ENDPOINT, PLANE, PLANE):
        raise FormatError("invalid input fine block")
    cells = 4*unpack_codes(block.high, 2, LEAF) + unpack_codes(block.low, 2, LEAF)
    return canonical(block), block.endpoints + packed_codes(cells, 4).tobytes()


def frame_bytes(ordinal, grid, layout, encoding, payload, checksum):
    extent = LINE + line_size(len(payload))
    header = FRAME.pack(b"AFF1", 1, layout, encoding, 0, LEAF, 128, ordinal, grid, 0,
                        len(payload), RAW, extent, checksum)
    return aligned(header) + aligned(payload)


def restore_frame(frame, ordinal):
    view = memoryview(frame)
    require(len(view) >= LINE and len(view) % LINE == 0, "frame size")
    (magic, version, layout, encoding, flags, rows, dim, position, grid, reserved,
     length, raw_length, extent, checksum) = FRAME.unpack_from(view)
    require((magic, version, flags, rows, dim, reserved) == (b"AFF1", 1, 0, LEAF, 128, 0),
            "frame type or shape")
    require(layout in (0, 1) and encoding in (0, 1), "unknown frame selector")
    require(position == ordinal and -133 <= grid <= 127, "frame ordinal or grid")
    require(raw_length == RAW and 0 < length <= MAX_PAYLOAD and
            len(view) == extent == LINE + line_size(length), "frame extents")
    require(not any(view[FRAME.size:LINE]) and not any(view[LINE+length:]), "frame padding")
    payload = view[LINE:LINE+length]
    if encoding:
        stream = zlib.decompressobj()
        try:
            raw = stream.decompress(payload, RAW + 1)
        except zlib.error as exc:
            raise FormatError("invalid zlib stream") from exc
        require(stream.eof and not stream.unused_data and not stream.unconsumed_tail, "zlib stream extent")
        require(len(raw) == RAW, "decoded extent")
        raw = memoryview(raw)
    else:
        require(length == RAW, "literal extent")
        raw = payload
    endpoints = bytes(raw[:ENDPOINT])
    if layout == 0:
        block = Block(endpoints, bytes(raw[ENDPOINT:ENDPOINT+PLANE]), bytes(raw[ENDPOINT+PLANE:]))
    else:
        cells = unpack_codes(raw[ENDPOINT:], 4, LEAF)
        block = Block(endpoints, packed_codes(cells >> 2, 2).tobytes(),
                      packed_codes(cells & 3, 2).tobytes())
    require(canonical_digest(block) == checksum, "canonical fine checksum")
    return block, grid, (layout, encoding, length)


def choose(block, ordinal, grid):
    options = []
    best = None
    selected = None
    checksum = canonical_digest(block)
    for layout, raw in enumerate(layouts(block)):
        for encoding, payload in enumerate((raw, zlib.compress(raw, level=9))):
            frame = frame_bytes(ordinal, grid, layout, encoding, payload, checksum)
            restored, out_grid, details = restore_frame(frame, ordinal)
            require(restored == block and out_grid == grid and details == (layout, encoding, len(payload)),
                    "candidate round trip")
            key = (len(frame), layout, encoding)
            item = {"layout": layout, "encoding": encoding, "payload_B": len(payload),
                    "frame_B": len(frame), "frame_sha256": digest(frame)}
            options.append(item)
            if best is None or key < best:
                best, selected, winner = key, frame, item
    return selected, {"candidates": options, "selected": winner, "canonical_fine_sha256": checksum.hex(),
                      "two_DEFLATE_input_B": 2*RAW, "four_inverse_output_B": 4*RAW,
                      "four_inverse_payload_input_B": sum(x["payload_B"] for x in options)}


def read_at(stream, offset, count):
    stream.seek(offset)
    value = stream.read(count)
    require(len(value) == count, "truncated stream")
    return value


def put(stream, offset, data):
    stream.seek(offset)
    n = stream.write(data)
    require(n == len(data), "short write")
    return n


class FineWriter:
    def __init__(self, directory):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.root = self.directory / "root.bin"
        self.ends = self.directory / "ends.bin"
        self.body = self.directory / "frames.bin"
        self.initial_B = self.root.write_bytes(root_bytes(0, 0, 0))
        self.ends.write_bytes(b"")
        self.body.write_bytes(b"")

    def append(self, block, block_grid, source_K_B):
        with self.root.open("r+b", buffering=0) as root, self.ends.open("r+b", buffering=0) as ends:
            header = read_at(root, 0, LINE)
            count, grid, start, dir_extent = parse_root(header)
            require(count < MAX_COUNT and source_K_B == LEAF*256, "append source or limit")
            frame, record = choose(block, count, block_grid)
            with self.body.open("ab", buffering=0) as frames:
                require(frames.tell() == start, "append pointer")
                n = frames.write(frame)
                require(n == len(frame), "short frame write")
            stop = start+n
            page, slot = divmod(count, SLOTS)
            require(dir_extent == (page + bool(slot))*LINE, "directory append extent")
            prior = read_at(ends, page*LINE, LINE) if slot else b""
            line = bytearray(prior) if slot else bytearray(LINE)
            require(not any(line[slot*END.size:]), "directory unoccupied suffix")
            if slot:
                require(END.unpack_from(line, (slot-1)*END.size)[0] == start, "prior pointer")
            END.pack_into(line, slot*END.size, stop)
            dir_write = put(ends, page*LINE, line)
            new_grid = min(grid, block_grid) if count else block_grid
            desc_write = put(root, 0, root_bytes(count+1, new_grid, stop))
        record.update({"seal":count+1, "first_row":count*LEAF, "block_grid":block_grid, "prefix_grid":new_grid,
                       "start_B":start, "end_B":stop, "directory_extent_B":line_size(8*(count+1)),
                       "writer":{"original_sealed_K_B":source_K_B, "frame_write_B":n,
                                 "descriptor_prior_read_B":len(header), "descriptor_write_B":desc_write,
                                 "directory_prior_line_read_B":len(prior), "directory_line_write_B":dir_write}})
        return record


def read_view(root_path, ends_path, body_path, expected_count):
    root = Path(root_path).read_bytes()
    count, grid, extent, dir_extent = parse_root(root)
    require(count == expected_count, "unexpected eligible prefix")
    directory = Path(ends_path).read_bytes()
    require(len(directory) == dir_extent and not any(directory[count*8:]), "directory size or padding")
    wire_hash = sha256(root)
    wire_hash.update(directory)
    legacy_header = aligned(DESC.pack(b"LP01", count*LEAF, grid))
    legacy_hash = sha256(legacy_header)
    blocks = []
    start = largest_frame = zipped_payload = codec_literal = nibble_count = 0
    minimum_grid = None
    with Path(body_path).open("rb", buffering=0) as body:
        for ordinal in range(count):
            stop, = END.unpack_from(directory, 8*ordinal)
            require(start < stop <= extent and stop % LINE == 0 and
                    stop-start <= LINE+line_size(MAX_PAYLOAD), "directory pointer")
            frame = read_at(body, start, stop-start)
            block, frame_grid, (layout, encoding, length) = restore_frame(frame, ordinal)
            wire_hash.update(frame)
            for field in (block.endpoints, block.high, block.low):
                legacy_hash.update(field)
            blocks.append(block)
            minimum_grid = frame_grid if minimum_grid is None else min(minimum_grid, frame_grid)
            largest_frame = max(largest_frame, len(frame))
            zipped_payload += length if encoding else 0
            codec_literal += int(encoding == 0)
            nibble_count += layout
            start = stop
    require(start == extent and (not count or minimum_grid == grid), "final extent or cumulative grid")
    charges = {"fine_descriptor_B":len(root), "fine_directory_B":len(directory), "fine_frames_B":start}
    record = {"count":count, "prefix_grid":grid, "sources":charges, "cold_fine_B":sum(charges.values()),
              "stored_prefix_sha256":wire_hash.hexdigest(), "legacy_planes_sha256":legacy_hash.hexdigest(),
              "legacy_decoded_payload_B":LINE+count*RAW, "largest_frame_B":largest_frame,
              "literal_frame_count":codec_literal, "nibble_frame_count":nibble_count,
              "zlib_payload_input_B":zipped_payload, "inverse_fine_output_B":count*RAW,
              "retained_descriptor_and_directory_during_decode_B":len(root)+len(directory)}
    return SimpleNamespace(header=legacy_header, blocks=blocks), record
