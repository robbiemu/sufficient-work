"""Immutable 128-row full-K frames, their append directory and byte receipts."""
from importlib.util import module_from_spec, spec_from_file_location
import struct
import zlib

import numpy as np

from protocol import LEAF, LINE, ROW, SEARCH, digest

path = SEARCH / "review" / "root-aggregate-controls" / "full_key_codecs.py"
spec = spec_from_file_location("frozen_full_key_layouts", path)
layouts = module_from_spec(spec)
spec.loader.exec_module(layouts)

# Separate backing streams: frame data, cumulative ends, and the fixed descriptor.
HEADER = struct.Struct("<4sBBHQQQ")
END = struct.Struct("<Q")
PER_LINE = LINE // END.size


def aligned(raw):
    return raw + bytes(-len(raw) % LINE)


def header(count, extent):
    return aligned(HEADER.pack(b"ABK1", 1, 8, LEAF, count, extent,
                               ((count + PER_LINE - 1) // PER_LINE) * LINE))


def choose(words):
    original = words.tobytes(order="C")
    candidates = []
    selected = best = None
    for code, name in layouts.NAMES.items():
        frame, payload = layouts.publish(words, code)
        restored = layouts.restore(frame)
        if restored != original:
            raise ArithmeticError(f"Full-K round trip failed for codec {code}")
        row = {"id": code, "codec": name, "payload_B": payload, "frame_B": len(frame),
               "frame_sha256": digest(frame), "padding_and_header_B": len(frame) - payload}
        candidates.append(row)
        if best is None or (len(frame), code) < (best["frame_B"], best["id"]):
            selected, best = frame, row
    return selected, {
        "rows": len(words), "raw_B": len(original), "original_words_sha256": digest(original),
        "candidates": candidates, "winner": best,
        "encode_input_B_summed_over_candidates": len(original) * len(candidates),
        "inverse_payload_input_B_summed_over_candidates": sum(c["payload_B"] for c in candidates),
        "inverse_output_B_summed_over_candidates": len(original) * len(candidates),
        "one_byte_per_bit_array_capacity_for_bit_transforms_B": len(original) * 8,
        "zlib_runtime": zlib.ZLIB_RUNTIME_VERSION,
    }


def native_prefix(words):
    raw = words.tobytes()
    zipped = zlib.compress(raw, 9)
    as_frame = aligned(struct.pack("<QQ", len(raw), len(zipped))) + aligned(zipped)
    if len(as_frame) < len(raw):
        stored = as_frame
        raw_n, zip_n = struct.unpack_from("<QQ", stored)
        decoded = zlib.decompress(stored[LINE:LINE+zip_n])
        assert len(decoded) == raw_n
        form = "native_zlib9"
    else:
        stored, decoded, form = raw, raw, "raw"
    assert decoded == raw
    return {"raw_B": len(raw), "selected_B": len(stored), "selected_form": form,
            "stored_sha256": digest(stored), "decoded_sha256": digest(decoded),
            "compressed_payload_B": len(zipped)}


class BlockArchive:
    """Every frozen prefix has the descriptor and directory that existed at its seal."""
    def __init__(self):
        self.body = bytearray()
        self.descriptor = header(0, 0)
        self.directory = bytearray()
        self.snapshots = [(self.descriptor, bytes(self.directory))]
        self.events = []

    def append(self, words):
        assert words.shape == (LEAF, 128) and words.dtype.str == "<u2"
        # One original backing fetch into a shared local block for all encoder trials.
        staged = words.copy()
        frame, record = choose(staged)
        count = len(self.events)
        magic, _, _, _, previous_count, previous_extent, _ = HEADER.unpack_from(self.descriptor)
        assert magic == b"ABK1" and previous_count == count and previous_extent == len(self.body)
        self.body.extend(frame)
        offset = count * END.size
        new_line = (count % PER_LINE) == 0
        if new_line:
            line = bytearray(LINE)
        else:
            line = bytearray(self.directory[-LINE:])
        END.pack_into(line, offset % LINE, len(self.body))
        if new_line:
            self.directory.extend(line)
        else:
            self.directory[-LINE:] = line
        self.descriptor = header(count + 1, len(self.body))
        self.snapshots.append((self.descriptor, bytes(self.directory)))
        record.update({"block": count, "first_row": count*LEAF,
                       "start_byte": previous_extent, "end_byte": len(self.body),
                       "writer": {"original_K_refetch_B": staged.nbytes, "frame_write_B": len(frame),
                                  "descriptor_prior_read_B": LINE, "descriptor_write_B": LINE,
                                  "directory_prior_line_read_B": 0 if new_line else LINE,
                                  "directory_line_write_B": LINE},
                       "descriptor_sha256": digest(self.descriptor),
                       "directory_sha256": digest(self.directory)})
        self.events.append(record)

    def read(self, count, raw_tail):
        descriptor, directory = self.snapshots[count]
        magic, version, ptrwidth, blocksize, found, extent, dir_bytes = HEADER.unpack_from(descriptor)
        assert (magic, version, ptrwidth, blocksize, found) == (b"ABK1", 1, 8, LEAF, count)
        assert len(descriptor) == LINE and not any(descriptor[HEADER.size:])
        assert len(directory) == dir_bytes == ((count + PER_LINE - 1) // PER_LINE) * LINE
        assert not any(directory[count * END.size:])
        assert 0 <= extent <= len(self.body)
        keys = bytearray()
        start = 0
        max_bit_array = 0
        source = memoryview(self.body)[:extent]
        for group in range(count):
            stop, = END.unpack_from(directory, group * END.size)
            assert start < stop <= extent and stop % LINE == 0
            frame = source[start:stop].tobytes()
            _, code, _, _, rows, _, _ = layouts.HEADER.unpack_from(frame)
            assert rows == LEAF
            decoded = layouts.restore(frame)
            assert len(decoded) == LEAF * ROW
            keys.extend(decoded)
            start = stop
            if code in (3, 5, 7):
                max_bit_array = LEAF * ROW * 8
        assert start == extent
        assert raw_tail.ndim == 2 and raw_tail.shape[1] == 128 and raw_tail.dtype.str == "<u2"
        keys.extend(raw_tail.tobytes(order="C"))
        ledger = {"descriptor_B": len(descriptor), "directory_B": len(directory),
                  "all_immutable_frames_B": extent, "unsealed_original_K_B": raw_tail.nbytes}
        info = {"blocks": count, "tail_rows": len(raw_tail), "sources": ledger, "cold_K_B": sum(ledger.values()),
                "descriptor_sha256": digest(descriptor), "directory_sha256": digest(directory),
                "decoded_K_sha256": digest(keys), "decoded_K_B": len(keys),
                "max_one_byte_per_bit_decode_array_B": max_bit_array}
        return np.frombuffer(keys, "<u2").reshape(-1, 128), info


def edge_fixture():
    base = np.zeros((LEAF, 128), dtype="<u2")
    base[0, :8] = [0, 0x8000, 1, 0x8001, 0x3f80, 0xbf80, 0x7f7f, 0xff7f]
    base[1, :] = base[0, ::-1]
    tail = base[:3]
    store = BlockArchive()
    for _ in range(17):
        store.append(base)
    values = []
    for count in (0, 1, 15, 16, 17):
        restored, info = store.read(count, tail)
        assert restored.tobytes() == base.tobytes() * count + tail.tobytes()
        assert info["sources"]["directory_B"] == ((count + 15)//16)*128
        values.append(info)
    assert [s["writer"]["directory_prior_line_read_B"] for s in store.events] == [0] + [LINE]*15 + [0]
    descriptor, directory = store.snapshots[1]
    zero_end = bytes(END.size) + directory[END.size:]
    bad_padding = directory[:-1] + b"x"
    rejected = []
    for name, candidate in (("zero_block_end", (descriptor, zero_end)),
                            ("directory_nonzero_alignment_padding", (descriptor, bad_padding)),
                            ("descriptor_nonzero_alignment_padding", (descriptor[:-1]+b"x", directory))):
        store.snapshots[1] = candidate
        try:
            store.read(1, tail)
        except AssertionError:
            rejected.append(name)
        else:
            raise ArithmeticError("Malformed append directory accepted")
    store.snapshots[1] = (descriptor, directory)
    return {"synthetic_signed_zero_and_extreme_word_cases": values,
            "malformed_views_rejected": rejected, "candidate_hashes_first_block": store.events[0]["candidates"]}


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    from protocol import save
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path, required=True)
    args = parser.parse_args()
    save(args.fixture, edge_fixture())
