"""Physical costs for complete exact 128-row layer-0 comparator formats."""

from collections import Counter
import zlib

import numpy as np

import check_mass_formats
import exact_formats as formats
from append import TILE_BYTES
from growth_store import PAGE, PAIR, PENDING
from physical import GROUPS, KEY_BYTES, LINE, align, rotate


packed = check_mass_formats.packed
PACKED_HEADER = 32
PACKED_ENTRY = 8
LAYOUTS = {
    **{f"{kind}_{mode}_{layout}": (kind, mode, layout)
       for kind in ("pre", "post") for mode in ("literal", "mixed") for layout in ("joint", "split")},
    "packed_first_key_literal_value": ("packed_first", "literal", "split"),
    "packed_deflate_key_literal_value": ("packed_deflate", "literal", "split"),
}


def updated_directory_bytes(header, entry, old_count, end_record=False):
    """Charge the leading header plus dirty aligned directory lines per seal."""
    begin = (header + entry * old_count) // LINE
    end = (header + entry * (old_count + int(end_record) + 1) - 1) // LINE
    return LINE * (end - begin + 1 + int(begin > 0))


def literal_or_predictive(rows, tokens):
    """Encode both candidates and physically round-trip their serialized records."""
    plain = formats.literal_page(rows)
    refs = formats.backrefs(tokens)
    coded_refs = zlib.compress(refs.tobytes(), level=6)
    same_token = (formats.predictive_page(rows, refs, 3, coded_refs) if len(coded_refs) < refs.nbytes
                  else formats.predictive_page(rows, refs, 2, refs.tobytes()))
    previous_ref = np.ones(PAGE, dtype="u1")
    previous_ref[0] = 0
    previous = formats.predictive_page(rows, previous_ref, 1)
    best = min((plain, previous, same_token), key=formats.length)
    scratch_input = rows.nbytes * 4
    literal_work = dict(codec_candidate_input_bytes=scratch_input, predictor_input_xor_words=0)
    mixed_work = dict(codec_candidate_input_bytes=3 * scratch_input + refs.nbytes,
                      predictor_input_xor_words=(PAGE - 1 + int(np.count_nonzero(refs))) * rows.shape[1])
    output = {}
    for name, record, work in (("literal", plain, literal_work), ("mixed", best, mixed_work)):
        payload, mode, predictor, ids = record
        directory = formats.PAGE_HEADER.pack(b"QKVPG001", rows.shape[1], 1, PAGE)
        directory += formats.ENTRY.pack(len(payload), mode, predictor, len(ids))
        stream = formats.pad(payload + ids)
        restored, count = formats.unpack_pages(formats.pad(directory), stream)
        np.testing.assert_array_equal(restored, rows)
        work.update(payload_bytes=len(stream), predictor_fast_read_bytes=count["predictor_rows"] * rows.shape[1] * 2,
                    predictor_decode_xor_words=count["predictor_rows"] * rows.shape[1], predictor=predictor)
        output[name] = work
    return output


class Comparators:
    def __init__(self):
        self.pages = 0
        self.work = {name: Counter() for name in LAYOUTS}
        self.packed_keys = {
            "packed_first": [packed.Cache(first_dictionary=True) for _ in range(GROUPS)],
            "packed_deflate": [check_mass_formats.DeflateCache() for _ in range(GROUPS)],
        }

    def seal(self, tokens, pre, post, value):
        page = self.pages
        np.testing.assert_array_equal(rotate(pre, page * PAGE + np.arange(PAGE)), post)
        values = literal_or_predictive(value.reshape(PAGE, -1), tokens)
        records = {}
        for kind, key in (("pre", pre), ("post", post)):
            merged = np.concatenate((key.reshape(PAGE, -1), value.reshape(PAGE, -1)), axis=1)
            records[kind] = (
                literal_or_predictive(merged, tokens),
                literal_or_predictive(key.reshape(PAGE, -1), tokens),
            )
        for name, (kind, mode, layout) in LAYOUTS.items():
            counts = self.work[name]
            if kind in self.packed_keys:
                runs = self.packed_keys[kind]
                for group, cache in enumerate(runs):
                    start = len(cache.stream)
                    cache.append(post[:, group])
                    reader_kind = check_mass_formats.DeflateReader if kind == "packed_deflate" else packed.Reader
                    reader = reader_kind(cache)
                    restored = reader.reveal(page, *reader.peek(page), packed.REGIONS)
                    np.testing.assert_array_equal(restored, post[:, group])
                    counts["packed_key_payload_bytes"] += len(cache.stream) - start
                    counts["packed_key_raw_pages"] += reader.raw_records
                    counts["directory_write_bytes"] += updated_directory_bytes(
                        PACKED_HEADER, PACKED_ENTRY, page, end_record=True)
                    del reader, restored
                chosen = [values[mode]]
            else:
                joint, separate_key = records[kind]
                chosen = [joint[mode]] if layout == "joint" else [separate_key[mode], values[mode]]
            for record in chosen:
                for key, val in record.items():
                    if key != "predictor":
                        counts[key] += val
                counts[f"predictor_{record['predictor']}_records"] += 1
                counts["directory_write_bytes"] += updated_directory_bytes(
                    formats.PAGE_HEADER.size, formats.ENTRY.size, page)
        self.pages += 1

    def costs(self, n):
        pool = self.pages * PAGE
        result = {}
        for name, (kind, mode, layout) in LAYOUTS.items():
            work = self.work[name]
            packed_parts = GROUPS if kind in self.packed_keys else 0
            page_parts = 1 if packed_parts or layout == "joint" else 2
            directory = (packed_parts * align(PACKED_HEADER + PACKED_ENTRY * (self.pages + 1))
                         + page_parts * align(formats.PAGE_HEADER.size + formats.ENTRY.size * self.pages))
            payload = work["payload_bytes"] + work["packed_key_payload_bytes"]
            tail = PAIR * (n - pool)
            seal_reads = PAIR * pool + ((PENDING - KEY_BYTES) * pool if kind == "pre" else 0)
            stage = PENDING * n if kind == "pre" else 0
            # An exact page and a 32 KiB inflate window beside the attention tile.
            reserve = TILE_BYTES + PAIR * PAGE + 256 * LINE
            result[name] = dict(external_read_bytes=directory + payload + tail,
                                directory_bytes=directory, payload_bytes=payload, raw_tail_bytes=tail,
                                writer_read_bytes=seal_reads,
                                writer_written_bytes=PAIR * n + stage + payload + work["directory_write_bytes"],
                                comparator_modeled_reader_fast_reservation_bytes=reserve,
                                pre_roped_rows=pool if kind == "pre" else 0,
                                **{key: val for key, val in work.items() if key != "payload_bytes"})
        return result
