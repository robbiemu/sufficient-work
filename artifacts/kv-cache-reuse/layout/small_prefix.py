"""Charge small independently decoded signed prefixes with a seal-local Huffman book."""
from dataclasses import dataclass
import gzip
import heapq
import json
import math
from pathlib import Path
import struct

import numpy as np

import replay_split_prefix as base
from replay_signed_prefix import SignedPlan
from layout_screen import (
    CAPTURE, CHUNK, D, DONOR, HEADS, KEY_BYTES, LINE, MANIFEST, METHOD, SCRATCH,
    SIGNED, WIDTHS, all_donors, digest, li, matched_rows, orders, pressure,
    read_operands, score_state, sha, stats,
)

LEVELS = (0, 1, 2, 3, 7)
MANTISSA = 112
BOOK_BYTES = D + 256
LAYOUTS = ("chronological", "spatial", "projection")


def aligned(size):
    return ((size + LINE - 1) // LINE) * LINE


def lengths_for(counts):
    # Every exponent residual has an escape-free code, including residuals
    # absent in the dictionary's source seal. That lets tail pages use it.
    heap = [(int(n) + 1, i, i) for i, n in enumerate(counts)]
    heapq.heapify(heap)
    for tie in range(len(counts), 2 * len(counts) - 1):
        left = heapq.heappop(heap)
        right = heapq.heappop(heap)
        heapq.heappush(heap, (left[0] + right[0], tie, (left[2], right[2])))
    lengths = np.empty(len(counts), dtype=np.uint8)
    def walk(node, depth):
        if isinstance(node, int):
            lengths[node] = depth
        else:
            walk(node[0], depth + 1)
            walk(node[1], depth + 1)
    walk(heap[0][2], 0)
    assert np.sum(np.exp2(-lengths.astype(np.int32))) == 1.
    return lengths


def centers_for(exponent):
    counts = np.zeros((D, 256), dtype=np.uint16)
    np.add.at(counts, (np.arange(D)[None, :], exponent), 1)
    return counts.argmax(1).astype(np.uint8)


@dataclass(frozen=True)
class Seal:
    center: np.ndarray
    lengths: np.ndarray

    @classmethod
    def from_words(cls, words):
        exponents = ((words >> 7) & 255).astype(np.uint8)
        center = centers_for(exponents)
        lengths = lengths_for(np.bincount((exponents - center).ravel(), minlength=256))
        return cls(center, lengths)

    def lengths_per_row(self, words):
        residual = ((words >> 7) & 255).astype(np.uint8) - self.center
        return self.lengths[residual].sum(axis=1, dtype=np.int64)

    def encode_head(self, words):
        # Canonical codes are reconstructed from the one-byte lengths in
        # the charged immutable book. Signs are appended as a raw bit plane.
        codes = self.codes()
        residual = (((words >> 7) & 255).astype(np.uint8) - self.center).ravel()
        payload_bits = "".join(format(codes[symbol], "0%db" % int(self.lengths[symbol]))
                               for symbol in residual)
        pad = len(payload_bits) % 8
        if pad:
            payload_bits += "0" * (8 - pad)
        payload = int(payload_bits, 2).to_bytes(len(payload_bits) // 8, "big")
        signs = np.packbits((words >> 15).astype(np.uint8), axis=1).tobytes()
        head = struct.pack("<H", len(payload)) + payload + signs
        target = aligned(len(head))
        return head + bytes(target - len(head))

    def codes(self):
        found = np.empty(256, dtype=np.int64)
        last, code = 0, 0
        for symbol in np.argsort(self.lengths, kind="stable"):
            count = int(self.lengths[symbol])
            code <<= count - last
            found[symbol] = code
            code += 1
            last = count
        return found

    def decode_head(self, head, rows):
        size = struct.unpack_from("<H", head)[0]
        payload = np.frombuffer(head[2:2 + size], dtype=np.uint8)
        signs = np.frombuffer(head[2 + size:2 + size + (rows * D // 8)], dtype=np.uint8)
        signs = np.unpackbits(signs).reshape(rows, D)
        symbols = {(int(length), int(code)): sym
                   for sym, (length, code) in enumerate(zip(self.lengths, self.codes()))}
        exponent = []
        width, code = 0, 0
        for bit in np.unpackbits(payload):
            width, code = width + 1, (code << 1) | int(bit)
            if (width, code) in symbols:
                exponent.append(symbols[width, code])
                width, code = 0, 0
                if len(exponent) == rows * D:
                    break
        return np.array(exponent, dtype=np.uint8).reshape(rows, D) + self.center, signs


@dataclass(frozen=True)
class Plan:
    order: np.ndarray
    head: np.ndarray
    raw: np.ndarray
    width: int
    maps: int
    books: bool

    @property
    def count(self):
        return len(self.order)

    @property
    def directory(self):
        return int(aligned(16 + 8 * (len(self.head) + 1)))

    @property
    def resident_books(self):
        return BOOK_BYTES * math.ceil(self.count / CHUNK) if self.books else 0

    @property
    def footprints(self):
        tile = np.where(self.raw, self.width * KEY_BYTES, self.head + self.width * MANTISSA)
        return int(tile.sum() + self.directory + self.resident_books + self.maps)

    def many(self, opened):
        if not self.books:
            return 0
        seals = np.unique(np.flatnonzero(opened) * self.width // CHUNK)
        return BOOK_BYTES * len(seals)


def plans(words, index):
    """Price independent heads and exact serialized byte sizes, including padding."""
    m = len(words)
    end = m // CHUNK * CHUNK
    books = [Seal.from_words(words[off:off + CHUNK]) for off in range(0, end, CHUNK)]
    # The unsealed suffix maps chronologically. Its provisional prefixes, if
    # enabled, use the previous complete chunk's already advertised book.
    block_bits = np.concatenate([
        book.lengths_per_row(words[off:off + CHUNK])
        for off, book in zip(range(0, m, CHUNK), books + books[-1:])
    ])
    for layout, order in index.items():
        for width in WIDTHS:
            for variant, end_point in (("raw_tail", end), ("provisional_tail", m)):
                physical = order[:end_point]
                heads = aligned(2 + (block_bits[physical].reshape(-1, width).sum(1) + 7) // 8 + width * D // 8)
                raw = heads + width * MANTISSA >= width * KEY_BYTES
                assert not raw.any()
                maps = 0 if layout == "chronological" else end * 2
                # Provisional tails reuse the previous dictionary. Model that
                # one physical book with a single query-time cold-line read.
                yield layout, str(width), variant, Plan(physical, heads, raw, width, maps, True)


def byte_tally(plan, open_rows, cuts, state, n, floor, full=False):
    width = plan.width
    order = plan.order
    opened = open_rows.reshape(-1, width).any(1)
    raw_opened = opened & plan.raw
    compressed_opened = opened & ~plan.raw
    read_books = plan.many(compressed_opened)
    raw = int(raw_opened.sum()) * width * KEY_BYTES
    compressed = int(plan.head[compressed_opened].sum())
    extra_tail = KEY_BYTES * (n - plan.count)
    exact = np.repeat(raw_opened, width)
    breakdown = {}
    if full:
        breakdown["all"] = int(compressed_opened.sum()) * width * MANTISSA
        exact |= np.repeat(compressed_opened, width)
    else:
        live = open_rows & np.repeat(compressed_opened, width)
        pivot = live.copy()
        for first, second in zip(LEVELS, LEVELS[1:]):
            cut = cuts[first]
            possible_pivot = cut.pivot[order]
            pending = live & (cut.ambiguous[order] | pivot & possible_pivot)
            span = LINE // (D * (second - first) // 8)
            assert width % span == 0
            asked_line = pending.reshape(-1, span).any(1)
            complete = np.repeat(asked_line, span) & live
            breakdown[str(second)] = int(asked_line.sum()) * LINE
            retired = live & ~complete
            assert np.all(cut.same_event_as_truth[order[retired]])
            assert not np.any(state["heavy"][:, order[retired]])
            pivot &= complete & possible_pivot
            live = complete
        exact |= live
    exact_score_witness = state["exact_pivot"][order]
    assert np.all(exact | ~exact_score_witness)
    total = int(plan.directory + plan.maps + read_books + raw + compressed + sum(breakdown.values()) + extra_tail)
    return dict(
        directory_bytes=plan.directory,
        map_bytes=plan.maps,
        book_bytes=read_books,
        prefix_bytes=compressed,
        raw_tiles_bytes=raw,
        raw_tail_bytes=extra_tail,
        refinement_bytes=sum(breakdown.values()),
        key_bytes=total,
        excess=total - floor,
        opened_tiles=int(opened.sum()),
        full_pack_bytes=plan.footprints + extra_tail,
        exact_rows=int(exact.sum()),
    )


def book_corrections(plan, mode, values):
    # A provisional chunk points to the immediately preceding sealed book.
    if mode == "provisional_tail" and plan.count % CHUNK:
        occupied = values["book_bytes"] // BOOK_BYTES
        # The general accounting above deliberately charges a second cold read
        # if both addresses are active. This is a conservative 384-byte bound.
        assert occupied <= math.ceil(plan.count / CHUNK)
        values["full_pack_bytes"] -= BOOK_BYTES


def roundtrip():
    values = np.random.default_rng(20261206).integers(0, 65536, size=(CHUNK, D), dtype=np.uint16)
    values[:1023] = (values[:1023] & 0x807f) | (127 << 7)
    book = Seal.from_words(values)
    serialized_book = book.center.tobytes() + book.lengths.tobytes()
    assert len(serialized_book) == BOOK_BYTES
    raw = np.frombuffer(serialized_book, dtype=np.uint8)
    paid = Seal(raw[:D], raw[D:])
    for width in WIDTHS:
        words = np.r_[values[:width//2], values[-width//2:]]
        encoded = book.encode_head(words)
        expected = aligned(2 + (int(book.lengths_per_row(words).sum()) + 7) // 8 + width * D // 8)
        assert expected == len(encoded)
        exponent, signs = paid.decode_head(encoded, width)
        assert np.array_equal(exponent, (words >> 7) & 255)
        assert np.array_equal(signs, words >> 15)


def replay():
    manifest = json.loads(MANIFEST.read_bytes())
    stop, baseline = matched_rows()
    donors = dict(all_donors(DONOR, CAPTURE / "middle-bf16"))
    for pidx, prompt in enumerate(manifest["prompts"]):
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, _ = read_operands(CAPTURE / "seventh-bf16", prompt, file, expected)
            for group in range(2):
                raw = kwords[:, group]
                keys = li.decode(raw)
                versions = {}
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    n, m = pos + 1, (pos + 1 - 64) // LINE * LINE
                    row_id = prompt["id"], layer, group, pos
                    stage = stop[row_id]
                    baseline_row = baseline[row_id]
                    signed = baseline_row["methods"][METHOD]
                    assert not stage["fallback"]
                    words = raw[:m]
                    if m not in versions:
                        exponent = ((words >> 7) & 255).astype(np.uint8)
                        widths = base.exact_widths(exponent, LEVELS, "row")
                        index = orders(keys[:m], donors[file][group])
                        if pidx in (0, 4) and layer == 0 and group == 0 and offset == 0:
                            canonical = SignedPlan.encode(words)
                        else:
                            canonical = None
                        versions[m] = index, list(plans(words, index)), widths, canonical
                    index, geometry, widths, canonical = versions[m]
                    q = li.decode(qwords[offset, group * HEADS:(group + 1) * HEADS])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, pos])))
                    u = 1. - rng.random(m)
                    levels = np.asarray(stage["levels"])
                    state = score_state(q, keys, n, m, u, levels)
                    assert digest(state["sampled"]) == baseline_row["exact_sample_sha256"]
                    assert digest(state["truth"].astype("<u2")) == baseline_row["censored_first_entry_sha256"]
                    assert digest(state["heavy"]) == baseline_row["exact_heavy_sha256"]
                    cuts, _, _, _, _ = base.make_cuts(q, words, keys, n, levels, u, widths, state["truth"])
                    floor = signed["sample_key_floor_bytes"]
                    values = signed["exact_value_bytes"]
                    assert floor == values == KEY_BYTES * (int(state["sampled"].sum()) + n - m)
                    if canonical is not None:
                        plan = Plan(index["chronological"], canonical.bytes_by_page, canonical.raw_pages,
                                    LINE, 0, False)
                        same = byte_tally(plan, np.ones(m, dtype=bool), cuts, state, n, floor)
                        assert same["key_bytes"] == signed["paid_key_bytes"]
                        assert same["full_pack_bytes"] == signed["exact_packed_key_bytes"]
                    result = {}
                    for label, width, variant, plan in geometry:
                        key = "-".join((label, width, variant))
                        necessary, cap, _ = pressure(state, index[label], int(width))
                        eligible = {
                            "truth": (necessary.ravel()[:plan.count], False),
                            "cap": (cap.ravel()[:plan.count], False),
                            "cap_full": (cap.ravel()[:plan.count], True),
                            "all": (np.ones(plan.count, dtype=bool), False),
                        }
                        result[key] = {}
                        for selector, (active, full) in eligible.items():
                            measured = byte_tally(plan, active, cuts, state, n, floor, full)
                            book_corrections(plan, variant, measured)
                            measured["signed_ceiling"] = signed["paid_key_bytes"] - measured["key_bytes"]
                            result[key][selector] = measured
                    yield dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                               group=group, position=pos, n=n, m=m, floor_bytes=floor,
                               signed_key_bytes=signed["paid_key_bytes"], exact_value_bytes=values,
                               layouts=result)
            print(prompt["id"], layer, "complete", flush=True)


def summarize(rows):
    reports = {}
    for workload in sorted({row["workload"] for row in rows}):
        cohort = [row for row in rows if row["workload"] == workload]
        reports[workload] = dict(calls=len(cohort), layouts={})
        for geometry in cohort[0]["layouts"]:
            report = {}
            for policy in ("truth", "cap", "cap_full", "all"):
                calls = [(row, row["layouts"][geometry][policy]) for row in cohort]
                values = {}
                for name in ("excess", "signed_ceiling", "map_bytes", "book_bytes", "prefix_bytes",
                             "refinement_bytes", "raw_tail_bytes", "directory_bytes"):
                    values[name + "_per_pool"] = stats(value[name] / row["m"] for row, value in calls)
                ceiling = sorted(value["signed_ceiling"] / row["m"] for row, value in calls)
                values["signed_ceiling_per_pool"]["p05"] = ceiling[(5 * len(ceiling) - 1) // 100]
                values["beats_signed"] = sum(value > 0 for value in ceiling)
                values["kv_fraction"] = stats((value["key_bytes"] + row["exact_value_bytes"] + LINE)
                                              / (2 * KEY_BYTES * row["n"]) for row, value in calls)
                values["full_pack_key_fraction"] = stats(value["full_pack_bytes"] / (KEY_BYTES * row["n"])
                                                         for row, value in calls)
                report[policy] = values
            reports[workload]["layouts"][geometry] = report
    return reports


def main():
    roundtrip()
    rows = list(replay())
    assert len(rows) == 256
    out = SCRATCH / "small-prefix.json.gz"
    provenance = dict(source=sha(Path(__file__)), layout_source=sha(SCRATCH / "layout_screen.py"),
                      manifest=sha(MANIFEST), donor=sha(DONOR), signed=sha(SIGNED))
    with gzip.open(out, "wt") as handle:
        json.dump(dict(provenance=provenance, summary=summarize(rows), rows=rows),
                  handle, separators=(",", ":"))
    print(out, flush=True)


if __name__ == "__main__":
    main()
