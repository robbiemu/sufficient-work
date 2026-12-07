#!/usr/bin/env python3
"""Read-price split BF16 planes at the archived six-head first-entry stops."""

import argparse
from dataclasses import dataclass
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
import zlib

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, scores, up
from replay_join import KEY_BYTES, li, read_operands, sha, stats, stop_sets, write_gzip
from replay_progressive_li import packed

PAGE = packed.PAGE
LINE = packed.LINE
D = 128
GRID = li.GRID
END = len(GRID)
MANTISSA = 7

LEVELS = (
    (0, 7), (1, 7), (2, 7), (3, 7), (4, 7), (5, 7),
    (0, 1, 7), (0, 2, 7), (0, 3, 7), (1, 2, 7), (1, 3, 7), (2, 3, 7),
    (0, 1, 2, 3, 7), (0, 2, 4, 7), (1, 3, 5, 7), (2, 4, 7), (3, 5, 7),
    (1, 2, 3, 4, 7), (2, 3, 4, 7), (3, 4, 7),
)
ALLOCATION = ("uniform", "page", "row")
EXPONENTS = ("pinned", "deflate", "centered")
OFFLINE_ONLY = frozenset(("uniform",))


def digest(array):
    return hashlib.sha256(array.tobytes(order="C")).hexdigest()


def exact_widths(exponent, levels, allocation):
    # Choose missing low bits by the cost of adding one more unknown bit.
    # Its width contribution per unit |q_j| is proportional to 2^(e+j).
    # Ties use ascending channel index. Each level consumes the same number of
    # low bits per row, and its unknown bits are always a prefix of this order.
    if allocation == "uniform":
        return {
            lev: np.full((len(exponent), D), MANTISSA - lev, dtype=np.uint16)
            for lev in levels
        }
    if allocation == "page":
        exponent = 2 * exponent.reshape(-1, PAGE, D).max(1).astype(np.int32)
    else:
        # BF16 zero/subnormals and the first normal bin share the same ulp.
        exponent = np.maximum(1, exponent.astype(np.int32))
    result = {}
    for lev in levels:
        budget = (MANTISSA - lev) * D
        if budget in (0, MANTISSA * D):
            result[lev] = np.full_like(exponent, budget // D, dtype=np.uint16)
            continue
        lower = np.zeros((len(exponent), 1), dtype=np.int32)
        upper = np.full_like(lower, 2**10)
        for _ in range(10):
            cutoff = (lower + upper) // 2
            counts = (cutoff - exponent).clip(0, MANTISSA).sum(axis=1, keepdims=True)
            lower = np.where(counts <= budget, cutoff, lower)
            upper = np.where(counts <= budget, upper, cutoff)
        widths = (lower - exponent).clip(0, MANTISSA)
        tied = (lower >= exponent) & (widths < MANTISSA)
        widths += tied & (tied.cumsum(axis=1) <= budget - widths.sum(axis=1, keepdims=True))
        assert np.all(widths.sum(1) == budget)
        result[lev] = widths.astype(np.uint16)
    if allocation == "page":
        result = {lev: width.repeat(PAGE, axis=0) for lev, width in result.items()}
    for first, second in zip(sorted(levels), sorted(levels)[1:]):
        assert np.all(result[first] >= result[second])
    return result


def residual_words(words, widths):
    """Return the BF16 prefix and the opposite endpoint sharing its sign."""
    lower_unknown = (1 << widths) - 1
    prefix = words & ~lower_unknown
    return prefix, prefix | lower_unknown


@dataclass(frozen=True)
class ExponentBlock:
    head: bytes
    trailer: bytes
    escapes: int

    @classmethod
    def encode(cls, exponent, method):
        if method == "pinned":
            codes = packed.INV[exponent].ravel()
            escape = np.flatnonzero(codes == 255)
            codes[escape] = 0
            head = (codes[::2] | (codes[1::2] << 4)).tobytes()
            trailer = b"\x01" + escape.astype("<u2").tobytes() + exponent.ravel()[escape].tobytes()
            return cls(head, packed.pad(trailer), len(escape))
        if method == "centered":
            counts = np.zeros((D, 256), dtype=np.uint16)
            np.add.at(counts, (np.arange(D)[None, :], exponent), 1)
            center = counts.argmax(1).astype(np.uint8)
            exponent = exponent - center
            header = center.tobytes()
        else:
            header = b""
        codec = zlib.compressobj(level=6, wbits=-15, strategy=zlib.Z_HUFFMAN_ONLY)
        encoded = header + codec.compress(exponent.tobytes(order="C")) + codec.flush()
        return cls(packed.pad(encoded), b"", 0)

    def decode(self, method, book):
        if method == "pinned":
            n = self.escapes
            assert self.trailer[0] == 1
            codes = np.frombuffer(self.head, dtype=np.uint8)
            exponent = book[np.stack((codes & 15, codes >> 4), axis=1).ravel()]
            location = np.frombuffer(self.trailer, dtype="<u2", count=n, offset=1)
            exponent[location] = np.frombuffer(self.trailer, dtype=np.uint8, count=n, offset=1 + 2 * n)
            return exponent.reshape(PAGE, D)
        start = D if method == "centered" else 0
        exponent = np.frombuffer(zlib.decompress(self.head[start:], wbits=-15), dtype=np.uint8).reshape(PAGE, D)
        if start:
            exponent = exponent + np.frombuffer(self.head[:start], dtype=np.uint8)
        return exponent


@dataclass(frozen=True)
class ExponentPlan:
    method: str
    blocks: tuple
    raw_pages: np.ndarray
    bytes_by_page: np.ndarray
    full_bytes: int

    @classmethod
    def encode(cls, words, method):
        exponent = ((words >> 7) & 255).astype(np.uint8)
        blocks = tuple(ExponentBlock.encode(page, method) for page in exponent.reshape(-1, PAGE, D))
        exp_bytes = np.array([len(block.head) + len(block.trailer) for block in blocks])
        assert np.all(exp_bytes % LINE == 0)
        if method == "pinned":
            # Match the original codec's decision, including its raw tag line.
            raw = np.array([3 * block.escapes + packed.PAYLOAD_BYTES >= PAGE * KEY_BYTES for block in blocks])
            raw_bytes = packed.align(PAGE * KEY_BYTES + 1)
        else:
            raw = exp_bytes + PAGE * D >= PAGE * KEY_BYTES
            raw_bytes = PAGE * KEY_BYTES
        for index, (block, original) in enumerate(zip(blocks, exponent.reshape(-1, PAGE, D))):
            if not raw[index]:
                assert np.array_equal(block.decode(method, np.frombuffer(packed.BOOK, dtype=np.uint8)), original)
        full = np.where(raw, raw_bytes, exp_bytes + PAGE * D)
        return cls(method, blocks, raw, exp_bytes, int(full.sum()))

    def fixed(self, first, rows):
        front = PAGE * (D // 8) * (1 + first)
        assert front % LINE == 0
        raw_bytes = packed.align(PAGE * KEY_BYTES + 1) if self.method == "pinned" else PAGE * KEY_BYTES
        directory = directory_bytes(rows, self.method)
        raw = int(self.raw_pages.sum()) * raw_bytes
        exponent = int(self.bytes_by_page[~self.raw_pages].sum())
        sign_prefix = front * int((~self.raw_pages).sum())
        assert directory + self.full_bytes == directory + raw + exponent + PAGE * D * int((~self.raw_pages).sum())
        return directory, raw, exponent, sign_prefix


def directory_bytes(rows, method):
    # Two words for row count and format descriptor. The fixed book and
    # terminal directory entry are included, followed by line padding.
    return packed.align(16 + 16 * (method == "pinned") + 8 * (rows // PAGE + 1))


def band_mask(width, previous=None):
    # All masks have the same number of bits per row. The initial band also
    # contains the sign (bit 7 of the sign/mantissa byte).
    known = packed.POW >= width[..., None]
    if previous is not None:
        known &= packed.POW < previous[..., None]
    return known.reshape(len(width), -1)


def pack_band(sign_mantissa, mask):
    unpacked = np.unpackbits(sign_mantissa, axis=1, bitorder="little")
    bits_per_row = int(mask[0].sum())
    assert bits_per_row % 8 == 0 and np.all(mask.sum(1) == bits_per_row)
    return np.packbits(unpacked[mask].reshape(len(mask), bits_per_row), axis=1, bitorder="little").tobytes()


def unpack_band(data, mask):
    bits_per_row = int(mask[0].sum())
    raw = np.frombuffer(data, dtype=np.uint8).reshape(len(mask), bits_per_row // 8)
    bits = np.zeros(mask.shape, dtype=np.uint8)
    bits[mask] = np.unpackbits(raw, axis=1, bitorder="little").ravel()
    return np.packbits(bits, axis=1, bitorder="little")


def words_from_parts(exponent, sm):
    sm = sm.astype(np.uint16)
    return (exponent.astype(np.uint16) << 7) | (sm & 127) | ((sm & 128) << 8)


def line_cover(asked, band_bits, raw_pages):
    """Request all lines incident to each selected row in the physical band."""
    width = D * band_bits // 8
    assert width > 0
    page_bytes = PAGE * width
    assert page_bytes % LINE == 0
    lines_per_page = page_bytes // LINE
    first = np.arange(PAGE) * width // LINE
    last = (np.arange(PAGE) * width + width - 1) // LINE
    page, row = np.nonzero(asked.reshape(-1, PAGE))
    assert not np.any(raw_pages[page])
    lines = np.zeros((len(raw_pages), lines_per_page), dtype=bool)
    # A band's row is at most 112 bytes and can intersect at most two lines.
    assert np.all(last <= first + 1)
    lines[page, first[row]] = True
    lines[page, last[row]] = True
    complete = (lines[:, first] & lines[:, last]).ravel()
    assert np.all(complete | ~asked)
    return lines, complete


@dataclass(frozen=True)
class PackedCache:
    metadata: bytes
    stream: bytes
    exponent_method: str
    allocation: str
    levels: tuple

    @classmethod
    def encode(cls, words, widths, plan, levels, allocation):
        exponent = ((words >> 7) & 255).astype(np.uint8)
        sm = ((words & 127) | ((words >> 8) & 128)).astype(np.uint8)
        stream, offsets = bytearray(), []
        for page, block in enumerate(plan.blocks):
            rows = slice(page * PAGE, (page + 1) * PAGE)
            start = len(stream)
            assert start % LINE == 0
            if plan.raw_pages[page]:
                tag = bytes(1) if plan.method == "pinned" else b""
                stream.extend(packed.pad(words[rows].astype("<u2").tobytes() + tag))
                offsets.append((start << 16) | 65535)
                continue
            offsets.append((start << 16) | (block.escapes if plan.method == "pinned" else (len(block.head) // LINE)))
            stream.extend(block.head)
            previous = None
            for lev in levels:
                w = widths[lev][rows]
                stream.extend(pack_band(sm[rows], band_mask(w, previous)))
                previous = w
            stream.extend(block.trailer)
        offsets.append(len(stream) << 16)
        layout_code = ((EXPONENTS.index(plan.method) << 3) | ALLOCATION.index(allocation)) << 8
        layout_code |= sum(1 << lev for lev in levels)
        header = struct.pack("<QQ", len(words), layout_code)
        book = packed.BOOK if plan.method == "pinned" else b""
        metadata = packed.pad(header + book + np.array(offsets, dtype="<u8").tobytes())
        assert len(metadata) == directory_bytes(len(words), plan.method)
        assert len(stream) == plan.full_bytes
        return cls(metadata, bytes(stream), plan.method, allocation, levels)

    def read(self, refinement_lines=None):
        """Decode only the first stream and the specified real refinement lines.

        Missing bits are left at zero and the returned row level says which
        rows have each full prefix. Query scheduling uses only such prefixes.
        """
        n, layout_code = struct.unpack_from("<QQ", self.metadata)
        assert layout_code & 255 == sum(1 << lev for lev in self.levels)
        method = EXPONENTS[(layout_code >> 11) & 7]
        allocation = ALLOCATION[(layout_code >> 8) & 7]
        assert method == self.exponent_method and allocation == self.allocation
        book = np.frombuffer(self.metadata[16:32], dtype=np.uint8) if method == "pinned" else None
        offset = 32 if method == "pinned" else 16
        entries = np.frombuffer(self.metadata, dtype="<u8", offset=offset, count=n // PAGE + 1)
        words = np.empty((n, D), dtype=np.uint16)
        row_level = np.full(n, -1, dtype=np.int8)
        byte_tally = len(self.metadata)
        for page, entry in enumerate(entries[:-1]):
            start, size = divmod(int(entry), 65536)
            end = int(entries[page + 1]) >> 16
            rows = slice(page * PAGE, (page + 1) * PAGE)
            if size == 65535:
                words[rows] = np.frombuffer(self.stream, dtype="<u2", count=PAGE * D, offset=start).reshape(PAGE, D)
                byte_tally += end - start
                row_level[rows] = MANTISSA
                continue
            exp_end = start + (packed.EXP_BYTES if method == "pinned" else size * LINE)
            trail_start = exp_end + PAGE * D
            block = ExponentBlock(self.stream[start:exp_end], self.stream[trail_start:end], size if method == "pinned" else 0)
            exponent = block.decode(method, book)
            byte_tally += exp_end - start + end - trail_start
            widths = exact_widths(exponent, self.levels, allocation)
            band_start = exp_end
            previous_level, previous_w = -1, None
            live = np.ones(PAGE, dtype=bool)
            sm = np.zeros((PAGE, D), dtype=np.uint8)
            for lev in self.levels:
                width = D * (lev - previous_level) // 8
                band_end = band_start + PAGE * width
                if previous_level == -1 or refinement_lines is None:
                    data = self.stream[band_start:band_end]
                    current = np.ones(PAGE, dtype=bool)
                    byte_tally += band_end - band_start
                else:
                    lines = np.flatnonzero(refinement_lines[lev][page])
                    data = bytearray(PAGE * width)
                    for line in lines:
                        a = int(line) * LINE
                        data[a:a + LINE] = self.stream[band_start + a:band_start + a + LINE]
                    byte_tally += len(lines) * LINE
                    first = np.arange(PAGE) * width // LINE
                    last = (np.arange(PAGE) * width + width - 1) // LINE
                    current = refinement_lines[lev][page, first] & refinement_lines[lev][page, last]
                live &= current
                row_level[rows][live] = lev
                decoded = unpack_band(data, band_mask(widths[lev], previous_w))
                sm[live] |= decoded[live]
                previous_level, previous_w = lev, widths[lev]
                band_start = band_end
            assert band_start == trail_start
            words[rows] = words_from_parts(exponent, sm)
        assert np.all(row_level >= 0)
        return words, row_level, byte_tally


@dataclass(frozen=True)
class Cut:
    upper: np.ndarray
    ambiguous: np.ndarray
    pivot: np.ndarray
    event: np.ndarray
    same_event_as_truth: np.ndarray


def classify(lower, upper, p_lo, p_hi, u, levels, truth):
    weight_lo, weight_hi = exp_bounds(down(lower - p_hi[:, None]), up(upper - p_lo[:, None]))
    weight_hi = np.minimum(weight_hi, 1.)
    possible = np.searchsorted(-GRID, -up(weight_hi / u), side="left")
    first = np.minimum(possible, END - 1)
    active = possible <= levels[:, None]
    ambiguous = active & (weight_lo < up(GRID[first] * u))
    possible_heavy = weight_hi >= GRID[levels, None]
    ambiguous = (ambiguous | possible_heavy).any(0)
    pivot = (upper >= p_lo[:, None]).any(0)
    event = np.where(active, possible, END)
    same_event = (event == truth).all(0)
    assert np.all(ambiguous | same_event)
    return Cut(upper, ambiguous, pivot, event, same_event)


def make_cuts(q, words, keys, n, levels, u, widths, truth):
    raw_lo, raw_hi = scores(q, keys[:n])
    p_lo, p_hi = raw_lo.max(1), raw_hi.max(1)
    lower, upper = None, None
    cut = {}
    for lev, width in sorted(widths.items()):
        if lev == 7:
            continue
        a, b = (li.decode(operand) for operand in residual_words(words, width))
        low_corners, high_corners = box_scores(q, np.minimum(a, b), np.maximum(a, b))
        lo, hi = low_corners[0], high_corners[1]
        # Intersect nested enclosures. This stays nested despite round-off.
        lower = lo if lower is None else np.maximum(lower, lo)
        upper = hi if upper is None else np.minimum(upper, hi)
        cut[lev] = classify(lower, upper, p_lo, p_hi, u, levels, truth)
    return cut, p_lo, p_hi, raw_lo, raw_hi


def ledger(stages, cuts, plan, n, m, sample, heavy, q, keys, p_lo, p_hi, raw_lo, raw_hi, u, levels, truth, fallback):
    fixed, raw, exp_bytes, sign_prefix = plan.fixed(stages[0], m)
    raw_rows = np.repeat(plan.raw_pages, PAGE)
    live = ~raw_rows
    pivot = live.copy()
    exact_tail = (n - m) * KEY_BYTES
    scan = fixed + plan.full_bytes + exact_tail
    charges, seen = {}, {}
    refinements = []
    for first, second in zip(stages, stages[1:]):
        cut = cuts[first]
        pending = live & (cut.ambiguous | pivot & cut.pivot)
        if fallback:
            pending = live
        pivot &= cut.pivot
        lines, complete = line_cover(pending, second - first, plan.raw_pages)
        refinements.append((second, lines))
        # Only nested, paid prefixes are decodable. An incidentally completed
        # row need not be queried again if its earlier state had resolved it.
        complete &= live
        retired = live & ~complete
        assert np.all(cut.same_event_as_truth[retired]) and not np.any(heavy[:, retired])
        assert np.all(cut.upper[:, retired & pivot] < p_lo[:, None])
        live = complete
        pivot &= live
        seen[str(first)] = int(pending.sum())
        charges[str(second)] = int(lines.sum()) * LINE
    exact = live | raw_rows
    if fallback:
        assert exact.all()
    pivot_ids = np.r_[np.flatnonzero(exact), np.arange(m, n)]
    # Every head's maximizing witness, in both rounding directions, appears
    # in the decoded exact rows and tail. No free pivot leaves in the price.
    assert np.array_equal(raw_lo[:, pivot_ids].max(1), p_lo)
    assert np.array_equal(raw_hi[:, pivot_ids].max(1), p_hi)
    paid = fixed + raw + exp_bytes + sign_prefix + exact_tail + sum(charges.values())
    sample_floor = KEY_BYTES * (n - m + int(sample.sum()))
    assert paid <= scan
    whole_pages = sum(
        int(lines.any(1).sum()) * lines.shape[1] * LINE
        for _, lines in refinements
    )
    result = dict(
        paid_key_bytes=paid,
        exact_packed_key_bytes=scan,
        sample_key_floor_bytes=sample_floor,
        exact_value_bytes=KEY_BYTES * (n if fallback else n - m + int(sample.sum())),
        norm_bytes=LINE,
        directory_bytes=fixed,
        raw_bytes=raw,
        exponent_bytes=exp_bytes,
        initial_sign_mantissa_bytes=sign_prefix,
        refinement_bytes=charges,
        preceding_prefix_candidate_rows=seen,
        exact_tail_bytes=exact_tail,
        whole_page_key_bytes=paid - sum(charges.values()) + whole_pages,
        exact_prefix_rows=int(exact.sum()),
        value_only_sample_rows=int((sample & ~exact).sum()),
        excess_over_sample_floor=paid - sample_floor,
        raw_pages=int(plan.raw_pages.sum()),
    )
    return result, dict(refinements), exact


def identity(row):
    return row["prompt"], row["layer"], row["group"], row["position"]


def name_of(allocation, exponents, stages):
    return f"{allocation}/{exponents}/" + "-".join(map(str, stages))


def replay(args):
    manifest = json.loads(args.manifest.read_bytes())
    stop = stop_sets(args.archive, args.stops)
    with gzip.open(args.control, "rt") as inp:
        baseline = {identity(row): row["methods"]["first_entry_light_only"] for row in json.load(inp)["rows"]}
    for p_idx, p in enumerate(manifest["prompts"]):
        if args.prompt and p["id"] not in args.prompt:
            continue
        for file, expected in p["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            if args.layer and layer not in args.layer:
                continue
            qwords, kwords, _ = read_operands(args.captures, p, file, expected)
            for group in range(2):
                if args.group and group not in args.group:
                    continue
                keys = li.decode(kwords[:, group])
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    if args.offset and offset not in args.offset:
                        continue
                    pos = p["query_positions"][offset]
                    n, m = pos + 1, (pos + 1 - 64) // PAGE * PAGE
                    row_id = p["id"], layer, group, pos
                    stage = stop[row_id]["first_entry"]
                    assert stage["n"] == n and stage["pool"] == m
                    assert list(stage["grid_indices"]) == list(range(END))
                    levels = np.array(stage["levels"], dtype=np.int64)
                    words = kwords[:m, group]
                    if m not in compiled:
                        exponent = ((words >> 7) & 255).astype(np.uint8)
                        bands = set(lev for _, _, stages in args.arms for lev in stages)
                        exponent_methods = {exp for _, exp, _ in args.arms}
                        allocations = {alloc for alloc, _, _ in args.arms}
                        compiled[m] = (
                            {exp: ExponentPlan.encode(words, exp) for exp in exponent_methods},
                            {alloc: exact_widths(exponent, bands, alloc) for alloc in allocations},
                            {},
                        )
                    enc, widths, physical = compiled[m]
                    q = li.decode(qwords[offset, group * 6:group * 6 + 6])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, p_idx, layer, group, pos])))
                    u = 1. - rng.random(m)
                    logits = q @ keys[:n].T / math.sqrt(D)
                    weights = np.exp(logits[:, :m] - logits.max(axis=1)[:, None])
                    exact_event = np.searchsorted(-GRID, -weights / u, side="left")
                    truth = np.where(exact_event <= levels[:, None], exact_event, END)
                    sample = (truth < END).any(0)
                    heavy = weights >= GRID[levels, None]
                    assert np.array_equal(truth < END, weights >= GRID[levels, None] * u)
                    assert stage["fallback"] or int(sample.sum()) == stage["sampled_rows"]
                    methods = {}
                    for alloc, exps, stages in args.arms:
                        method = name_of(alloc, exps, stages)
                        if alloc not in physical or physical[alloc][0] != offset:
                            physical[alloc] = offset, make_cuts(q, words, keys, n, levels, u, widths[alloc], truth)
                        cuts, p_lo, p_hi, raw_lo, raw_hi = physical[alloc][1]
                        result, refinement, exact = ledger(
                            stages, cuts, enc[exps], n, m, sample, heavy, q, keys, p_lo, p_hi, raw_lo, raw_hi,
                            u, levels, truth, stage["fallback"],
                        )
                        if method == "page/pinned/3-7":
                            control = baseline[row_id]
                            assert result["paid_key_bytes"] == control["paid_key_bytes"]
                            assert result["exact_packed_key_bytes"] == control["complete_packed_key_scan_bytes"]
                            assert result["exact_value_bytes"] == control["exact_value_bytes"]
                        if method in args.physical:
                            if method not in physical:
                                cache = PackedCache.encode(words, widths[alloc], enc[exps], stages, alloc)
                                full, all_levels, full_bytes = cache.read()
                                assert np.array_equal(full, words) and (all_levels == 7).all()
                                assert full_bytes + result["exact_tail_bytes"] == result["exact_packed_key_bytes"]
                                physical[method] = cache
                            paid_words, paid_lev, paid_bytes = physical[method].read(refinement)
                            assert paid_bytes + result["exact_tail_bytes"] == result["paid_key_bytes"]
                            assert np.array_equal(paid_lev == 7, exact)
                            assert np.array_equal(paid_words[exact], words[exact])
                            for lev in stages:
                                rows = paid_lev == lev
                                if rows.any():
                                    expected_prefix = residual_words(words[rows], widths[alloc][lev][rows])[0]
                                    assert np.array_equal(paid_words[rows], expected_prefix)
                            result["paid_words_sha256"] = digest(paid_words)
                            result["paid_row_levels_sha256"] = digest(paid_lev)
                        methods[method] = result
                    yield dict(prompt=p["id"], workload=p["workload"], layer=layer, group=group,
                               position=pos, offset=offset, n=n, pool=m, levels=levels.tolist(),
                               samples=int(sample.sum()), exact_sample_sha256=digest(sample),
                               censored_first_entry_sha256=digest(truth.astype("<u2")),
                               exact_heavy_sha256=digest(heavy), methods=methods)
            print(f"{p['id']} layer {layer} complete", flush=True)


def summarize(rows):
    result = {}
    for workload in sorted({r["workload"] for r in rows}):
        subset = [r for r in rows if r["workload"] == workload]
        methods = {}
        for method in subset[0]["methods"]:
            part = [row["methods"][method] for row in subset]
            def stat(fn):
                return stats(fn(arm, row) for arm, row in zip(part, subset))
            methods[method] = dict(
                calls=len(subset),
                dense_bf16_key_fraction=stat(lambda arm, row: arm["paid_key_bytes"] / (KEY_BYTES * row["n"])),
                full_packed_key_fraction=stat(lambda arm, row: arm["paid_key_bytes"] / arm["exact_packed_key_bytes"]),
                full_packed_over_dense=stat(lambda arm, row: arm["exact_packed_key_bytes"] / (KEY_BYTES * row["n"])),
                whole_page_key_fraction=stat(lambda arm, row: arm["whole_page_key_bytes"] / (KEY_BYTES * row["n"])),
                dense_bf16_kv_fraction=stat(
                    lambda arm, row: (arm["paid_key_bytes"] + arm["exact_value_bytes"] + arm["norm_bytes"])
                    / (2 * KEY_BYTES * row["n"])
                ),
                excess_bytes_per_pool_row=stat(lambda arm, row: arm["excess_over_sample_floor"] / row["pool"]),
                exponent_bytes_per_pool_row=stat(lambda arm, row: arm["exponent_bytes"] / row["pool"]),
                sample_floor_bytes_per_pool_row=stat(lambda arm, row: arm["sample_key_floor_bytes"] / row["pool"]),
                exact_value_bytes=stat(lambda arm, row: arm["exact_value_bytes"]),
                refinement_bytes_per_pool_row=stat(lambda arm, row: sum(arm["refinement_bytes"].values()) / row["pool"]),
                exact_prefix_rows=stat(lambda arm, row: arm["exact_prefix_rows"]),
                below84=sum(arm["excess_over_sample_floor"] < 84 * row["pool"] for arm, row in zip(part, subset)),
            )
        result[workload] = methods
    return result


def parse_arm(arm):
    alloc, exp, levels = arm.split("/")
    levels = tuple(map(int, levels.split("-")))
    assert alloc in ALLOCATION and exp in EXPONENTS
    assert tuple(sorted(set(levels))) == levels and levels[-1] == 7 and len(levels) >= 2
    assert levels[0] >= 0
    return alloc, exp, levels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for f in ("captures", "manifest", "archive", "stops", "control", "output"):
        parser.add_argument(f, type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", nargs="+", type=int)
    parser.add_argument("--layer", nargs="+", type=int)
    parser.add_argument("--group", nargs="+", type=int)
    parser.add_argument("--arm", nargs="+")
    parser.add_argument("--physical", nargs="+", default=[])
    args = parser.parse_args()
    if args.arm:
        args.arms = list(map(parse_arm, args.arm))
    else:
        args.arms = [(alloc, exp, levels) for alloc in ALLOCATION for exp in EXPONENTS for levels in LEVELS]
    rows = list(replay(args))
    write_gzip(args.output, dict(
        command=sys.argv,
        source_sha256=sha(Path(__file__)),
        numpy=np.__version__,
        zlib=zlib.ZLIB_RUNTIME_VERSION,
        sha256={k: sha(getattr(args, k)) for k in ("manifest", "archive", "stops", "control")},
        pinned_reader_sha256=sha(Path(packed.__file__)),
        pinned_dictionary_sha256=sha(packed.DICTFILE),
        rows=rows, summary=summarize(rows),
    ))


if __name__ == "__main__":
    main()

