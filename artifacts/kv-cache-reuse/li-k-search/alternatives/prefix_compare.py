"""A separately packed, exact prefix-sum comparator on the paid monotone ordering."""
from hashlib import sha256
import heapq
import json
from math import isqrt
from pathlib import Path
import struct

import numpy as np

from chain import (BF_UNIT, DIMENSION, LINE, ROOT_DESC, SNAPSHOT, SOURCE_ROW, Blob, Purchaser,
                   _scaled_matrix, bf_units, coefficient, dense, emit, exact_dot, slope_box)
from chain_replay import audit, cliff_parameters, fixture, queries

DOT_STRIDE = isqrt(DIMENSION * BF_UNIT**4) // 15
TAIL_DENOMINATOR = 1 << 24


def signed_width(low, high):
    lower_bits = max(0, -int(low) - 1).bit_length()
    upper_bits = max(0, int(high)).bit_length()
    return max(1, (max(lower_bits, upper_bits) + 1 + 7) // 8)


def seal_checkpoints(source_rows, spacing):
    count = len(source_rows)
    raw_bytes = source_rows.tobytes()
    source = Purchaser(raw_bytes)
    index = Blob()
    index.add(bytes(SNAPSHOT.size + ROOT_DESC.size * count.bit_count()))
    directory = bytearray(SNAPSHOT.pack(count, count.bit_count()))
    start = 0
    for bit in reversed(range(count.bit_length())):
        size = 1 << bit
        if not count & size:
            continue
        words = np.frombuffer(source.get(start * SOURCE_ROW.itemsize, size * SOURCE_ROW.itemsize),
                              dtype=SOURCE_ROW)
        keys, _ = _scaled_matrix(words["key"], "key")
        value, shift = _scaled_matrix(words["value"], "value")
        order = np.argsort(np.sum(keys, axis=1), kind="stable")
        gate_addr = index.add(slope_box(keys[order]).tobytes())
        permutation_addr = index.add((np.asarray(order + start, dtype="<u4")).tobytes())
        checkpoints = list(range(spacing, size + 1, spacing))
        if not checkpoints or checkpoints[-1] != size:
            checkpoints.append(size)
        stored = np.cumsum(value[order], axis=0)[np.asarray(checkpoints) - 1]
        widths = [signed_width(lo, hi) for lo, hi in zip(stored.min(axis=0), stored.max(axis=0))]
        width_addr = index.add(bytes(widths))
        packed = np.empty((len(stored), sum(widths)), dtype=np.uint8)
        offset = 0
        for j, width in enumerate(widths):
            for k in range(width):
                packed[:, offset + k] = (stored[:, j] >> (8 * k)) & 255
            offset += width
        data_addr = index.add(packed.tobytes())
        directory.extend(ROOT_DESC.pack(size, gate_addr, permutation_addr, width_addr,
                                        data_addr, shift, spacing))
        start += size
    index.data[:len(directory)] = directory
    directory_extent = LINE * ((len(directory) + LINE - 1) // LINE)
    writer = {
        "scope": "seal the displayed binary prefix roots; no compact export necessary",
        "incoming_KV_read_B": len(raw_bytes), "retained_KV_write_B": len(raw_bytes),
        "seal_source_read_B": source.paid(), "resident_index_B": len(index.data),
        "index_write_B_including_zeroed_and_rewritten_directory": len(index.data) + directory_extent,
    }
    return raw_bytes, index.data, writer


class Block:
    def __init__(self, desc, source, index, q):
        self.n, gate, self.perm, widths, self.data, self.shift, self.g = desc
        self.index, self.source, self.q = index, source, q
        bounds = np.frombuffer(index.get(gate, 4 * DIMENSION), dtype="<i2").reshape(2, DIMENSION)
        lower = sum(int(bounds[int(x < 0), j]) * x for j, x in enumerate(q))
        upper = sum(int(bounds[int(x >= 0), j]) * x for j, x in enumerate(q))
        self.backward = True if lower >= 0 else False if upper <= 0 else None
        self.width_location = widths
        self.widths = None
        self.rank_ids = {}
        self.dots = {}
        self.checkpoint_cache = {0: np.zeros(DIMENSION, dtype=object)}
        self.prefix_cache = dict(self.checkpoint_cache)

    def raw_id(self, slot):
        if slot not in self.rank_ids:
            self.rank_ids[slot], = struct.unpack("<I", self.index.get(self.perm + 4 * slot, 4))
        return self.rank_ids[slot]

    def score(self, decreasing_rank):
        slot = self.n - 1 - decreasing_rank if self.backward else decreasing_rank
        if slot not in self.dots:
            a = SOURCE_ROW.itemsize * self.raw_id(slot)
            words = np.frombuffer(self.source.get(a, DIMENSION * 2), dtype="<u2")
            self.dots[slot] = exact_dot(self.q, words)
        return self.dots[slot]

    def buy_checkpoint(self, rank):
        if rank not in self.checkpoint_cache:
            if self.widths is None:
                self.widths = list(self.index.get(self.width_location, DIMENSION))
            length = sum(self.widths)
            entry = (rank + self.g - 1) // self.g - 1
            data = self.index.get(self.data + length * entry, length)
            offset = 0
            decoded = []
            for width in self.widths:
                decoded.append(int.from_bytes(data[offset:offset + width], "little", signed=True) << self.shift)
                offset += width
            self.checkpoint_cache[rank] = np.asarray(decoded, dtype=object)
        return self.checkpoint_cache[rank]

    def prefix(self, rank):
        if rank in self.prefix_cache:
            return self.prefix_cache[rank]
        floor = (rank // self.g) * self.g
        ceiling = min(self.n, floor + self.g)
        nearest = floor if rank - floor <= ceiling - rank else ceiling
        result = self.buy_checkpoint(nearest).copy()
        sign = 1 if nearest < rank else -1
        for slot in range(min(nearest, rank), max(nearest, rank)):
            a = SOURCE_ROW.itemsize * self.raw_id(slot) + DIMENSION * 2
            words = np.frombuffer(self.source.get(a, DIMENSION * 2), dtype="<u2")
            result += np.asarray([sign * bf_units(x) for x in words], dtype=object)
        self.prefix_cache[rank] = result
        return result

    def range_sum(self, first, stop):
        if self.backward:
            first, stop = self.n - stop, self.n - first
        return self.prefix(stop) - self.prefix(first)

    def band_end(self, start, first_dot):
        """Buy the last key first; gallop and bisect only if it misses this score band."""
        cut = first_dot - DOT_STRIDE
        if self.score(self.n - 1) >= cut:
            return self.n
        passed = start
        step = 1
        while True:
            probe = min(start + step, self.n - 1)
            if self.score(probe) < cut:
                failed = probe
                break
            passed = probe
            step *= 2
        while failed > passed + 1:
            mid = (passed + failed) // 2
            if self.score(mid) >= cut:
                passed = mid
            else:
                failed = mid
        return failed


def prefix_query(source, index, q):
    q = tuple(int(a) for a in q)
    if len(q) != DIMENSION:
        raise ValueError("a query has 128 coordinates")
    n, nr = SNAPSHOT.unpack(index.get(0, SNAPSHOT.size))
    descs = ROOT_DESC.iter_unpack(index.get(SNAPSHOT.size, ROOT_DESC.size * nr))
    blocks = [Block(desc, source, index, q) for desc in descs]
    if any(block.backward is None for block in blocks):
        return dense(source, n, q), {"branch": "dense", "score_bands": 0, "tail_rows": 0}
    maximum = max(block.score(0) for block in blocks)
    bits = n.bit_length() + 32
    totals = np.zeros(DIMENSION, dtype=object)
    denominator = skipped = visited = 0
    for block in blocks:
        start = paid_mass = 0
        while start < block.n:
            first = block.score(start)
            upper = min(1 << bits, coefficient(first - maximum, bits) + 2)
            if upper <= 2 or (block.n - start) * upper * TAIL_DENOMINATOR <= paid_mass:
                skipped += block.n - start
                break
            stop = block.band_end(start, first)
            weight = coefficient(block.score(stop - 1) - maximum, bits)
            paid_mass += (stop - start) * weight
            if weight:
                totals += weight * block.range_sum(start, stop)
            visited += 1
            start = stop
        denominator += paid_mass
    return emit(totals, denominator, BF_UNIT), {"branch": "score_bins", "score_bands": visited,
                                                "tail_rows": skipped}


def passes_interval_test(upper_mass, residual, mass):
    """Compare sqrt(U*E)/A + sqrt(U/(65536*A)) <= 39/1000 using only integers."""
    if mass == 0:
        return False
    common = 65536 * mass * mass
    squared_vector = 65536 * upper_mass * residual
    squared_rounding = upper_mass * mass
    slack = 39**2 * common - 1000**2 * (squared_vector + squared_rounding)
    return slack >= 0 and slack * slack >= 4 * 1000**4 * squared_vector * squared_rounding


def adaptive_query(source, index, q):
    """Pay for score endpoints, subdividing ranks until one global RMS test passes."""
    q = tuple(int(a) for a in q)
    if len(q) != DIMENSION:
        raise ValueError("a query has 128 coordinates")
    n, nr = SNAPSHOT.unpack(index.get(0, SNAPSHOT.size))
    blocks = [Block(x, source, index, q) for x in
              ROOT_DESC.iter_unpack(index.get(SNAPSHOT.size, ROOT_DESC.size * nr))]
    if any(b.backward is None for b in blocks):
        return dense(source, n, q), {"branch": "dense", "returned_intervals": 0, "zero_weight_rows": 0}
    best = max(b.score(0) for b in blocks)
    bits = n.bit_length() + 32
    heap, terminal = [], []
    upper_mass = residual = mass = 0

    def install(h, a, b):
        nonlocal upper_mass, residual, mass
        block = blocks[h]
        high = min(1 << bits, coefficient(block.score(a) - best, bits) + 2)
        low = coefficient(block.score(b - 1) - best, bits)
        center = min(2 * low, isqrt(low * high))
        if low:
            left_loss = ((center - low)**2 + low - 1) // low
            right_loss = ((high - center)**2 + high - 1) // high
            error = max(left_loss, right_loss)
        else:
            error = high
        m = b - a
        item = (-m * error, h, a, b, m * high, m * center)
        if (m - 1) * 2048 <= a + 1:
            terminal.append(item)
        else:
            heapq.heappush(heap, item)
        upper_mass += m * high
        residual += m * error
        mass += m * center

    for h, block in enumerate(blocks):
        install(h, 0, block.n)
    if not passes_interval_test(upper_mass, residual, mass):
        # First partition into dyadic ranks; this also bounds worst-case refinements.
        heap.clear()
        terminal.clear()
        upper_mass = residual = mass = 0
        for h, block in enumerate(blocks):
            a, width = 0, 1
            while a < block.n:
                b = min(block.n, a + width)
                install(h, a, b)
                a = b
                width *= 2
    while not passes_interval_test(upper_mass, residual, mass):
        if not heap:
            raise AssertionError("the verified finest rank grid must pass")
        negative_error, h, a, b, old_upper, old_mass = heapq.heappop(heap)
        upper_mass -= old_upper
        residual += negative_error
        mass -= old_mass
        split = (a + b) // 2
        install(h, a, split)
        install(h, split, b)
    cells = terminal + heap
    totals = np.zeros(DIMENSION, dtype=object)
    zero_rows = 0
    for _, h, a, b, _, total in cells:
        center = total // (b - a)
        if center:
            totals += center * blocks[h].range_sum(a, b)
        else:
            zero_rows += b - a
    return emit(totals, mass, BF_UNIT), {"branch": "adaptive", "returned_intervals": len(cells),
                                         "zero_weight_rows": zero_rows}


def price(source, index):
    k_lines = sum(a % 4 < 2 for a in source.lines)
    return {"key_read_B": k_lines * LINE, "value_read_B": (len(source.lines) - k_lines) * LINE,
            "index_read_B": index.paid(), "total_read_B": index.paid() + source.paid()}


def edge_checks():
    cases = []
    zero = np.zeros(257, dtype=SOURCE_ROW)
    uniform = (0,) * DIMENSION
    cases.append(("zero_RMS", zero.copy(), uniform))
    zero["value"][0, :2] = (0x0001, 0x8001)
    cases.append(("opposite_FP32_subnormal_coordinates", zero.copy(), uniform))
    zero["value"][1, 2] = 0x7f7f
    zero["value"][2, 2] = 0xff7f
    cases.append(("largest_finite_BF16_cancellation_and_minimum_subnormals", zero.copy(), uniform))
    source = fixture(257)
    cases.append(("wide_query", source, (1 << 704,) * DIMENSION))
    cases.append(("outside_cone", source, queries()["outside"]))
    count, a, k = cliff_parameters()
    descending = np.zeros(count, dtype=SOURCE_ROW)
    descending["key"][a + k:, 0] = 0xbf80
    descending["value"][a:a + k, 0] = 0x3f80
    cases.append(("rare_value_cliff", descending[::-1].copy(), (512 * BF_UNIT, *(0,) * 127)))
    result = {}
    for name, rows, q in cases:
        raw, data, _ = seal_checkpoints(rows, 64)
        source, index = Purchaser(raw), Purchaser(data)
        out, details = adaptive_query(source, index, q)
        if "subnormal" in name:
            assert out[:3].tolist() == [0xff, 0x800000ff, 0]
        result[name] = details | price(source, index) | audit(rows, q, out)
        result[name]["first_three_words"] = [hex(int(w)) for w in out[:3]]
    return result


def main():
    panels = []
    for n in (4096, 16384, 65536):
        rows = fixture(n)
        q = queries()
        for g in (1, 16, 64):
            raw, data, writer = seal_checkpoints(rows, g)
            for method, reader in (("score_bands", prefix_query), ("adaptive_ranges", adaptive_query)):
                cold = {}
                source, index = Purchaser(raw), Purchaser(data)
                for name in ("diffuse", "concentrated", "reverse", "reverse_diffuse"):
                    fresh_source, fresh_index = Purchaser(raw), Purchaser(data)
                    out, details = reader(fresh_source, fresh_index, q[name])
                    cold[name] = details | price(fresh_source, fresh_index)
                    cold[name]["output_FP32_sha256"] = sha256(out.tobytes()).hexdigest()
                    # Varying the checkpoint spacing gives the same exact signed range sums.
                    if g == 1:
                        cold[name]["RMS_error_ratio_upper"] = audit(rows, q[name], out)["RMS_error_ratio_upper"]
                    else:
                        first = next(p for p in panels if p["rows"] == n and p["spacing"] == 1 and p["method"] == method)
                        assert cold[name]["output_FP32_sha256"] == first["single_heads"][name]["output_FP32_sha256"]
                    grouped, _ = reader(source, index, q[name])
                    assert np.array_equal(out, grouped)
                panels.append({"rows": n, "spacing": g, "method": method, "index_sha256": sha256(data).hexdigest(),
                               "source_sha256": sha256(raw).hexdigest(), "writer": writer,
                               "single_heads": cold, "four_head_shared": price(source, index),
                               "dense_shared_KV_read_B": len(raw)})
    result = {"score_gap_upper": "1/15", "tail_mass_upper_per_retained_mass": "2^-24",
              "output_target_RMS": "0.039", "dimension": DIMENSION, "panels": panels,
              "supplied_query_and_output_B_per_native_head": [256, 512],
              "adaptive_numeric_and_fallback": edge_checks()}
    Path(__file__).with_name("prefix-receipt.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
