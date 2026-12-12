"""Packed key-only publisher and categorical reader. Inputs to the query are paid byte ranges."""
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from random import Random
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "alternatives"), str(HERE.parent)]
from canonical.check_geometry import band_cut
from chain import (BF_UNIT, DIMENSION, LINE, SOURCE_ROW, Blob, Purchaser, _scaled_matrix,
                   coefficient, exact_dot, nearest, slope_box)

HEADER = struct.Struct("<QQ")
ROOT = struct.Struct("<QQQ")
KEY_BYTES = 2 * DIMENSION
MEDIAN_BATCH = 3717
MEDIAN_DRAWS = 5 * MEDIAN_BATCH
MEAN_DRAWS = 1 << 15
GRID = 1 << 16


def aligned(size):
    return LINE * ((size + LINE - 1) // LINE)


def seal_block(raw, start, size):
    backing = Purchaser(raw)
    words = np.empty((size, DIMENSION), dtype="<u2")
    for slot in range(size):
        data = backing.get((start+slot)*SOURCE_ROW.itemsize, KEY_BYTES)
        words[slot] = np.frombuffer(data, dtype="<u2")
    keys, _ = _scaled_matrix(words, "key")
    order = np.argsort(np.sum(keys, axis=1), kind="stable")
    gate = slope_box(keys[order]).tobytes()
    ids = np.asarray(start+order, dtype="<u4").tobytes()
    return gate, ids, backing.paid()


def publish(rows, all_appends=False):
    if rows.dtype != SOURCE_ROW or not 0 < len(rows) < (1 << 32):
        raise ValueError("the native replay requires a nonempty prefix with 32-bit row IDs")
    raw = rows.tobytes()
    live = {}
    builds = key_reads = payload_writes = directory_reads = directory_writes = 0

    def seal(start, size):
        nonlocal builds, key_reads, payload_writes
        gate, ids, bought = seal_block(raw, start, size)
        builds += 1
        key_reads += bought
        payload_writes += aligned(len(gate)) + aligned(len(ids))
        return gate, ids

    n = len(rows)
    if all_appends:
        for end in range(1, n+1):
            if end > 1:
                directory_reads += aligned(HEADER.size+ROOT.size*(end-1).bit_count())
            size = 1
            while True:
                block = seal(end-size, size)
                if size not in live:
                    live[size] = block
                    break
                del live[size]
                size *= 2
            directory_writes += aligned(HEADER.size+ROOT.size*len(live))
    else:
        start = 0
        for bit in reversed(range(n.bit_length())):
            size = 1 << bit
            if n & size:
                live[size] = seal(start, size)
                start += size
        directory_writes = aligned(HEADER.size + ROOT.size*len(live))

    # Export a compact fixture; live binary root objects need not relocate on a carry.
    exported = Blob()
    directory = bytearray(HEADER.pack(n, len(live)))
    exported.add(bytes(HEADER.size + ROOT.size*len(live)))
    for size in sorted(live, reverse=True):
        gate, ids = live[size]
        directory.extend(ROOT.pack(size, exported.add(gate), exported.add(ids)))
    exported.data[:len(directory)] = directory
    directory_extent = aligned(len(directory))
    writer = {
        "scope": "all appends and carries" if all_appends else "displayed prefix seals",
        "incoming_KV_read_B": len(raw), "retained_KV_write_B": len(raw),
        "sealed_roots_including_retired": builds, "seal_original_key_read_B": key_reads,
        "gate_and_permutation_write_B": payload_writes, "previous_directory_read_B": directory_reads,
        "directory_write_B": directory_writes, "resident_raw_KV_B": len(raw),
        "resident_key_only_index_B": len(exported.data),
        "fixture_export_root_read_B": len(exported.data)-directory_extent,
        "fixture_export_write_B_including_directory_rewrite": len(exported.data)+directory_extent,
    }
    return raw, exported.data, writer


class Entropy:
    """Use whole 128 B PRNG blocks for deterministic replay of fair-bit algorithms."""
    def __init__(self, seed):
        self.rng = Random(seed)
        self.buffer = self.available = self.used = self.blocks = self.range_trials = 0

    def take(self, bits):
        while self.available < bits:
            self.buffer |= self.rng.getrandbits(8*LINE) << self.available
            self.available += 8*LINE
            self.blocks += 1
        word = self.buffer & ((1 << bits)-1)
        self.buffer >>= bits
        self.available -= bits
        self.used += bits
        return word

    def below(self, bound):
        width = (bound-1).bit_length()
        if width == 0:
            return 0
        while True:
            self.range_trials += 1
            word = self.take(width)
            if word < bound:
                return word


def accept(difference, cap_exponent, entropy):
    """Compare U in a nested open-left dyadic interval with exp(score)/2^-cap_exponent."""
    if difference == 0:
        if cap_exponent:
            raise ArithmeticError("a maximum must have cap one")
        return True, 0, 0
    prefix = bits = 0
    while True:
        prefix = (prefix << 8) | entropy.take(8)
        bits += 8
        low = coefficient(-difference, bits + cap_exponent + 2)
        high = min(1 << (bits+2), low+2)
        if 4*(prefix+1) <= low:
            return True, bits, prefix
        if 4*prefix >= high:
            return False, bits, prefix


class Backing:
    """Stage an original row, rank address or header only after its first paid access."""
    def __init__(self, raw, index):
        self.raw, self.index = Purchaser(raw), Purchaser(index)
        self.n, self.root_count = HEADER.unpack(self.index.get(0, HEADER.size))
        self.directory = None
        self.gates, self.rank_ids, self.keys, self.values = {}, {}, {}, {}

    def oriented_roots(self, q):
        if self.directory is None:
            records = self.index.get(HEADER.size, self.root_count*ROOT.size)
            self.directory = list(ROOT.iter_unpack(records))
        oriented = []
        for length, gate, permutation in self.directory:
            if gate not in self.gates:
                data = self.index.get(gate, 4*DIMENSION)
                self.gates[gate] = np.frombuffer(data, dtype="<i2").reshape(2, DIMENSION)
            slopes = self.gates[gate]
            lower = sum(int(slopes[int(x < 0), j])*x for j, x in enumerate(q))
            upper = sum(int(slopes[int(x >= 0), j])*x for j, x in enumerate(q))
            if lower < 0 < upper:
                return None
            oriented.append((length, permutation, lower >= 0))
        return oriented

    def original(self, root, rank):
        length, permutation, reverse = root
        if permutation is None:
            return rank
        slot = length-1-rank if reverse else rank
        address = permutation + 4*slot
        if address not in self.rank_ids:
            self.rank_ids[address], = struct.unpack("<I", self.index.get(address, 4))
        return self.rank_ids[address]

    def key(self, row):
        if row not in self.keys:
            self.keys[row] = self.raw.get(row*SOURCE_ROW.itemsize, KEY_BYTES)
        return np.frombuffer(self.keys[row], dtype="<u2")

    def buy_value(self, row):
        if row not in self.values:
            self.values[row] = self.raw.get(row*SOURCE_ROW.itemsize+KEY_BYTES, KEY_BYTES)


@dataclass(frozen=True)
class Span:
    root: tuple
    start: int
    stop: int
    exponent: int


class Head:
    def __init__(self, backing, q, seed, tail_bits=0):
        self.b = backing
        self.q = tuple(map(int, q))
        if len(self.q) != DIMENSION:
            raise ValueError("the packed reader requires 128 query coordinates")
        self.entropy = Entropy(seed)
        if tail_bits < 0:
            raise ValueError("the extra tail precision must be nonnegative")
        self.J = backing.n.bit_length() + tail_bits
        self.dots = {}
        self.spans, self.ends, self.accepted, self.trace = [], [], [], []
        physical = (backing.n, None, False)
        if not any(self.q):
            self.branch = "uniform_zero_query"
            self.J = 0
            self.best = 0
            self.add(physical, 0, backing.n, 0)
            return
        roots = backing.oriented_roots(self.q)
        if roots is None:
            self.branch = "dense_key_preparation"
            scores = [self.score(row) for row in range(backing.n)]
            self.best = max(scores)
            cuts = self.cuts()
            start = 0
            last = self.exponent(scores[0], cuts)
            for row in range(1, backing.n):
                e = self.exponent(scores[row], cuts)
                if e != last:
                    self.add(physical, start, row, last)
                    start, last = row, e
            self.add(physical, start, backing.n, last)
            return
        self.branch = "ranked_score_cuts"
        self.best = max(self.score(backing.original(root, 0)) for root in roots)
        cuts = self.cuts()
        for root in roots:
            previous = 0
            for j, cut in enumerate(cuts):
                low, high = previous, root[0]
                while low < high:
                    mid = (low+high)//2
                    if self.score(backing.original(root, mid)) >= cut:
                        low = mid+1
                    else:
                        high = mid
                self.add(root, previous, low, max(0, j-1))
                previous = low
            self.add(root, previous, root[0], self.J)

    def cuts(self):
        return [band_cut(self.best, Fraction(0), j) for j in range(self.J+1)]

    def exponent(self, score, cuts):
        return next((max(0, j-1) for j, cut in enumerate(cuts) if score >= cut), self.J)

    def add(self, root, start, stop, exponent):
        if start < stop:
            self.spans.append(Span(root, start, stop, exponent))
            before = self.ends[-1] if self.ends else 0
            self.ends.append(before + ((stop-start) << (self.J-exponent)))

    def score(self, row):
        if row not in self.dots:
            self.dots[row] = exact_dot(self.q, self.b.key(row))
        return self.dots[row]

    def extend(self, draws):
        total = self.ends[-1]
        while len(self.accepted) < draws:
            ticket = self.entropy.below(total)
            index = bisect_right(self.ends, ticket)
            local = ticket - (self.ends[index-1] if index else 0)
            span = self.spans[index]
            rank = span.start + (local >> (self.J-span.exponent))
            row = self.b.original(span.root, rank)
            difference = 0 if self.branch == "uniform_zero_query" else self.best-self.score(row)
            success, bits, prefix = accept(difference, span.exponent, self.entropy)
            self.trace.append((ticket, row, span.exponent, success, bits, prefix))
            if success:
                self.accepted.append(row)
                self.b.buy_value(row)

    def output(self, median):
        length = MEDIAN_BATCH if median else MEAN_DRAWS
        groups = 5 if median else 1
        den = GRID if median else length
        small, extra = divmod(den, length)
        sums = []
        for i in range(groups):
            ids = self.accepted[i*length:(i+1)*length]
            if len(ids) != length:
                raise ValueError("a batch is incomplete")
            counts = Counter()
            for j, row in enumerate(ids):
                counts[row] += small + (j < extra)
            data = b"".join(self.b.values[row] for row in counts)
            words = np.frombuffer(data, dtype="<u2").reshape(-1, DIMENSION)
            values, shift = _scaled_matrix(words, "value")
            result = np.asarray(list(counts.values()), dtype=object) @ values
            sums.append([int(x) << shift for x in result])
        middle = [sorted(c)[groups//2] for c in zip(*sums, strict=True)]
        return np.asarray([nearest(x, den*BF_UNIT) for x in middle], dtype="<u4")
