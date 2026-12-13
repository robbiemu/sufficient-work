"""Certified attention from purchased score enclosures in one fixed sheared order."""
from dataclasses import dataclass
import heapq
from math import isqrt
import struct

import numpy as np

from storage import BF_UNIT, BOX, DIMENSION, GRAIN, HEADER, SOURCE_ROW, bf_units, directory
from chain import coefficient, dense, emit, exact_dot
from prefix_compare import Block, passes_interval_test

RANK_TOLERANCE_DEN = 16384
MAX_TUBE_WIDTH = isqrt(DIMENSION * BF_UNIT**4) // 32


class DenseFallback(Exception):
    pass


class BoughtKeys:
    def __init__(self, source, limit):
        self.source, self.limit = source, limit
        self.words = {}

    def key(self, row):
        if row not in self.words:
            if len(self.words) == self.limit:
                raise DenseFallback
            payload = self.source.get(row * SOURCE_ROW.itemsize, 2 * DIMENSION)
            self.words[row] = np.frombuffer(payload, dtype="<u2")
        return self.words[row]


@dataclass(frozen=True)
class Tube:
    start: int
    stop: int
    low: int
    high: int


@dataclass(frozen=True)
class Cell:
    headroot: int
    node: int
    start: int
    stop: int
    low: int
    high: int
    witness: int
    tube: Tube | None


class RankRoot(Block):
    """Retain the reviewed exact signed checkpoint decoder and interval-sum interface."""
    def __init__(self, descriptor, ordinal, source, index, q, key_bank):
        self.start_id, self.n, self.base = descriptor
        self.ordinal, self.source, self.index, self.q = ordinal, source, index, q
        self.key_bank = key_bank
        self.qsum = sum(q)
        self.g = GRAIN
        self.backward = False
        self.rank_ids = {}
        self.anchors = {}
        self.scores = {}
        self.box_reads = 0
        self.checkpoint_cache = {0: np.zeros(DIMENSION, dtype=object)}
        self.prefix_cache = dict(self.checkpoint_cache)
        self.widths = None
        if self.base:
            projection, perm, width, sums, boxes, self.shift = HEADER.unpack(
                index.get(self.base, HEADER.size))
            self.projection, self.perm = self.base + projection, self.base + perm
            self.width_location, self.data = self.base + width, self.base + sums
            self.boxes = self.base + boxes
            reference = self.key_bank.key(self.raw_id(0))
            self.offset = exact_dot(q, reference) - self.qsum * bf_units(reference[0])

    def raw_id(self, slot):
        return super().raw_id(slot) if self.base else self.start_id + slot

    def anchor(self, slot):
        if slot not in self.anchors:
            word, = struct.unpack("<H", self.index.get(self.projection + 2 * slot, 2))
            self.anchors[slot] = bf_units(word)
        return self.anchors[slot]

    def exact(self, slot):
        if slot not in self.scores:
            self.scores[slot] = exact_dot(self.q, self.key_bank.key(self.raw_id(slot)))
        return self.scores[slot]

    def box(self, node):
        self.box_reads += 1
        payload = self.index.get(self.boxes + (node - 1) * BOX.itemsize, BOX.itemsize)
        data = np.frombuffer(payload, dtype=BOX)[0]
        low = high = 0
        for q, l, h in zip(self.q[1:], data["low"], data["high"], strict=True):
            a, b = int(l) * q, int(h) * q
            low += min(a, b)
            high += max(a, b)
        shift = int(data["shift"])
        return self.offset + (low << shift), self.offset + (high << shift)

    def cell(self, node, start, stop, parent=None):
        tube = parent.tube if parent is not None else None
        if tube is None and self.base and stop - start >= GRAIN:
            rl, rh = self.box(node)
            if rh - rl <= MAX_TUBE_WIDTH:
                tube = Tube(start, stop, rl, rh)
        elif tube is not None:
            rl, rh = tube.low, tube.high
        else:
            scores = [self.exact(i) for i in range(start, stop)]
            low, high = min(scores), max(scores)
            return Cell(self.ordinal, node, start, stop, low, high, high, None)

        left = self.qsum * self.anchor(start)
        right = self.qsum * self.anchor(stop - 1)
        low, high = min(left, right) + rl, max(left, right) + rh
        witness = max(left, right) + rl
        if parent is not None:
            low, high = max(parent.low, low), min(parent.high, high)
            witness = max(witness, low)
        return Cell(self.ordinal, node, start, stop, low, high, witness, tube)

    def split(self, cell):
        mid = (cell.start + cell.stop) // 2
        return (self.cell(2 * cell.node, cell.start, mid, cell),
                self.cell(2 * cell.node + 1, mid, cell.stop, cell))

    def frozen(self, cell):
        if cell.stop - cell.start == 1:
            return True
        if cell.tube is None:
            return False
        rank = (cell.tube.stop - cell.stop if self.qsum >= 0 else cell.start - cell.tube.start) + 1
        return (cell.stop - cell.start - 1) * RANK_TOLERANCE_DEN <= rank

    def prefix(self, rank):
        if self.base:
            return super().prefix(rank)
        if rank not in self.prefix_cache:
            result = self.checkpoint_cache[0].copy()
            for slot in range(rank):
                address = self.raw_id(slot) * SOURCE_ROW.itemsize + 2 * DIMENSION
                words = np.frombuffer(self.source.get(address, 2 * DIMENSION), dtype="<u2")
                result += np.asarray([bf_units(w) for w in words], dtype=object)
            self.prefix_cache[rank] = result
        return self.prefix_cache[rank]


def reference_frontier(roots, initial, details):
    """A real row attains at least each witness. The largest cell high bounds every row."""
    heap = [(-c.high, c.headroot, c.start, c) for c in initial]
    heapq.heapify(heap)
    witness = max(c.witness for c in initial)
    while -heap[0][0] - witness > MAX_TUBE_WIDTH:
        _, _, _, cell = heapq.heappop(heap)
        details["reference_splits"] += 1
        for child in roots[cell.headroot].split(cell):
            witness = max(witness, child.witness)
            heapq.heappush(heap, (-child.high, child.headroot, child.start, child))
    reference = -heap[0][0]
    return reference, witness, [entry[-1] for entry in heap]


def ticks(cell, reference, bits):
    high = min(1 << bits, coefficient(min(cell.high, reference) - reference, bits) + 2)
    low = coefficient(cell.low - reference, bits)
    center = min(2 * low, isqrt(low * high))
    if low == 0:
        error = high
    else:
        error = max(((center - low)**2 + low - 1) // low,
                    ((high - center)**2 + high - 1) // high)
    return high, center, error


def approximate(roots, frontier, reference, bits, details):
    upper = mass = residual = 0
    heap, done = [], []

    def install(cell):
        nonlocal upper, mass, residual
        hi, center, err = ticks(cell, reference, bits)
        size = cell.stop - cell.start
        upper += size * hi
        mass += size * center
        residual += size * err
        item = (-size * err, cell.headroot, cell.start, cell, hi, center)
        if roots[cell.headroot].frozen(cell):
            done.append(item)
        else:
            heapq.heappush(heap, item)

    for cell in frontier:
        install(cell)
    while not passes_interval_test(upper, residual, mass):
        if not heap:
            raise AssertionError("a fully frozen cover must pass")
        loss, r, _, cell, hi, center = heapq.heappop(heap)
        size = cell.stop - cell.start
        upper -= size * hi
        mass -= size * center
        residual += loss
        details["accuracy_splits"] += 1
        for child in roots[r].split(cell):
            install(child)
    selected = sorted(done + heap, key=lambda item: (item[1], item[2]))
    totals = np.zeros(DIMENSION, dtype=object)
    # Coalesce adjacent equal coefficients before asking for signed prefix differences.
    runs = []
    for _, r, start, cell, _, center in selected:
        if runs and (r, start, center) == (runs[-1][0], runs[-1][2], runs[-1][3]):
            runs[-1][2] = cell.stop
        else:
            runs.append([r, start, cell.stop, center])
    for r, a, b, center in runs:
        if center:
            totals += center * roots[r].range_sum(a, b)
    details.update(intervals=len(selected), nonzero_runs=sum(c > 0 for _, _, _, c in runs),
                   zero_weight_rows=sum(b-a for _, a, b, c in runs if c == 0),
                   U=upper, A=mass, E=residual)
    return emit(totals, mass, BF_UNIT)


def query(source, index, handle, q):
    q = tuple(int(x) for x in q)
    if len(q) != DIMENSION:
        raise ValueError("supply all 128 integer lattice coordinates")
    n, entries = directory(handle, index)
    budget = BoughtKeys(source, max(256, n // 8))
    roots = []
    details = dict(branch="intervals", reference_splits=0, accuracy_splits=0,
                   attempted_key_limit=budget.limit)
    try:
        for j, entry in enumerate(entries):
            roots.append(RankRoot(entry, j, source, index, q, budget))
        initial = [root.cell(1, 0, root.n) for root in roots]
        details["packed_roots"] = sum(bool(r.base) for r in roots)
        details["initial_thin_roots"] = sum(c.tube is not None for c in initial)
        reference, witness, frontier = reference_frontier(roots, initial, details)
        details.update(reference_dot=reference, witness_lower_dot=witness)
        result = approximate(roots, frontier, reference, n.bit_length() + 32, details)
    except DenseFallback:
        details["branch"] = "dense_after_key_budget"
        result = dense(source, n, q)
    details["distinct_attempted_original_keys"] = len(budget.words)
    details["boxes_purchased"] = sum(r.box_reads for r in roots)
    return result, details
