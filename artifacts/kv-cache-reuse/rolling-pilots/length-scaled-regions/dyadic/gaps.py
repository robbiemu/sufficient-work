"""Finite-bit shared marks and addressed, progressive geometric gaps.

GapTape(seed, horizon=n) uses a reproducible Python Random bit source.
With seed=None it uses SystemRandom. A bit_source.getrandbits(k) or callable
can be supplied instead. The distributional proof assumes independent fair
bits. All regions in one call are fixed, pairwise disjoint [start, stop)
ranges. No row allocation or enumeration is proportional to an unopened
range. complete(m) is a terminal, separately metered dense checker operation.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from fractions import Fraction
import math
import operator
import random


class GapFailure(RuntimeError):
    """This call can no longer complete sparse discovery."""


class PrecisionLimit(GapFailure):
    """The controller must finish dense after a paid ambiguity reaches its limit."""


class EntropyError(GapFailure):
    """A supplied physical bit source failed its declared interface."""


@dataclass(slots=True)
class _Meter:
    advance_calls: int = 0
    unchanged_bands: int = 0
    positive_bands: int = 0
    regions: int = 0
    proposals: int = 0
    gap_requests: int = 0
    terminal_gaps: int = 0
    deterministic_gaps: int = 0
    gap_comparisons: int = 0
    gap_retries: int = 0
    survival_divisions: int = 0
    survival_integer_products: int = 0
    max_gap_bits: int = 0
    max_grid_bits: int = 0
    max_cutoff_input_bits: int = 0
    gap_bits: int = 0
    mark_bits: int = 0
    random_bits: int = 0
    entropy_calls: int = 0
    entropy_failures: int = 0
    mark_round_calls: int = 0
    mark_round_tests: int = 0
    mark_interval_calls: int = 0
    max_mark_bits: int = 0
    precision_exits: int = 0
    old_ids_passed: int = 0
    merged_ids_written: int = 0
    tree_nodes_allocated: int = 0
    tree_nodes_visited: int = 0
    tree_rebalances: int = 0
    tree_rotations: int = 0
    max_tree_height: int = 0


class _Entropy:
    """Retain all unused bits of each physical source purchase."""

    def __init__(self, getrandbits, meter, buffer=0, available=0):
        self.getrandbits = getrandbits
        self.meter = meter
        self.buffer = buffer
        self.available = available
        self.opening = available

    def take(self, width, *, gap=False):
        if width > self.available:
            purchase = ((width - self.available + 63) // 64) * 64
            self.meter.entropy_calls += 1
            try:
                block = self.getrandbits(purchase)
            except Exception as error:
                self.meter.entropy_failures += 1
                raise EntropyError("the getrandbits source failed") from error
            if not isinstance(block, int) or block < 0 or block.bit_length() > purchase:
                self.meter.entropy_failures += 1
                raise EntropyError("getrandbits returned a value outside its requested width")
            self.buffer = (self.buffer << purchase) | block
            self.available += purchase
            self.meter.random_bits += purchase
        self.available -= width
        result = self.buffer >> self.available
        self.buffer &= (1 << self.available) - 1
        if gap:
            self.meter.gap_bits += width
        else:
            self.meter.mark_bits += width
        return result

    def checker(self, meter):
        return _Entropy(self.getrandbits, meter, self.buffer, self.available)


@dataclass(slots=True)
class _Node:
    key: int
    value: object
    left: _Node | None = None
    right: _Node | None = None
    height: int = 1


def _height(node):
    return node.height if node is not None else 0


def _update(node):
    node.height = 1 + max(_height(node.left), _height(node.right))


class _Ordered:
    """An iterative AVL map gives deterministic addressed lookup and insertion."""

    def __init__(self, meter):
        self.root = None
        self.meter = meter

    def neighbors(self, key):
        before = after = None
        node = self.root
        while node is not None:
            self.meter.tree_nodes_visited += 1
            if key == node.key:
                return before, node.value, after
            if key < node.key:
                after, node = node.value, node.left
            else:
                before, node = node.value, node.right
        return before, None, after

    def _rotate(self, root, left):
        self.meter.tree_rotations += 1
        if left:
            top = root.right
            root.right, top.left = top.left, root
        else:
            top = root.left
            root.left, top.right = top.right, root
        _update(root)
        _update(top)
        return top

    def _balance(self, node):
        self.meter.tree_rebalances += 1
        delta = _height(node.left) - _height(node.right)
        if delta > 1:
            top = node.left
            if _height(top.right) > _height(top.left):
                node.left = self._rotate(top, True)
            return self._rotate(node, False)
        if delta < -1:
            top = node.right
            if _height(top.left) > _height(top.right):
                node.right = self._rotate(top, False)
            return self._rotate(node, True)
        _update(node)
        return node

    def insert(self, key, value):
        path = []
        node = self.root
        while node is not None:
            self.meter.tree_nodes_visited += 1
            if key == node.key:
                raise RuntimeError("duplicate addressed insertion")
            left = key < node.key
            path.append((node, left))
            node = node.left if left else node.right
        self.meter.tree_nodes_allocated += 1
        child = _Node(key, value)
        for parent, left in reversed(path):
            if left:
                parent.left = child
            else:
                parent.right = child
            child = self._balance(parent)
        self.root = child
        self.meter.max_tree_height = max(self.meter.max_tree_height, child.height)

    def items(self):
        """In-order traversal for the dense checker only."""
        stack = []
        node = self.root
        while stack or node is not None:
            while node is not None:
                stack.append(node)
                node = node.left
            node = stack.pop()
            yield node.key, node.value
            node = node.right


class _Survival:
    """Enclose q**r in integer ticks by outward products of cached binary powers."""

    def __init__(self, numerator, denominator, meter):
        self.numerator = numerator
        self.denominator = denominator
        self.meter = meter
        self.precision = -1
        self.powers = []

    def _product(self, x, y, precision):
        self.meter.survival_integer_products += 2
        low = (x[0] * y[0]) >> precision
        high = (x[1] * y[1] + self.mask) >> precision
        return low, high

    def power(self, exponent, precision):
        if self.precision != precision:
            self.precision = precision
            self.mask = (1 << precision) - 1
            low, remainder = divmod(self.numerator << precision, self.denominator)
            self.meter.survival_divisions += 1
            self.powers = [(low, low + bool(remainder))]
        while len(self.powers) < exponent.bit_length():
            base = self.powers[-1]
            self.powers.append(self._product(base, base, precision))
        result = None
        pos = 0
        while exponent:
            if exponent & 1:
                factor = self.powers[pos]
                result = factor if result is None else self._product(result, factor, precision)
            exponent >>= 1
            pos += 1
        return result if result is not None else (1 << precision, 1 << precision)


def _limit(meter, operation, bits):
    meter.precision_exits += 1
    raise PrecisionLimit(f"{operation} unresolved at the {bits}-bit precision limit")


def _gap(count, survival, entropy, precision_limit):
    """Return failures before a hit, or count for a terminal miss."""
    meter = entropy.meter
    meter.gap_requests += 1
    if survival.numerator == 0:
        meter.deterministic_gaps += 1
        return 0
    lo, hi = 0, count + 1
    bits = min(precision_limit, max(64, 2 * count.bit_length() + 5))
    prefix = entropy.take(bits, gap=True)
    meter.max_gap_bits = max(meter.max_gap_bits, bits)
    while hi - lo > 1:
        middle = (lo + hi) // 2
        lower, upper = survival.power(middle, bits)
        meter.gap_comparisons += 1
        if prefix + 1 <= lower:
            lo = middle
        elif prefix > upper:
            hi = middle
        else:
            if bits == precision_limit:
                _limit(meter, "geometric gap", bits)
            more = min(32, precision_limit - bits)
            prefix = (prefix << more) | entropy.take(more, gap=True)
            bits += more
            meter.gap_retries += 1
            meter.max_gap_bits = max(meter.max_gap_bits, bits)
    if lo == count:
        meter.terminal_gaps += 1
    return lo


@dataclass(slots=True, frozen=True)
class _Band:
    lower: int
    span: int
    grid: int


@dataclass(slots=True)
class _Handle:
    band: _Band
    prefix: int = 0
    size: int = 0
    rounded: float | None = None

    def copy(self):
        return _Handle(self.band, self.prefix, self.size, self.rounded)

    def endpoints(self, bits, entropy, precision_limit):
        bits = operator.index(bits)
        if bits < 0:
            raise ValueError("precision must be a nonnegative integer")
        if bits > precision_limit:
            _limit(entropy.meter, "requested mark interval", precision_limit)
        if self.size < bits:
            extra = bits - self.size
            self.prefix = (self.prefix << extra) | entropy.take(extra)
            self.size = bits
            entropy.meter.max_mark_bits = max(entropy.meter.max_mark_bits, bits)
        lower = (self.band.lower << self.size) + self.band.span * self.prefix
        return lower, lower + self.band.span, self.band.grid + self.size

    def interval(self, bits, entropy, precision_limit):
        entropy.meter.mark_interval_calls += 1
        lower, upper, shift = self.endpoints(bits, entropy, precision_limit)
        unit = 1 << shift
        return Fraction(lower, unit), Fraction(upper, unit)

    def word(self, entropy, precision_limit):
        meter = entropy.meter
        meter.mark_round_calls += 1
        if self.rounded is None:
            bits = min(precision_limit, max(64, self.size))
            while True:
                lower, upper, shift = self.endpoints(bits, entropy, precision_limit)
                meter.mark_round_tests += 1
                first = _nearest_binary64(lower, shift)
                last = _nearest_binary64(upper, shift)
                if first == last:
                    self.rounded = first
                    break
                if bits == precision_limit:
                    _limit(meter, "binary64 mark", bits)
                bits = min(precision_limit, bits + 32)
        return self.rounded


def _nearest_binary64(numerator, shift):
    """Correct nearest-even binary64 for numerator * 2**-shift in [0,1]."""
    if not numerator:
        return 0.0
    exponent = numerator.bit_length() - 1 - shift
    spacing = max(-1074, exponent - 52)
    drop = shift + spacing
    if drop > 0:
        significand = numerator >> drop
        remainder = numerator - (significand << drop)
        halfway = 1 << (drop - 1)
        if remainder > halfway or (remainder == halfway and significand & 1):
            significand += 1
    else:
        significand = numerator << -drop
    return math.ldexp(float(significand), spacing)


def _tick(cutoff, bits, meter):
    """Round the nonnegative proposal envelope up and saturate at one."""
    if cutoff == math.inf:
        meter.max_cutoff_input_bits = max(meter.max_cutoff_input_bits, 64)
        return 1 << bits
    if cutoff < 0:
        raise ValueError("a proposal cutoff must be nonnegative")
    if hasattr(cutoff, "as_integer_ratio"):
        p, q = cutoff.as_integer_ratio()
        numerator, denominator = operator.index(p), operator.index(q)
    else:
        cut = Fraction(cutoff)
        numerator, denominator = cut.numerator, cut.denominator
    size = max(numerator.bit_length(), denominator.bit_length())
    meter.max_cutoff_input_bits = max(meter.max_cutoff_input_bits, size)
    if numerator >= denominator:
        return 1 << bits
    return -(-(numerator << bits) // denominator)


@dataclass(slots=True)
class _Region:
    start: int
    stop: int
    grid: int
    tick: int = 0
    rows: list[int] = field(default_factory=list)


def _merge(old, new):
    if not new:
        return old
    if not old:
        return new.copy()
    merged = []
    i = j = 0
    while i < len(old) and j < len(new):
        if old[i] < new[j]:
            merged.append(old[i])
            i += 1
        else:
            merged.append(new[j])
            j += 1
    while i < len(old):
        merged.append(old[i])
        i += 1
    while j < len(new):
        merged.append(new[j])
        j += 1
    return merged


class CompletedTape(Sequence):
    """Terminal dense checker vector. Exact nested intervals are also available."""

    def __init__(self, handles, entropy, limit):
        self._handles = handles
        self._entropy = entropy
        self._limit = limit
        self._words = tuple(h.word(entropy, limit) for h in handles)

    def __len__(self):
        return len(self._words)

    def __getitem__(self, index):
        return self._words[index]

    def interval(self, row, bits):
        if row < 0 or row >= len(self):
            raise IndexError(row)
        return self._handles[row].interval(bits, self._entropy, self._limit)

    def receipt(self):
        result = asdict(self._entropy.meter)
        result.update(checker_only=True, completed_rows=len(self),
                      opening_reservoir_bits=self._entropy.opening,
                      unused_reservoir_bits=self._entropy.available)
        return result


class GapTape:
    """One conditioned mark per address, shared by every head and reached level.

    advance returns all fresh proposals in a region when its outward cutoff
    rises. It eagerly finishes local proposal generation for that region,
    before the controller fetches any payload. A decrease returns an empty
    list. For an asymptotic dense-exit bill, provide the whole-call horizon
    in advance. Decreasing precision_limit is useful for stress tests.
    """

    def __init__(self, seed=None, *, horizon=None, resolution_bits=64,
                 bit_source=None, precision_limit=None):
        horizon = None if horizon is None else operator.index(horizon)
        resolution_bits = operator.index(resolution_bits)
        precision_limit = None if precision_limit is None else operator.index(precision_limit)
        if horizon is not None and horizon < 0:
            raise ValueError("horizon must be a nonnegative integer")
        if resolution_bits < 64:
            raise ValueError("resolution_bits must be at least 64")
        if precision_limit is not None and precision_limit < 1:
            raise ValueError("precision_limit must be a positive integer")
        if bit_source is None:
            bit_source = random.SystemRandom() if seed is None else random.Random(seed)
            self._source = "system-getrandbits" if seed is None else "seeded-Python-Random"
        else:
            self._source = "external-getrandbits"
        getrandbits = getattr(bit_source, "getrandbits", bit_source)
        if not callable(getrandbits):
            raise TypeError("bit_source must supply getrandbits(k)")
        self.horizon = horizon
        self.resolution_bits = resolution_bits
        self._limit_override = precision_limit
        self._meter = _Meter()
        self._entropy = _Entropy(getrandbits, self._meter)
        self._regions = _Ordered(self._meter)
        self._marks = _Ordered(self._meter)
        self._max_stop = 0
        self._failed = False
        self._frozen = False
        self._complete = None

    @property
    def precision_limit(self):
        if self._limit_override is not None:
            return self._limit_override
        extent = self.horizon if self.horizon is not None else self._max_stop
        address_bits = max(1, extent.bit_length())
        grid = max(self.resolution_bits, 2 * address_bits)
        return max(1152, grid + 32) + 8 * address_bits

    def _region(self, start, stop, grid):
        before, matching, after = self._regions.neighbors(start)
        if matching is not None:
            if matching.stop != stop:
                raise ValueError("overlapping regions have different boundaries")
            return matching
        if (before is not None and before.stop > start) or (after is not None and after.start < stop):
            raise ValueError("regions in one call must be disjoint")
        region = _Region(start, stop, grid)
        self._regions.insert(start, region)
        self._max_stop = max(self._max_stop, stop)
        self._meter.regions += 1
        self._meter.max_grid_bits = max(self._meter.max_grid_bits, grid)
        return region

    def advance(self, start, stop, cutoff):
        """Return sorted fresh IDs from [start, stop) under the outward cutoff."""
        if self._failed or self._frozen:
            raise RuntimeError("this tape has finished its paid discovery")
        start, stop = operator.index(start), operator.index(stop)
        if not 0 <= start <= stop:
            raise ValueError("invalid half-open row interval")
        if self.horizon is not None and stop > self.horizon:
            raise ValueError("region exceeds the declared horizon")
        self._meter.advance_calls += 1
        if start == stop:
            return []
        extent = self.horizon if self.horizon is not None else stop
        grid = max(self.resolution_bits, 2 * extent.bit_length())
        new_tick = _tick(cutoff, grid, self._meter)
        region = self._region(start, stop, grid)
        if new_tick <= region.tick:
            self._meter.unchanged_bands += 1
            return []
        self._meter.positive_bands += 1
        unit = 1 << region.grid
        survival = _Survival(unit - new_tick, unit - region.tick, self._meter)
        band = _Band(region.tick, new_tick - region.tick, region.grid)
        old, fresh = region.rows, []
        free = stop - start - len(old)
        cursor, prior = start, 0
        try:
            while free:
                skipped = _gap(free, survival, self._entropy, self.precision_limit)
                if skipped == free:
                    break
                address = cursor + skipped
                while prior < len(old) and old[prior] <= address:
                    address += 1
                    prior += 1
                    self._meter.old_ids_passed += 1
                self._marks.insert(address, _Handle(band))
                self._meter.proposals += 1
                fresh.append(address)
                cursor = address + 1
                free -= skipped + 1
        except GapFailure:
            self._failed = True
            raise
        region.rows = _merge(old, fresh)
        if fresh:
            self._meter.merged_ids_written += len(region.rows)
        region.tick = new_tick
        return fresh

    def _handle(self, row):
        if self._failed:
            raise RuntimeError("a paid precision exit requires dense completion")
        _, handle, _ = self._marks.neighbors(operator.index(row))
        if handle is None:
            raise KeyError(f"row {row} has not been proposed")
        return handle

    def mark(self, row):
        """A proven nearest-even binary64 view; refine cuts using interval()."""
        if self._frozen:
            raise RuntimeError("use the terminal checker for further observations")
        handle = self._handle(row)
        try:
            return handle.word(self._entropy, self.precision_limit)
        except GapFailure:
            self._failed = True
            raise

    def interval(self, row, bits):
        """Closed rational enclosure using at least bits conditional prefix bits."""
        if self._frozen:
            raise RuntimeError("use the terminal checker for further observations")
        handle = self._handle(row)
        try:
            return handle.interval(bits, self._entropy, self.precision_limit)
        except GapFailure:
            self._failed = True
            raise

    def receipt(self):
        """Paid local work. The physical bit reservoir and checker are separate."""
        result = asdict(self._meter)
        result.update(source=self._source, horizon=self.horizon,
                      precision_limit=self.precision_limit,
                      unused_reservoir_bits=self._entropy.available,
                      backing_bytes=0, requires_dense=self._failed)
        return result

    def complete(self, m):
        """Terminal checker-only fill of all addresses 0 through m-1.

        Previously bought marks keep their prefixes. Each remaining addressed
        row is uniform above its region's last attained tick. Untouched rows
        use the full interval. The returned sequence also supplies interval().
        """
        m = operator.index(m)
        if m < self._max_stop or (self.horizon is not None and m > self.horizon):
            raise ValueError("checker extent must cover registered rows and fit the horizon")
        if self._failed:
            raise RuntimeError("a failed partial band has no completed sparse observation")
        if self._complete is not None:
            if len(self._complete) != m:
                raise ValueError("the complete tape already has a fixed extent")
            return self._complete
        if self._frozen:
            raise RuntimeError("the terminal checker previously stopped during completion")
        self._frozen = True
        marks = [None] * m
        for row, handle in self._marks.items():
            marks[row] = handle.copy()
        full = _Band(0, 1, 0)
        for _, region in self._regions.items():
            span = (1 << region.grid) - region.tick
            residual = _Band(region.tick, span, region.grid)
            for row in range(region.start, region.stop):
                if marks[row] is None:
                    if span <= 0:
                        raise RuntimeError("an unexposed row survived a unit cutoff")
                    marks[row] = _Handle(residual)
        for row in range(m):
            if marks[row] is None:
                marks[row] = _Handle(full)
        entropy = self._entropy.checker(_Meter())
        self._complete = CompletedTape(marks, entropy, self.precision_limit)
        return self._complete

