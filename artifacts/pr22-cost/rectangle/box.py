"""All budgets at which the provided additive loss intervals force one reply.

An input is indexed by tile, alternative, task, then endpoint (low, high).
Use integer loss ticks. For the measured (center, radius) cells use enclose.
This module does not load the exact losses, any budgets or worker receipts.
"""
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from struct import Struct

UNDECIDED = object()
HEADER = Struct(">3sHHI")


class Limit(Exception):
    """No conclusion, even about feasibility, when index construction stops."""


def enclose(cells):
    """Convert the study's nonnegative centers and error radii to intervals."""
    def bounds(center, radius):
        if min(center, radius) < 0:
            raise ValueError("negative center or radius")
        return max(0, center - radius), center + radius

    return [[tuple(bounds(*cell) for cell in option) for option in pair] for pair in cells]


def validate(box):
    for pair in box:
        if len(pair) != 2 or any(len(o) != 2 for o in pair):
            raise ValueError("two options and two losses required")
        for option in pair:
            for lo, hi in option:
                if type(lo) is not int or type(hi) is not int or not 0 <= lo <= hi:
                    raise ValueError("bad integer interval")


def corner(box, mask, adverse=False):
    """A favorable corner or the adverse price corner with every cost low."""
    table = []
    for i, pair in enumerate(box):
        row = []
        for j, (price, cost) in enumerate(pair):
            mine = j == ((mask >> i) & 1)
            row.append((price[mine if adverse else not mine], cost[not adverse and not mine]))
        table.append(row)
    return table


@dataclass(frozen=True)
class Index:
    bits: int
    floor: int
    # A zero right endpoint denotes an infinite ray. Empty intervals are absent.
    spans: tuple

    def ask(self, budget):
        if type(budget) is not int or budget < 0:
            raise ValueError("nonnegative integer ceiling required")
        if budget < self.floor:
            return None
        i = bisect_right(self.spans, budget, key=lambda t: t[0])
        if i:
            _, stop, mask = self.spans[i-1]
            if not stop or budget < stop:
                return mask
        return UNDECIDED

    def pack(self):
        """One in-memory record. Caller associates a record with its projection."""
        mask_bytes = (self.bits + 7) // 8
        largest = max((max(a, b) for a, b, _ in self.spans), default=self.floor)
        width = max(1, (largest.bit_length() + 7) // 8)
        data = bytearray(HEADER.pack(b"CI1", self.bits, width, len(self.spans)))
        data.extend(self.floor.to_bytes(width, "big"))
        for start, stop, mask in self.spans:
            data.extend(start.to_bytes(width, "big"))
            data.extend(stop.to_bytes(width, "big"))
            data.extend(mask.to_bytes(mask_bytes, "little"))
        return bytes(data) + sha256(data).digest()

    @classmethod
    def unpack(cls, record):
        body = record[:-32]
        if len(body) < HEADER.size or sha256(body).digest() != record[-32:]:
            raise ValueError("damaged index")
        magic, bits, width, count = HEADER.unpack_from(body)
        mask_bytes = (bits + 7) // 8
        size = HEADER.size + width + count * (2 * width + mask_bytes)
        if magic != b"CI1" or not width or size != len(body):
            raise ValueError("index header or length")
        offset = HEADER.size

        def take(n, order="big"):
            nonlocal offset
            offset += n
            return int.from_bytes(body[offset-n:offset], order)

        floor = take(width)
        spans = []
        for _ in range(count):
            a, b, m = take(width), take(width), take(mask_bytes, "little")
            if a < floor or (b and a >= b) or m >= 1 << bits:
                raise ValueError("invalid reply interval")
            if spans and (not spans[-1][1] or spans[-1][1] > a):
                raise ValueError("overlapping replies")
            spans.append((a, b, m))
        return cls(bits, floor, tuple(spans))


def certify(box, *, work=50_000_000, points=1_000_000, poll=None, order_only=False, stats=None):
    """Return the compact index, possible winners in nominal order, and counts.

    Use the lower corner as a fixed reference order. Ties on cost there are
    broken by the packed key. The comparisons themselves use exact maxima
    over the box. Keep the original tile positions at every prefix.
    A relative sweep only needs the order, so it can skip the absolute index.
    """
    validate(box)
    n = len(box)
    if stats is None:
        stats = Counter()
    elif type(stats) is not Counter or stats:
        raise ValueError("use a fresh counter")
    delta = []
    for i, pair in enumerate(box):
        row = []
        for j, ((_, p), (_, c)) in enumerate(pair):
            (q, _), (d, _) = pair[1-j]
            row.append((c - d, ((p - q) << n) + ((2*j - 1) << i)))
        delta.append(row)

    def worst(x, m):
        # Maximum cost and key differences x - m. A common choice cancels.
        diff, cost, key = x ^ m, 0, 0
        # A prefix visit that fails the reference-key test never calls
        # worst. All other calls, including adjacency, count once.
        if order_only and stats["visits"] - stats["comparisons"] + stats["differences"] >= work:
            raise Limit("pair visits")
        stats["differences"] += 1
        if poll is not None and stats["differences"] % 1024 == 0:
            poll()
        if stats["terms"] + diff.bit_count() > work:
            stats["blocked_terms"] = diff.bit_count()
            raise Limit("difference terms")
        stats["terms"] += diff.bit_count()
        while diff:
            bit = diff & -diff
            c, k = delta[bit.bit_length()-1][bool(bit & x)]
            cost += c
            key += k
            diff -= bit
        return cost, key

    states = [(0, 0, 0)]
    if points < 1:
        raise Limit("points")
    for i, pair in enumerate(box):
        if poll is not None:
            poll()
        if stats["extensions"] + 2 * len(states) > work or 4 * len(states) > points:
            stats["blocked_batch"] = 2 * len(states)
            raise Limit("prefix expansion")
        stats["extensions"] += 2 * len(states)
        stats["largest_batch"] = max(stats["largest_batch"], 2 * len(states))
        # At this reference realization a uniform dominator must occur
        # earlier and have smaller key. Earlier survivors suffice by transitivity.
        batch = sorted((c + b, k + (a << n) + (j << i), m + (j << i))
                       for c, k, m in states
                       for j, ((a, _), (b, _)) in enumerate(pair))
        states, minima = [], []
        for candidate in batch:
            _, key, mask = candidate
            h = len(states) - 1
            while h >= 0 and minima[h] < key:
                _, other, rival = states[h]
                h -= 1
                if stats["visits"] >= work:
                    raise Limit("candidate visits")
                stats["visits"] += 1
                if poll is not None and stats["visits"] % 4096 == 0:
                    poll()
                if other >= key:
                    continue
                stats["comparisons"] += 1
                c, k = worst(rival, mask)
                if c <= 0 and k < 0:
                    break
            else:
                states.append(candidate)
                minima.append(min(key, minima[-1]) if minima else key)
        del batch

    rows = []
    for j, (cost, _, m) in enumerate(states):
        if poll is not None and j % 256 == 0:
            poll()
        upper = sum(pair[m >> i & 1][1][1] for i, pair in enumerate(box))
        rows.append((cost, upper, m))
    del states
    stats["possible"] = len(rows)
    for (_, u, a), (l, _, b) in zip(rows, rows[1:]):
        if worst(a, b)[0] >= 0 or worst(b, a)[1] >= 0:
            stats["conflicts"] += 1
        if u > l:
            stats["overlaps"] += 1
    if order_only:
        stats["pairs"] = stats["visits"] - stats["comparisons"] + stats["differences"]
        return None, rows, stats
    spans = []
    for i, (_, start, m) in enumerate(rows):
        if not stats["conflicts"]:
            stop = rows[i+1][0] if i+1 < len(rows) else None
        else:
            # Rival with the lowest possible cost whose key can beat m.
            stop = next((lo for lo, _, y in rows if y != m and worst(m, y)[1] > 0), None)
        if stop is None or start < stop:
            spans.append((start, stop or 0, m))
    spans.sort()
    return Index(n, rows[0][0], tuple(spans)), rows, stats
