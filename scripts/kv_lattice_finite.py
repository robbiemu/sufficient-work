"""Exact CPU reference for the 79-byte product-lattice value representation."""

from bisect import bisect_left
from math import gcd, isqrt, ldexp
from operator import index

import numpy as np


MAX_SHELL = 3018
RANK_BYTES = 77
KINDS = ("Leech",) * 5 + ("E8",)
WEIGHTS = (0, 8, 12, 16, 24)


def bf16_units(word):
    """Return an integer in units of 2**-133 for a finite BF16 bit pattern."""
    word = index(word)
    if not 0 <= word < 65536 or word & 0x7f80 == 0x7f80:
        raise ValueError("expected a finite BF16 word")
    exponent, fraction = divmod(word & 0x7fff, 128)
    value = (128 + fraction) << (exponent - 1) if exponent else fraction
    return -value if word & 0x8000 else value


def scale_code(squared_units):
    if squared_units == 0:
        return 0
    octave = (squared_units.bit_length() - 1) // 2
    mantissa = isqrt(squared_units << 14) >> octave
    if not (0 <= octave <= 264 and 128 <= mantissa <= 255):
        raise ValueError("row norm exceeds the BF16 scale range")
    return 1 + 128 * octave + mantissa - 128


def scale_fields(code):
    if not 1 <= code <= 265 * 128:
        raise ValueError("invalid nonzero scale")
    octave, fraction = divmod(code - 1, 128)
    return 128 + fraction, octave - 140


def convolve(left, right, limit):
    """Multiply nonnegative integer polynomials up to the specified degree."""
    # Pack into base 256**width with enough digits to preclude every carry.
    largest = min(len(left), len(right)) * max(left) * max(right)
    width = max(1, (largest.bit_length() + 7) // 8)

    def pack(values):
        return int.from_bytes(b"".join(x.to_bytes(width, "little") for x in values), "little")

    mask = (1 << (8 * width * (limit + 1))) - 1
    product = (pack(left) * pack(right) & mask).to_bytes(width * (limit + 1), "little")
    return [int.from_bytes(product[i:i + width], "little") for i in range(0, len(product), width)]


def golay_words():
    polynomial = sum(1 << i for i in (11, 9, 7, 6, 5, 1, 0))
    words = [0]
    for bit in range(12):
        words += [word ^ (polynomial << bit) for word in words]
    words = sorted(word | ((word.bit_count() & 1) << 23) for word in words)
    by_weight = {w: [word for word in words if word.bit_count() == w] for w in WEIGHTS}
    assert [len(group) for group in by_weight.values()] == [1, 759, 2576, 759, 1]
    return words, by_weight


GOLAY, GOLAY_BY_WEIGHT = golay_words()
GOLAY_BITS = [tuple((word >> i) & 1 for i in range(24)) for word in GOLAY]
GOLAY_BYTES = (np.array(GOLAY)[None, :] >> np.array([0, 8, 16])[:, None]) & 255
BYTE_BITS = ((np.arange(256)[:, None] >> np.arange(8)) & 1).astype(bool)


def coordinate_cost(name, t):
    if name == "square":
        return t * t
    if name == "shift":
        return t * (t + 1)
    if name == "odd":
        return t * (2 * t + 1)
    if name == "half":
        return t * (t + 1) // 2
    raise ValueError(name)


def components(kind):
    """Each component fixes the coordinate residues using one binary word."""
    if kind == "E8":
        return [(0, [0], ("square",) * 8), (1, [0], ("half",) * 8)]
    return ([(0, GOLAY_BY_WEIGHT[w], ("square",) * (24 - w) + ("shift",) * w) for w in WEIGHTS]
            + [(1, GOLAY, ("odd",) * 24)])


def energy(kind, shell, odd, digits):
    if kind == "E8":
        return shell - 1 if odd else 2 * shell
    return 2 * shell - 3 if odd else shell - digits.count("shift") // 4


def candidate_coordinate(target, denominator, residue):
    """Closest residue + 4t and least-cost alternative that switches t parity."""
    t = (2 * (target - denominator * residue) + 4 * denominator) // (8 * denominator)
    value = residue + 4 * t
    residual = target - denominator * value
    step = 4 if residual > 0 else -4
    extra = (4 * denominator) ** 2 - 8 * denominator * abs(residual)
    return value, t & 1, residual * residual, extra, step


def best_golay_mask(options, parity):
    """Evaluate all 4,096 cosets using three independent eight-coordinate lookups."""
    pairs = np.asarray(options, dtype=np.int64).reshape(3, 8, 2, 5)
    # Each distinct byte specifies the individual entries for eight coordinates.
    chosen = np.where(BYTE_BITS[None, :, :, None], pairs[:, None, :, 1, 1:4], pairs[:, None, :, 0, 1:4])
    chunks = np.arange(3)[:, None]
    parities = chosen[:, :, :, 0].sum(axis=2)[chunks, GOLAY_BYTES].sum(axis=0) & 1
    costs = chosen[:, :, :, 1].sum(axis=2)[chunks, GOLAY_BYTES].sum(axis=0)
    penalties = chosen[:, :, :, 2].min(axis=2)[chunks, GOLAY_BYTES].min(axis=0)
    return GOLAY_BITS[int(np.argmin(costs + (parities != parity) * penalties))]


def nearest_block(target, denominator, kind, *, exhaustive=False):
    """Input and result are in quarter lattice units. All comparisons are integer."""
    if kind == "Leech":
        # Invert the paired isometry to get the classical coordinates y_i/sqrt(8).
        target = [z for a, b in zip(target[::2], target[1::2]) for z in (a + b, a - b)]
        denominator *= 2
        masks = GOLAY_BITS
    else:
        masks = [(0,) * 8]
    common = gcd(denominator, *target)
    denominator //= common
    target = [x // common for x in target]
    best_cost, best = None, None
    for odd in (0, 1):
        base = odd if kind == "Leech" else 2 * odd
        parity = odd if kind == "Leech" else 0
        options = [(candidate_coordinate(t, denominator, base),
                    candidate_coordinate(t, denominator, base + 2)) for t in target]
        # Each squared residual is <=4*d^2 and the parity penalty is <=16*d^2.
        # 112*d^2 fits signed int64 in this range. Use Python integers outside it.
        shortlist = masks
        if kind == "Leech" and not exhaustive and denominator <= 2**25:
            shortlist = [best_golay_mask(options, parity)]
        for mask in shortlist:
            choices = [pair[bit] for pair, bit in zip(options, mask)]
            flip = (sum(c[1] for c in choices) & 1) != parity
            cost = sum(c[2] for c in choices)
            if flip:
                index = min(range(len(choices)), key=lambda i: choices[i][3])
                cost += choices[index][3]
            if best_cost is None or cost < best_cost:
                best_cost, best = cost, [c[0] for c in choices]
                if flip:
                    best[index] += choices[index][4]
    if kind == "Leech":
        return [z for a, b in zip(best[::2], best[1::2]) for z in (a + b, a - b)]
    return best


def from_coordinates(kind, odd, word, integers):
    if kind == "E8":
        return [4 * t + 2 * odd for t in integers]
    bits = [(word >> i) & 1 for i in range(24)]
    if odd:
        y = [(1 - 2 * bit) * (1 + 4 * t) for t, bit in zip(integers, bits)]
    else:
        # The even components put the unshifted coordinates first.
        y = [0] * 24
        for i, t in zip(sorted(range(24), key=bits.__getitem__), integers):
            y[i] = 2 * bits[i] + 4 * t
    return [z for a, b in zip(y[::2], y[1::2]) for z in (a + b, a - b)]


def to_coordinates(kind, point):
    if kind == "E8":
        odd = (point[0] % 4) // 2
        return odd, 0, [(x - 2 * odd) // 4 for x in point]
    y = [z // 2 for a, b in zip(point[::2], point[1::2]) for z in (a + b, a - b)]
    odd = y[0] & 1
    bits = [(x - odd) % 4 // 2 for x in y]
    word = sum(bit << i for i, bit in enumerate(bits))
    if odd:
        integers = [((1 - 2 * bit) * x - 1) // 4 for x, bit in zip(y, bits)]
    else:
        integers = [(y[i] - 2 * bits[i]) // 4 for i in sorted(range(24), key=bits.__getitem__)]
    return odd, word, integers


class ShellIndex:
    """Enumerate the product ball via six block shells and coordinate suffix counts."""

    def __init__(self, limit=MAX_SHELL):
        self.limit = limit
        self.tables = {(): [1]}
        # Across the four coordinate cost functions this range contains every t
        # whose energy is at most 2*limit (including both signs of the half shift).
        span = isqrt(4 * limit) + 2
        self.choices = {}
        for name in ("square", "shift", "odd", "half"):
            entries = sorted((coordinate_cost(name, t), t) for t in range(-span, span + 1))
            self.choices[name] = [(cost, t) for cost, t in entries if cost <= 2 * limit]
        self.components = {name: components(name) for name in ("Leech", "E8")}
        self.shells = {name: [sum(len(words) * count for _, words, _, _, count in self.groups(name, k))
                              for k in range(limit + 1)] for name in self.components}
        self.suffix = [[1] * (limit + 1)]
        for kind in reversed(KINDS):
            self.suffix.insert(0, convolve(self.shells[kind], self.suffix[0], limit))

    def counts(self, digits):
        if digits in self.tables:
            return self.tables[digits]
        # E8 integer shells and odd Leech shells use energies up to 2*limit.
        limit = 2 * self.limit if digits[0] in ("square", "odd") and len(set(digits)) == 1 else self.limit
        result = [0] * (limit + 1)
        previous = self.counts(digits[1:])
        for cost, _ in self.choices[digits[0]]:
            if cost > limit:
                break
            width = min(len(previous), limit + 1 - cost)
            for i in range(width):
                result[cost + i] += previous[i]
        self.tables[digits] = result
        return result

    def count(self, digits, remaining, parity):
        table = self.counts(digits)
        if not 0 <= remaining < len(table):
            return 0
        if "shift" in digits or "half" in digits:
            # t -> -t-1 preserves energy in such a coordinate and flips parity.
            return table[remaining] // 2
        return table[remaining] if remaining % 2 == parity else 0

    def groups(self, kind, shell):
        for odd, words, digits in self.components[kind]:
            k = energy(kind, shell, odd, digits)
            parity = int(kind == "Leech" and odd)
            yield odd, words, digits, k, self.count(digits, k, parity)

    def shell_point(self, kind, shell, *, rank=None, point=None):
        """Traverse the same ordered residue/coordinate choices in either direction."""
        encoding = point is not None
        if encoding:
            selected, word, values = to_coordinates(kind, point)
            rank = 0
        for odd, words, digits, k, count in self.groups(kind, shell):
            group_size = len(words) * count
            if encoding:
                word_index = bisect_left(words, word)
                if odd == selected and word_index < len(words) and words[word_index] == word:
                    rank += word_index * count
                    break
                rank += group_size
            elif rank < group_size:
                word_index, rank = divmod(rank, count)
                word, values = words[word_index], []
                break
            else:
                rank -= group_size
        else:
            raise ValueError("point or index outside block shell")
        parity = int(kind == "Leech" and odd)
        for i, digit in enumerate(digits):
            for cost, t in self.choices[digit]:
                if cost > k:
                    break
                tail = self.count(digits[i + 1:], k - cost, parity ^ (t & 1))
                if encoding and t == values[i] and tail:
                    break
                if not encoding and rank < tail:
                    values.append(t)
                    break
                rank += tail if encoding else -tail
            else:
                raise ValueError("invalid coordinate rank")
            if cost > k:
                raise ValueError("coordinate exceeds shell")
            k -= cost
            parity ^= t & 1
        if k or parity:
            raise ValueError("unfinished shell")
        if encoding:
            if point != from_coordinates(kind, odd, word, values):
                raise ValueError("point outside lattice")
            return rank
        return from_coordinates(kind, odd, word, values)

    def product_rank(self, points):
        k, rank = self.limit, 0
        for i, (kind, point) in enumerate(zip(KINDS, points, strict=True)):
            shell, remainder = divmod(sum(x * x for x in point), 32)
            if remainder or shell > k:
                raise ValueError("point outside product ball")
            suffix = self.suffix[i + 1]
            rank += sum(self.shells[kind][j] * suffix[k - j] for j in range(shell))
            rank += self.shell_point(kind, shell, point=point) * suffix[k - shell]
            k -= shell
        return rank

    def product_point(self, rank):
        if not 0 <= rank < self.suffix[0][self.limit]:
            raise ValueError("index outside product ball")
        k, points = self.limit, []
        for i, kind in enumerate(KINDS):
            suffix = self.suffix[i + 1]
            for shell in range(k + 1):
                size = self.shells[kind][shell] * suffix[k - shell]
                if rank < size:
                    block_rank, rank = divmod(rank, suffix[k - shell])
                    points.append(self.shell_point(kind, shell, rank=block_rank))
                    k -= shell
                    break
                rank -= size
        return points

    def encode(self, words):
        if len(words) != 128:
            raise ValueError("expected a 128-coordinate BF16 row")
        units = [bf16_units(word) for word in words]
        code = scale_code(sum(x * x for x in units))
        if not code:
            return bytes(2 + RANK_BYTES)
        mantissa, exponent = scale_fields(code)
        # 4*v/h = (4*2**(-133)*2**13)/(111*mantissa*2**exponent) * units
        shift = -118 - exponent
        numerator = 1 << max(0, shift)
        denominator = (111 * mantissa) << max(0, -shift)
        target = [numerator * x for x in units]
        points = [nearest_block(target[i:i + 24], denominator, "Leech") for i in range(0, 120, 24)]
        points.append(nearest_block(target[120:], denominator, "E8"))
        return code.to_bytes(2, "little") + self.product_rank(points).to_bytes(RANK_BYTES, "little")

    def decode(self, payload):
        if len(payload) != 2 + RANK_BYTES:
            raise ValueError("expected a 79-byte row")
        code = int.from_bytes(payload[:2], "little")
        rank = int.from_bytes(payload[2:], "little")
        if not code:
            if rank:
                raise ValueError("noncanonical zero")
            return [0.] * 128
        mantissa, exponent = scale_fields(code)
        return [ldexp(float(111 * mantissa * x), exponent - 15)
                for block in self.product_point(rank) for x in block]
