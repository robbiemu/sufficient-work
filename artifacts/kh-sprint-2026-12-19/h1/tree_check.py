"""Recover prescribed dyadic column trees using only paid scalar signs.

Negatives are bit 1. The dense comparisons below are separate test assertions.
"""

from dataclasses import dataclass
from itertools import permutations, product
from random import Random

from hidden_check import Layer, dot


@dataclass
class Description:
    decoration: list
    left: "Description | None" = None
    right: "Description | None" = None

    def element(self, row, col):
        sign, index, opposite = self.decoration[row]
        if self.left is None:
            return sign
        half = len(self.decoration) // 2
        if col < half:
            return sign ^ self.left.element(index, col)
        return sign ^ opposite ^ self.right.element(index, col - half)


def offsets(width):
    return [0] + [1 << i for i in range(width.bit_length() - 1)]


def recover(n, read, levels):
    """Read a band of levels, then decode and propagate representative rows."""
    assert levels > 0 and n > 0 and n & (n - 1) == 0
    counts = []
    deferred = [(0, n, list(range(n)), None, "root")]
    root = None
    while deferred:
        band, deferred = deferred, []
        addresses = set()
        for start, width, reps, _, _ in band:
            for shift in range(min(levels, width.bit_length())):
                size = width >> shift
                for base in range(start, start + width, size):
                    addresses.update((row, base + z) for row in reps for z in offsets(size))
        seen = {q: read(*q) for q in sorted(addresses)}
        counts.append(len(seen))

        def expand(start, width, reps, depth):
            out = Description([])
            if width == 1:
                out.decoration.append((seen[reps[0], start] if n == 1 else 0, 0, 0))
                return out
            groups = {}
            half = width // 2
            for row in reps:
                anchor = seen[row, start]
                key = tuple(seen[row, start + j] ^ anchor for j in offsets(half)[1:])
                direction = seen[row, start + half] ^ anchor
                idx, choices = groups.setdefault(key, (len(groups), {}))
                assert direction not in choices
                choices[direction] = row
                out.decoration.append((anchor if width == n else 0, idx, direction))
            picked = [choices[0] for _, choices in groups.values()]
            assert len(picked) == half
            for base, side in ((start, "left"), (start + half, "right")):
                if depth == 1:
                    deferred.append((base, half, picked, out, side))
                else:
                    setattr(out, side, expand(base, half, picked, depth - 1))
            return out

        # Each non-root node is represented with its local row anchor removed.
        for start, width, reps, parent, side in band:
            node = expand(start, width, reps, levels)
            if parent is None:
                root = node
            else:
                setattr(parent, side, node)
    return root, counts


def random_tree(n, rng):
    if n == 1:
        return [[rng.randrange(2)]]
    h = n // 2
    a, b = random_tree(h, rng), random_tree(h, rng)
    result = []
    for i in range(h):
        for bit in (0, 1):
            sign = rng.randrange(2)
            result.append([t ^ sign for t in a[i]] + [t ^ sign ^ bit for t in b[i]])
    rng.shuffle(result)
    return result


def test(n, read, levels):
    desc, counts = recover(n, read, levels)
    heights = n.bit_length()
    assert len(counts) == (heights + levels - 1) // levels
    assert sum(counts) <= n * heights * ((1 << levels) - 1) * len(counts)
    assert all(desc.element(i, j) == read(i, j) for i in range(n) for j in range(n))
    return counts


def main():
    for order in permutations(range(4)):
        for bits in product(range(2), repeat=4):
            for cols in product(range(2), repeat=4):
                test(4, lambda i, j: bits[i] ^ dot(order[i], j) ^ cols[j], 1)
    print("6,144 order-four row decorations and column signs")
    rng = Random(20261219)
    widths = [1, 2, 4, 8, 16, 32, 64, 128, 256]
    for n in widths:
        m = random_tree(n, rng)
        for b in [1, 2, 3, 4]:
            test(n, lambda i, j: m[i][j], b)
    print("36 tree replays through order 256")

    # Identical two-batch reduced-fanout fixture as hidden_check.two_batches.
    n, h = 256, 32
    first = [(i, (17 * i + 5) % n) for i in range(128)]
    outer = Layer(4, h, first)
    seed = 1 + sum((k + 1) * outer.loc(*pair)[0] for k, pair in enumerate(first))
    second = [
        outer.lift((13 * i + seed) % h, (17 * i + seed) % h, b=(i + seed) % 4, d=i % 2)
        for i in range(16)
    ]
    inner = Layer(4, 4, [outer.loc(*addr)[1] for addr in second])
    for flags in range(4):

        def leaf(i, j):
            return dot(i, j) ^ ((flags >> j) & 1)

        def middle(i, j):
            return inner.entry(i, j, leaf)

        def read(i, j):
            return outer.entry(i, j, middle)

        for b in [1, 2, 3, 4]:
            counts = test(n, read, b)
            if flags == 0:
                print(f"hidden order 256, levels={b}, reads={sum(counts)} in {len(counts)} batches")
    print("all 16 hidden cases reconstruct 65,536 cells each")


if __name__ == "__main__":
    main()
