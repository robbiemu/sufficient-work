"""Exact alternatives to the 79-byte format’s shell rank traversal."""

from bisect import bisect_left, bisect_right
from functools import lru_cache

from kv_lattice_finite import KINDS, ShellIndex, from_coordinates, to_coordinates


class OrderedShellIndex(ShellIndex):
    """Dispatch coordinate choices within the reference residue and shell order."""

    def shell_point(self, kind, shell, *, rank=None, point=None):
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
        for i in range(len(digits)):
            t, cost, rank = self.coordinate(digits[i:], k, parity, rank, values[i] if encoding else None)
            if not encoding:
                values.append(t)
            k -= cost
            parity ^= t & 1
        if k or parity:
            raise ValueError("unfinished shell")
        result = from_coordinates(kind, odd, word, values)
        if encoding and point != result:
            raise ValueError("point outside lattice")
        return rank if encoding else result


class DirectShellIndex(OrderedShellIndex):
    """Load the conditional suffix count table once per coordinate."""

    def coordinate(self, digits, energy, parity, rank, target):
        suffix = digits[1:]
        table = self.counts(suffix)
        half = "shift" in suffix or "half" in suffix
        for cost, t in self.choices[digits[0]]:
            left = energy - cost
            if left < 0:
                break
            if left >= len(table):
                continue
            if half:
                count = table[left] // 2
            elif left % 2 == (parity ^ (t & 1)):
                count = table[left]
            else:
                continue
            if not count:
                continue
            if target is None:
                if rank < count:
                    return t, cost, rank
                rank -= count
            elif t == target:
                return t, cost, rank
            else:
                rank += count
        raise ValueError("invalid coordinate or rank")


class CheckpointShellIndex(OrderedShellIndex):
    """Preserve the reference rank order while skipping groups of empty or earlier ranks."""

    def __init__(self, *, stride=32, product_cache=2048, coordinate_cache=8192):
        super().__init__()
        if stride < 1:
            raise ValueError("the shell checkpoint stride must be positive")
        self.stride = stride
        self.product_checkpoints = lru_cache(maxsize=product_cache)(self._product_checkpoints)
        self.coordinate_checkpoints = lru_cache(maxsize=coordinate_cache)(self._coordinate_checkpoints)

    def _product_checkpoints(self, block, remaining):
        shells = self.shells[KINDS[block]]
        suffix = self.suffix[block + 1]
        total = 0
        checkpoints = [0]
        for start in range(0, remaining + 1, self.stride):
            stop = min(start + self.stride, remaining + 1)
            total += sum(shells[j] * suffix[remaining - j] for j in range(start, stop))
            checkpoints.append(total)
        return tuple(checkpoints)

    def _coordinate_checkpoints(self, digits, energy, parity):
        choices = self.choices[digits[0]]
        total = 0
        right = []
        integers = []
        costs = []
        offsets = {}
        for cost, t in choices:
            if cost > energy:
                break
            count = self.count(digits[1:], energy - cost, parity ^ (t & 1))
            if count:
                offsets[t] = (total, cost)
                total += count
                right.append(total)
                integers.append(t)
                costs.append(cost)
        return tuple(right), tuple(integers), tuple(costs), offsets

    def coordinate(self, digits, energy, parity, rank, target):
        right, integers, costs, offsets = self.coordinate_checkpoints(digits, energy, parity)
        if target is not None:
            if target not in offsets:
                raise ValueError("invalid coordinate")
            offset, cost = offsets[target]
            return target, cost, rank + offset
        index = bisect_right(right, rank)
        if index >= len(right):
            raise ValueError("invalid coordinate rank")
        return integers[index], costs[index], rank - (right[index - 1] if index else 0)

    def product_rank(self, points):
        remaining, rank = self.limit, 0
        for block, (kind, point) in enumerate(zip(KINDS, points, strict=True)):
            shell, remainder = divmod(sum(x * x for x in point), 32)
            if remainder or shell > remaining:
                raise ValueError("point outside product ball")
            prefix = self.product_checkpoints(block, remaining)
            index = shell // self.stride
            shells, suffix = self.shells[kind], self.suffix[block + 1]
            rank += prefix[index]
            rank += sum(shells[j] * suffix[remaining - j] for j in range(index * self.stride, shell))
            rank += self.shell_point(kind, shell, point=point) * suffix[remaining - shell]
            remaining -= shell
        return rank

    def product_point(self, rank):
        if not 0 <= rank < self.suffix[0][self.limit]:
            raise ValueError("index outside product ball")
        remaining, points = self.limit, []
        for block, kind in enumerate(KINDS):
            prefix = self.product_checkpoints(block, remaining)
            index = bisect_right(prefix, rank) - 1
            rank -= prefix[index]
            start = index * self.stride
            shells, suffix = self.shells[kind], self.suffix[block + 1]
            for shell in range(start, min(start + self.stride, remaining + 1)):
                size = shells[shell] * suffix[remaining - shell]
                if rank < size:
                    block_rank, rank = divmod(rank, suffix[remaining - shell])
                    points.append(self.shell_point(kind, shell, rank=block_rank))
                    remaining -= shell
                    break
                rank -= size
            else:
                raise ArithmeticError("rank did not land in its shell checkpoint")
        return points
