"""Fourteen-gradient approval rule for a fixed 64-ID Kendall comparison.

Run score(i) only when the full key is purchased. Higher is better. Use
smaller ID first on ties. Keys are finite Python floats, integers or Fractions.
The caller supplies the completed proxy order and a fixed query.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import isfinite
from random import SystemRandom
from typing import Callable, Sequence

Key = int | Fraction | float
Draw = Callable[[int], int]
IDS = tuple(range(64))
WEIGHTS = tuple(513**i * 500**(31-i) for i in range(31, -1, -1))


@dataclass(frozen=True)
class Result:
    order: tuple[int, ...]
    approved: bool
    sample: tuple[int, ...]
    sampled_inversions: int
    full_rows: int


def suffix_sums(weights, k):
    """Entry [i][j] is the total mass of j-subsets of positions i and later."""
    if not 0 <= k <= len(weights) or any(type(w) is not int or w<=0 for w in weights):
        raise ValueError("invalid sample size or integer weights")
    table = [[1]+[0]*k for _ in range(len(weights)+1)]
    for i in range(len(weights)-1, -1, -1):
        row = table[i+1]
        for j in range(1, k+1):
            table[i][j] = row[j]+weights[i]*row[j-1]
    return tuple(tuple(row) for row in table)


def unrank(weights, table, k, ticket):
    """Each subset owns exactly the product of its weights in tickets."""
    if type(ticket) is not int or not 0 <= ticket < table[0][k]:
        raise ValueError("ticket outside sample mass")
    chosen = []
    for i,w in enumerate(weights):
        if k==0:
            break
        take = w*table[i+1][k-1]
        if ticket < take:
            chosen.append(i)
            ticket //= w
            k -= 1
        else:
            ticket -= take
    if k:
        raise ValueError("inconsistent suffix sums")
    return tuple(chosen)


TABLE = suffix_sums(WEIGHTS, 7)
MASS = TABLE[0][7]


def decide(proxy: Sequence[int], score: Callable[[int], Key],
           randbelow: Draw | None = None) -> Result:
    """Approve the given order or return the full order after paid fallback.

    The probability guarantee requires fresh independent uniform draws made
    after both orders are fixed. Supply randbelow for controlled replay only.
    """
    order = tuple(proxy)
    if any(type(i) is not int for i in order) or tuple(sorted(order)) != IDS:
        raise ValueError("proxy must be a permutation of the integers 0 to 63")
    draw = SystemRandom().randrange if randbelow is None else randbelow
    left = unrank(WEIGHTS, TABLE, 7, draw(MASS))
    right = unrank(WEIGHTS, TABLE, 7, draw(MASS))
    sample = tuple(order[i] for i in left) + tuple(order[63-i] for i in reversed(right))

    def key(i):
        value = score(i)
        if type(value) is float and isfinite(value):
            value = Fraction.from_float(value)
        elif type(value) not in (int, Fraction):
            raise ValueError("full scores must be finite int, Fraction or float keys")
        return -value, i

    paid = {i: key(i) for i in sample}
    inversions = sum(paid[i]>paid[j] for t,i in enumerate(sample) for j in sample[t+1:])
    if inversions==0:
        return Result(order, True, sample, 0, len(paid))
    for i in order:
        if i not in paid:
            paid[i] = key(i)
    return Result(tuple(sorted(order,key=paid.__getitem__)),False,sample,inversions,len(paid))
