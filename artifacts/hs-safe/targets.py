"""Exact scalar-probe games for all 768 labelled sign Hadamards of order four."""

from functools import cache
from itertools import product


def all_tables():
    for rows in product(range(16), repeat=4):
        if all((r ^ other).bit_count() == 2
               for i, r in enumerate(rows) for other in rows[:i]):
            yield rows


TABLES = list(all_tables())
assert len(TABLES) == 768
FULL = (1 << len(TABLES)) - 1


def cells():
    for row, col in product(range(4), repeat=2):
        yield sum(1 << i for i, a in enumerate(TABLES) if a[row] & (1 << col))


READS = list(cells())


def constant_events(mask, signed, parity):
    # Precompute the table sets for every possible scalar answer.
    for negative in range(mask + 1 if signed else 1):
        if negative & ~mask:
            continue
        answers = []
        for row in range(4):
            events = {}
            for i, a in enumerate(TABLES):
                count = ((a[row] ^ negative) & mask).bit_count()
                value = count % 2 if parity else mask.bit_count() - 2 * count
                events[value] = events.get(value, 0) | (1 << i)
            answers.append(tuple(events.values()))
        yield answers


def depths(mask, *, signed=False, parity=False):
    answers = list(constant_events(mask, signed, parity))
    # Use the table containing the lowest set bit as a reference.
    agrees = [[[next(s for s in vals if s & (1 << i)) for vals in vectors]
               for vectors in answers] for i in range(len(TABLES))]

    # Permuting the four rows or negating a row preserves how many
    # answers are fixed for each possible word, and maps probes to probes.
    # Sort the observed partial rows and choose the smaller sign convention.
    @cache
    def profiles(state):
        live = FULL
        for row, (known, pattern) in enumerate(state):
            for col in range(4):
                if known & (1 << col):
                    minus = READS[4 * row + col]
                    live &= minus if pattern & (1 << col) else ~minus
        if not live:
            return None
        candidates = agrees[(live & -live).bit_length() - 1]
        fixed = max(sum(live & s == live for s in v) for v in candidates)
        if fixed == 4:
            return (0, 0, 0, 0)
        result = [0] * fixed + [17] * (4 - fixed)
        for row, (known, pattern) in enumerate(state):
            if row and state[row] == state[row-1]:
                continue
            rest = state[:row] + state[row+1:]
            for col in range(4):
                bit = 1 << col
                if known & bit:
                    continue
                minus = live & READS[4 * row + col]
                if not minus or live == minus:
                    continue
                children = []
                for sign in (0, bit):
                    key, raw = known | bit, pattern | sign
                    child = rest + ((key, min(raw, raw ^ key)),)
                    children.append(profiles(tuple(sorted(child))))
                for j in range(fixed, 4):
                    result[j] = min(result[j], 1 + max(v[j] for v in children))
        assert max(result) <= 16
        return tuple(result)

    out = profiles(((0, 0),)*4)
    profiles.cache_clear()
    return out

if __name__ == "__main__":
    for active, unsigned, choice, bits in [
        (3, (2, 4, 6, 7), (2, 4, 6, 6), (2, 4, 6, 6)),
        (15, (4, 6, 8, 9), (4, 4, 4, 4), (4, 4, 4, 4)),
    ]:
        got = (depths(active), depths(active, signed=True), depths(active, parity=True))
        assert got == (unsigned, choice, bits)
        print("active", active.bit_count(), "fixed, signed, parity", got)
