"""Finite decision trees, independent completion ranges and signed-digit recovery."""

from functools import lru_cache
from itertools import product


def multiply(table, x):
    return tuple(sum(a * b for a, b in zip(row, x)) for row in table)


def masks(support):
    return list(product(*[(-1, 1) if active else (0,) for active in support]))


def two_by_two():
    # Enumerate all order-two sign Hadamards, including negations.
    rows = list(product((-1, 1), repeat=2))
    tables = [(r, s) for r, s in product(rows, repeat=2) if sum(a*b for a, b in zip(r, s)) == 0]
    assert len(tables) == 8
    positions = tuple(product(range(2), repeat=2))

    def restrict(ids, i, j, sign):
        return tuple(a for a in ids if tables[a][i][j] == sign)

    all_ids = tuple(range(len(tables)))
    cells = {all_ids}
    for i, j in positions:
        cells.update({restrict(ids, i, j, z) for ids in cells for z in (-1, 1)} - {()})
    assert len(cells) == 41

    def children(ids):
        for i, j in positions:
            left, right = (restrict(ids, i, j, z) for z in (-1, 1))
            if left and right:
                yield left, right

    seen = 0
    for support in product((0, 1), repeat=2):
        options = masks(support)

        @lru_cache(None)
        def outputs(ids, u):
            return frozenset(multiply(tables[a], u) for a in ids)

        @lru_cache(None)
        def depth(ids):
            if any(len(outputs(ids, u)) == 1 for u in options):
                return 0
            return 1 + min(max(depth(left), depth(right)) for left, right in children(ids))

        assert depth(all_ids) == (2 if any(support) else 0)
        for ids in cells:
            assert all(max(depth(left), depth(right)) >= depth(ids) - 1
                       for left, right in children(ids))

        # Two independent blocks, row a=0 of the outer Walsh.
        for (ids, u), (other, v) in product(product(cells, options), repeat=2):
            x, z = outputs(ids, u), outputs(other, v)
            total = 0
            for i in range(2):
                p, q = [a[i] for a in x], [a[i] for a in z]
                values = [r + s for r in p for s in q]
                width = max(values) - min(values)
                assert width == max(p) - min(p) + max(q) - min(q)
                total += width
            assert total >= 2 * ((depth(ids) > 0) + (depth(other) > 0))
            seen += 1
    assert seen == 42025
    print(len(cells), "possible transcripts,", seen, "two-block tests")


def trajectories(value, steps):
    if not steps:
        yield ()
        return
    for u in ((-1, 1) if value % 2 else (0,)):
        for tail in trajectories((value - u) // 2, steps - 1):
            yield (u,) + tail


def recover(t, limit):
    steps = (2*t*limit).bit_length()
    mod = 1 << steps
    cases = [(x, digits) for x in range(-limit if t == 2 else 0, limit+1)
             for digits in trajectories(x, steps)]
    count = 0
    for row in product((-1, 1), repeat=t):
        for path in product(cases, repeat=t):
            vector, signs = zip(*path)
            z = sum((1 << i) * multiply([row], u)[0] for i, u in enumerate(zip(*signs)))
            decoded = (z + t*limit) % mod - t*limit
            assert decoded == multiply([row], vector)[0]
            count += 1
    assert count == {2: 9604, 4: 20736}[t]
    print(t, "columns,", steps, "steps,", count, "row histories")


if __name__ == "__main__":
    two_by_two()
    recover(2, 4)
    recover(4, 1)
    assert 4 % 8 == (-4) % 8 and 4 % 16 != (-4) % 16
    assert sum(-(1 << i) for i in range(4)) == -15
