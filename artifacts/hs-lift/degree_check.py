"""Finite examples for independence, adaptive comparisons and the seed path."""
from collections import Counter
from itertools import combinations, product


def parity(k):
    return (-1)**k.bit_count()


def xor_all(values):
    code = 0
    for value in values:
        code ^= value
    return code


def width_eight():
    d = 8
    cube = range(1 << d)
    rows = {sum(1 << j for j in range(d) if parity(r & j) < 0) for r in range(d)}
    failure = rows | {255 ^ r for r in rows}

    def peaks(signs):
        return [abs(d - 2*(r ^ signs).bit_count()) for r in rows]

    success = set(cube) - failure
    assert len(failure) == 16 and all(max(peaks(v)) == 8 for v in failure)
    assert max(max(peaks(v)) for v in success) == 6
    for words in (failure, success):
        for mask in cube:
            if 1 <= mask.bit_count() <= 3:
                assert sum(parity(mask & x) for x in words) == 0
    assert sum(parity(15 & x) for x in failure) == 16
    assert sum(parity(15 & x) for x in success) == -16

    tags = [1 << j for j in range(7)] + [127]
    assert all(xor_all(c) for k in range(1, 7) for c in combinations(tags, k))
    masks = [sum(1 << j for j, tag in enumerate(tags) if parity(tag & z) < 0)
             for z in range(128)]
    assert len(set(masks)) == 128
    score = [sum(x**6 for x in peaks(s)) for s in cube]
    final = Counter()
    for hidden in cube:
        values = [score[m ^ hidden] for m in masks]
        assert sum(values) == 128 * 47104
        prefix = 0
        for bit in range(7):
            step = 2 << bit
            zero = sum(values[prefix::step])
            one = sum(values[prefix + (step >> 1)::step])
            if one < zero:
                prefix += step >> 1
        assert values[prefix] <= 47104
        final[max(peaks(masks[prefix] ^ hidden))] += 1
    assert final == {4: 128, 6: 128}
    print("masks, failures, peaks after sixth-power comparisons", len(cube),
          len(failure), dict(sorted(final.items())))


def tables():
    # Fix the other two blocks' endpoints. The varying word contributes
    # an affine function of their selectors. This attains 15 sign tables.
    signs = (-1, 1)
    contexts = list(product(signs, repeat=2))
    exact = Counter()
    boolean = Counter()
    for a, b, c, e, u, v in product(signs, repeat=6):
        table = tuple(a + b + (c+e)*y + (u+v)*z + y*z for y, z in contexts)
        exact[table] += 1
        boolean[tuple(q > 0 for q in table)] += 1
    assert len(exact) == 27 and len(boolean) == 15
    assert tuple(-y*z > 0 for y, z in contexts) not in boolean
    collisions = [sum(x*x for x in m.values()) for m in (exact, boolean)]
    assert collisions == [216, 360]
    print("exact and Boolean tables, matching pairs", len(exact), len(boolean), collisions)


def anchored():
    # W4 outer product, two public anchors. Flip one row in block 1.
    w = [[parity(i & j) for j in range(4)] for i in range(4)]
    for flips in (0, 1):
        public = []
        for a in range(4):
            for y in range(4):
                public.append([w[a][b]*w[y][j]*(-1)**(b == 1 and y < flips)
                               for b in range(4) for j in range(4)])
        for r, s in combinations(public, 2):
            assert not sum(x*y for x, y in zip(r, s))
        quartets = [sum(r[j]*r[4+j]*r[8]*r[12] for r in public) for j in range(4)]
        assert quartets == [16 - 8*flips]*4
        assert sum(quartets) == 16 * (4 - 2*flips)
    print("anchored sums before and after a private row flip", 4, 2)


if __name__ == "__main__":
    width_eight()
    tables()
    anchored()
