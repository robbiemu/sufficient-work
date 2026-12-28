"""Generate and validate two separating families with integer coordinates."""
from collections import namedtuple
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import isqrt


def field(d, total):
    """Classify d/total by two squarings, with no lookup from the encoder."""
    assert 0 < d <= total
    if 2*d == total:
        return 4
    q = (4*d-2*total)**2 - 2*total**2
    k = int(q*q <= 2*total**4) if q > 0 else 2 + int(q*q >= 2*total**4)
    return k if 2*d > total else 7-k


# Approximate geometric progression for searching only. The checker uses
# the resulting integers, never a logarithm or a rounded grid comparison.
HEAD = 1 << 48
STEP = 1 << 17


@cache
def length(t):
    if not t:
        return HEAD
    v = length(t//2)**2 // HEAD
    return v + (v//STEP if t%2 else 0)


def first(j):
    lo, hi = 0, 4*STEP
    while lo < hi:
        t = (lo+hi)//2
        if field(HEAD, length(t)) >= j:
            hi = t
        else:
            lo = t+1
    assert field(HEAD, length(lo)) == j
    return lo


EDGES = [first(j) for j in range(8)] + [48*STEP]
Tree = namedtuple('Tree', 'span count children')


def extend(prev, k, r):
    """Search for short consecutive groups of tick intervals with many leaves."""
    limit = EDGES[k+1]-EDGES[k]
    best = {}

    def keep(span, children):
        if span > limit:
            return
        n = sum(tree.count for j, tree in children)
        if n not in best or span < best[n].span:
            best[n] = Tree(span, n, children)

    # Reserve 2^r ticks for slack, so two endpoint subtrees split it evenly.
    for x in prev[k]:
        keep(x.span + (1 << (r-1)), ((k, x),))
    for i, j in combinations(range(k+1), 2):
        middle = tuple((h, prev[h][0]) for h in range(i+1, j))
        for x in prev[i]:
            for y in prev[j]:
                keep(x.span + EDGES[j]-EDGES[i+1] + y.span, ((i, x), *middle, (j, y)))
    out = []
    for n in sorted(best, reverse=True):
        if not out or best[n].span < out[-1].span:
            out.append(best[n])
    return out


def unpack(tree, lo, ticks):
    if not tree.children:
        norms = [0]
        for t in (*ticks, lo):
            coord = isqrt(length(t) - norms[-1])
            norms.append(norms[-1] + coord**2)
        yield tuple(norms[1:-1]), norms[-1]
    elif len(tree.children) == 1:
        yield from unpack(tree.children[0][1], lo, ticks+(ticks[-1],))
    else:
        i, x = tree.children[0]
        nxt = lo + x.span - EDGES[i+1]
        assert nxt >= ticks[-1]
        for j, child in tree.children:
            start = lo if i == j else nxt + EDGES[j]
            yield from unpack(child, start, ticks+(nxt,))


def families():
    prev = [[Tree(1, 1, ())] for k in range(8)]
    for r in range(1, 12):
        prev = [extend(prev, k, r) for k in range(8)]
        if r+1 in (6, 12):
            rows = [row for k, opts in enumerate(prev)
                    for row in unpack(opts[0], EDGES[k], (0,))]
            yield r+1, rows


def certify(layers, rows):
    words, next_norm = set(), {}
    digest = sha256()
    max_coord = 0
    for ds, total in rows:
        assert len(ds) == layers and ds[0] == 1 << 48
        coords = []
        for x, y in zip((0, *ds), (*ds, total)):
            coord = isqrt(y-x)
            assert coord**2 == y-x and coord < 1 << 52
            coords.append(coord)
        max_coord = max(max_coord, *coords)
        word = tuple(field(d, total) for d in ds)
        assert word not in words
        words.add(word)
        for i, d in enumerate(ds):
            assert next_norm.setdefault(word[:i], d) == d
        digest.update((' '.join(map(str, coords))+'\n').encode())
    assert len(words) == {6:596, 12:12297}[layers]
    print('clique', layers, len(words), 'internal nodes', len(next_norm),
          'max scalar', max_coord, 'maximum total bits', max(t.bit_length() for d, t in rows))
    print('integer witness digest', digest.hexdigest())


if __name__ == '__main__':
    assert __debug__
    for depth, rows in families():
        certify(depth, rows)
