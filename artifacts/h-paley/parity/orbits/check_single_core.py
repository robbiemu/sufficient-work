"""Necessary masks for a minimum-three unsigned graph inside one PGL orbit."""
from itertools import permutations, product
from math import prod

from orbit_check import KLEIN, POINTS, tournament

PERMS = list(permutations(POINTS))
INDEX = {p: i for i, p in enumerate(PERMS)}
IDENTITY = tuple(POINTS)


def compose(p, g):
    return tuple(p[i] for i in g)


def cycle(*labels):
    p = list(POINTS)
    for i, j in zip(labels, labels[1:] + labels[:1]):
        p[i] = j
    return tuple(p)


def options(p, j):
    """Images sharing the target triple obtained by omitting target index j."""
    t = cycle(3, 4) if j == 3 else IDENTITY
    klein = [compose(t, compose(h, t)) for h in KLEIN]
    anchors = [i for i in POINTS if i != j]

    def coset(v):
        return sum(1 << INDEX[compose(h, compose(v, p))] for h in klein)

    first = coset(IDENTITY)
    pairs = []
    for i in anchors:
        a, b, c = [u for u in anchors if u != i]
        for turn in (cycle(a, b, c), cycle(a, c, b)):
            second = coset(compose(cycle(i, j), turn))
            pairs.append((p.index(i), first | second))
    a, b, c = anchors[:3]
    special = first | coset(cycle(a, b, c)) | coset(cycle(a, c, b))
    return pairs, special


OPTIONS = {(p, j): options(p, j) for p in PERMS for j in (3, 4)}


def accepted(signs, moments):
    a = tournament(*signs)
    diag = [-sum(prod(a[k][j] for k in POINTS if k not in (i, j))
                 for j in POINTS if j != i) for i in POINTS]
    masks = {}
    outputs = {}
    for n, p in enumerate(PERMS):
        f, b, d, c, z = map(p.index, POINTS)
        m = a[f][b] * a[f][d] * a[b][d]
        r = [1 if i == f else m*a[f][i] for i in POINTS]
        s = prod(r)
        if any(moments[p[i]] != r[i]*s*(moments[i] + (m-1)*diag[i]) for i in POINTS):
            continue
        outputs[n] = []
        for j, u in ((3, z), (4, c)):
            pair = (m*r[b]*r[u]*a[b][u], m*r[d]*r[u]*a[d][u])
            masks[j, pair] = masks.get((j, pair), 0) | (1 << n)
            outputs[n].append((j, pair))
    return masks, outputs


def survivors(masks, outputs, special):
    allowed = {}
    for n, ends in outputs.items():
        p = PERMS[n]
        allowed[n] = []
        for j, pair in ends:
            generic, equianharmonic = OPTIONS[p, j]
            if p.index(j) in special:
                choices = [equianharmonic] if pair == (-1, 1) else []
            else:
                choices = [group for i, group in generic if i not in special]
            allowed[n].append([x & masks[j, pair] for x in choices])

    mask = sum(1 << n for n in outputs)
    while mask & 1:
        keep = sum(1 << n for n, ends in allowed.items() if mask & (1 << n)
                   and all(any((x & mask).bit_count() >= 3 for x in choices)
                           for choices in ends))
        if keep == mask:
            break
        mask = keep
    return mask


def check():
    for magnitude in (1, 4):
        total = remaining = 0
        for signs in product((1, -1), repeat=5):
            for key in product((magnitude, -magnitude), repeat=5):
                masks, outputs = accepted(signs, key)
                for bits in (0, 1, 2, 4):
                    special = {i for i in range(3) if bits >> i & 1}
                    total += 1
                    mask = survivors(masks, outputs, special)
                    if mask & 1:
                        remaining += 1
                        if remaining < 4:
                            print("open", magnitude, signs, key, special, mask)
        print("magnitude, cases, possible", magnitude, total, remaining)


if __name__ == "__main__":
    check()
