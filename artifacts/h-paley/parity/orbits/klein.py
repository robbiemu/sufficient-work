"""Klein partners in a nonuniform unsigned four-row fiber.

Run with Python 3.11 or later. No imports outside the standard library.
"""
from itertools import combinations, permutations, product
from math import prod


P = tuple(range(5))
PERMS = tuple(permutations(P))
I = P
UNIT = tuple(tuple(int(i == j) for j in range(6)) for i in P)


def compose(p, q):
    return tuple(p[i] for i in q)


def partner(pair, j):
    a, b = pair
    c, d = [i for i in P if i not in (a, b, j)]
    t = list(I)
    t[a], t[b], t[c], t[d] = b, a, d, c
    return tuple(t)


PAIRS = tuple(combinations(range(3), 2))
KLEIN = {j: [partner(pair, j) for pair in PAIRS] for j in (3, 4)}
NEXT = {(p, j): [compose(t, p) for t in KLEIN[j]] for p in PERMS for j in (3, 4)}


def signs_and_diagonal(bits):
    t = [[0]*5 for _ in P]
    pairs = ((0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(2,3),(1,4),(2,4),(3,4))
    for (a, b), s in zip(pairs, (1,)*5 + bits):
        t[a][b], t[b][a] = s, -s
    d = tuple(-sum(prod(t[k][j] for k in P if k not in (i, j))
                   for j in P if j != i) for i in P)
    return t, d


def transport(t, p):
    """Source index i appears at target position p[i]."""
    f, b, d, x, y = map(p.index, P)
    m = t[f][b]*t[f][d]*t[b][d]
    r = [1 if i == f else m*t[f][i] for i in P]
    slots = tuple(prod(r)*r[i] for i in P)
    bits = tuple(m*r[i]*r[j]*t[i][j] for i, j in ((b,x),(d,x),(b,y),(d,y),(x,y)))
    return m, slots, bits


def require(condition):
    if not condition:
        raise ValueError('failed a necessary-condition check')


def cyclic_components(data, w):
    # All exact agreements remain after replacing each nonzero magnitude by 1.
    keep = {p for p, (_, s, _) in data.items()
            if all(w[p[i]] == s[i]*w[i] for i in P)}
    nb = {(p, j): keep.intersection(NEXT[p, j]) for p in keep for j in (3, 4)}
    require(all(len(v) <= 1 for v in nb.values()))
    while keep:
        group = [keep.pop()]
        closed = True
        for p in group:
            for j in (3, 4):
                if not nb[p, j]:
                    closed = False
                for q in nb[p, j]:
                    if q in keep:
                        keep.remove(q)
                        group.append(q)
        if closed:
            yield group


def check_cyclic(data, w):
    groups = list(cyclic_components(data, w))
    if not groups:
        return ()
    lengths = tuple(sorted(map(len, groups)))
    if lengths in ((6,), (6, 6)):
        frames = set()
        for g in groups:
            p = g[0]
            for pair in PAIRS:
                if all(compose(partner(pair, j), q) in g for j in (3, 4) for q in g):
                    source = tuple(sorted(p.index(i) for i in pair))
                    frames.add((pair, source))
                    break
            else:
                raise ValueError('six-cycle without a common swapped pair')
        require(len(frames) == 1)
    else:
        require(lengths in ((10,), (10, 10), (10, 10, 10)))
        for g in groups:
            bits, = {data[p][2] for p in g}
            t, d = signs_and_diagonal(bits)
            order = sorted(P, key=lambda i: -sum(t[i]))
            require(not any(d) and all(t[i][j] == 1 for i, j in combinations(order, 2)))
            require(all(w[i] == (-1)**k*w[0] for k, i in enumerate(order)))
            require(w[0] != 0)
    return lengths


def span(rows):
    basis = {}
    for row in rows:
        for j in range(6):
            if row[j] == 0:
                continue
            if j not in basis:
                basis[j] = row
                break
            v = basis[j]
            row = [v[j]*a - row[j]*b for a, b in zip(row, v)]
    return basis


def possible(rows):
    basis = span(rows)
    return (5 not in basis and
            all(len(span(rows + [UNIT[i] for i in P if i != j])) > len(basis)
                for j in (3, 4)))


def form_equations(data, d):
    equations = {}
    for p, (m, s, _) in data.items():
        equations[p] = [tuple(int(k == p[i])-s[i]*(int(k == i)+int(k == 5)*(m-1)*d[i])
                              for k in range(6)) for i in P]
    return equations


def check_critical(equations, d):
    if any(d[3:]):
        return 0
    source = tuple(i for i in P if d[i])
    require(len(source) == 2)
    rows = equations[partner(source, 3)]+equations[partner(source, 4)]
    total = 0
    for p in PERMS:
        target = tuple(sorted(p[i] for i in source))
        if target == source or max(target) >= 3:
            continue
        tests = rows+equations[p]
        for j in (3, 4):
            tests += equations[compose(partner(target, j), p)]
        require(not possible(tests))
        total += 1
    return total


def check_frames(equations, data, d):
    """Relations on W at both ends of a six-cycle edge."""
    n = 0
    for pair in PAIRS:
        a, b = [partner(pair, j) for j in (3, 4)]
        if any(data[p][0] != -1 for p in (a, b)):
            continue
        rows = equations[a]+equations[b]
        if not possible(rows):
            continue
        delta = 8 if any(d) else 0
        if pair == (0, 1):
            tests = [(1,1,0,0,0,-delta),(0,0,1,-1,0,0),(0,0,1,0,-1,0)]
        elif pair == (0, 2):
            tests = [(-1,0,1,0,0,-delta),(0,1,0,-1,0,0),(0,1,0,0,-1,0)]
        else:
            tests = [(0,0,0,1,1,0),(0,1,1 if delta else -1,0,0,-delta)]
        require(len(span(rows+tests)) == len(span(rows)))
        n += 1
    return n


def main():
    hist = {}
    tests = frames = 0
    for bits in product((1,-1), repeat=5):
        t, d = signs_and_diagonal(bits)
        data = {p: transport(t,p) for p in PERMS}
        equations = form_equations(data,d)
        frames += check_frames(equations, data, d)
        if any(d):
            require(sum(x != 0 for x in d) == 2)
            tests += check_critical(equations, d)
        else:
            for w in product((-1,0,1), repeat=5):
                if not any(w[:4]) or not any(w[:3]+w[-1:]):
                    continue
                lengths = check_cyclic(data,w)
                hist[lengths] = hist.get(lengths,0)+1
    print('Sign patterns and reduced moment vectors', sorted(hist.items()))
    print('Competing critical frames excluded', tests)
    print('Six-cycle local systems checked', frames)


if __name__ == '__main__':
    main()
