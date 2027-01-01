"""Classify signed families of minimum degree two at all five projections.
Exhaust candidate partition systems through ten rows (one row per hyperedge).
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import gcd

# A part partitions rows by equality of one cross-ratio. Blocks and parts
# are tuples. Blocks are ordered by their least row. The first contains 0.
def shapes(n, low=2):
    if n == 0:
        yield ()
    for k in range(low, n+1):
        for tail in shapes(n-k, k):
            yield (k, *tail)


def partitions(rows, sizes):
    if not rows:
        yield ()
        return
    a, *others = rows
    for k in sorted(set(sizes)):
        rest = list(sizes)
        rest.remove(k)
        for ns in combinations(others, k-1):
            left = [j for j in others if j not in ns]
            for tail in partitions(left, rest):
                yield ((a, *ns), *tail)


def stabilizer(p):
    for order in permutations(p):
        if list(map(len, order)) != list(map(len, p)):
            continue
        for images in product(*(permutations(block) for block in order)):
            yield {i: j for a, b in zip(p, images) for i, j in zip(a, b)}


def relabel(p, h):
    return tuple(sorted(tuple(sorted(h[i] for i in block)) for block in p))


# All relations have integer coefficients on an odd-order group.
# Taking integer linear combinations and cancelling factors of 2 is valid.
def clean(v):
    g = gcd(*v)
    if g and g % 2 == 0:
        v = [x // (g & -g) for x in v]
    return v


def echelon(rows):
    basis = []
    for j in range(len(rows[0])):
        while True:
            possible = [(abs(row[j]), i) for i, row in enumerate(rows) if row[j]]
            if not possible:
                break
            _, h = min(possible)
            pivot = rows[h]
            for i, row in enumerate(rows):
                if i != h and row[j]:
                    a = row[j] // pivot[j]
                    rows[i] = clean([x-a*y for x, y in zip(row, pivot)])
            if all(i == h or row[j] == 0 for i, row in enumerate(rows)):
                rows.pop(h)
                basis.append((j, pivot))
                break
    return basis


def forced(basis, v):
    for j, p in basis:
        if v[j]:
            g = gcd(p[j], v[j])
            a, b = v[j] // g, p[j] // g
            if abs(b) & (abs(b)-1):
                return False
            v = clean([b*x-a*y for x, y in zip(v, p)])
    return not any(v)


# In order infinity,0,1,x,y, the following quadruples have coordinates
# x, y, u=y/x, v=(y-1)/(x-1), w=v/u. Use the coordinates and their
# differences from 1, each divided by its value on row zero.
QUADS = ((0,1,2,3), (0,1,2,4), (0,1,3,4), (0,2,3,4), (1,2,3,4))
FORMS = ((1,-1,1,0,0, 0,0,0,0,0),   # x u = y
         (0,0,0,-1,0, -1,1,0,0,0),  # (x-1) v = y-1
         (0,0,1,-1,1, 0,0,0,0,0),   # u w = v
         (1,0,0,0,0, -1,0,1,-1,0),  # x (u-1) = (x-1)(v-1)
         (0,1,0,0,0, 0,0,0,-1,1))   # y (w-1) = v-1


NINE = (
    ((0,1),(2,3),(4,5),(6,7,8)),
    ((0,2),(1,4,6),(3,7),(5,8)),
    ((0,3,8),(1,7),(2,4),(5,6)),
    ((0,7),(1,3,5),(2,6),(4,8)),
    ((0,4),(1,8),(2,5,7),(3,6))
)


def test(parts, n):
    cols = [(g, block) for g, p in enumerate(parts*2) for block in p[1:]]
    def change(g, i, j):
        return [(int(i in b) - int(j in b)) if g == k else 0 for k, b in cols]
    basis = echelon([[f[k]*int(i in b) for k, b in cols]
                     for f in FORMS for i in range(1,n)])
    for k, p in enumerate(parts*2):
        for a, b in combinations(p, 2):
            if forced(basis, change(k, a[0], b[0])):
                return 'coincident'

    def multiple(g, i, j, r):
        return forced(basis, [r*a for a in change(g, i, j)])

    def small_subgroup(k,r):
        return (len(parts[k]) == 5 and
                all(multiple(g,b[0],0,r) for b in parts[k][1:] for g in (k,k+5)))

    for r,needed in ((3,1),(5,1),(7,1),(9,3)):
        if sum(small_subgroup(k,r) for k in range(5)) >= needed:
            return 'subgroup '+str(r)
    if n == 9:
        # Identify the row partition pattern up to arbitrary reorderings
        # of rows and the five positions. Match the first part to any part.
        a = NINE[0]
        for p in parts:
            for order in permutations(p):
                if list(map(len,order)) != list(map(len,a)):
                    continue
                for images in product(*(permutations(e) for e in order)):
                    h = {i:j for x,y in zip(a,images) for i,j in zip(x,y)}
                    if {relabel(r,h) for r in NINE} == set(parts):
                        return 'nine'
        return 'unknown'
    if n != 10:
        return 'unknown'

    # A common-sign obstruction. Let t = y(row 1) / y(row 0).
    # Find the four powers for x and x-1 from the proof.
    if 1 not in parts[1][0]:
        t = change(1,1,0)
        tests = ((0,2,-4), (5,2,-2), (0,4,-1), (5,4,-3))
        if all(forced(basis,[a-r*b for a,b in zip(change(g,i,0),t)])
               for g,i,r in tests):
            return 'nonsquare'

    def same_orbit(t, i, j):
        # Vary the point m, fixing all four other marks. A change of
        # coordinate, or of coordinate minus 1, is a ratio D_s / D_r.
        anchors = QUADS[t]
        m, = set(range(5)) - set(anchors)
        differences = {}
        for k, (a,b,c,d) in enumerate(QUADS):
            if k == t:
                continue
            def partner(edges):
                target, = (x for e in edges if m in e for x in e if x != m)
                return target
            r = partner(((c,b),(d,a)))
            for g, num in ((k, ((d,b),(c,a))), (k+5, ((a,b),(c,d)))):
                s = partner(num)
                values = change(g, i, j)
                differences[s,r] = values
                differences[r,s] = [-x for x in values]
        for a,b,c in permutations(anchors, 3):
            if (a,b) not in differences and (a,c) in differences and (c,b) in differences:
                differences[a,b] = [x+y for x,y in zip(differences[a,c],differences[c,b])]
        assert len(differences) == 12
        for (a,b), (c,d) in combinations(differences, 2):
            if len({a,b,c,d}) != 4:
                continue
            # D_a D_d = D_b D_c gives an involution on all four anchors.
            v = [x-y for x,y in zip(differences[a,b],differences[c,d])]
            if forced(basis, v):
                return True
        return False

    for t,p in enumerate(parts):
        for block in p:
            if len(block) != 2 or not same_orbit(t, *block):
                return 'unknown'
    return 'one orbit'


def census(n):
    # Each test is a balanced +,-,0 weighting of rows, up to global sign.
    weights = [(x,y) for x in range(1<<n) for y in range(x)
               if not x&y and x.bit_count() == y.bit_count()]

    @cache
    def block_tests(block):
        zero = small = 0
        m = sum(1<<i for i in block)
        for i,(x,y) in enumerate(weights):
            k = abs((x&m).bit_count() - (y&m).bit_count())
            if k == 0:
                zero |= 1<<i
            elif k <= 2:
                small |= 1<<i
        return zero, small

    @cache
    def tests(p):
        a,b,c = -1,0,0
        for block in p:
            u,v = block_tests(block)
            a,b,c = a&u, (a&v)|(b&u), (b&v)|(c&u)
        # All blocks zero, or exactly two nonzero of magnitude 1 or 2.
        return a,c

    def triple(p,q,r):
        a,A = tests(p)
        b,B = tests(q)
        c,C = tests(r)
        return not (a&b&C or a&B&c or A&b&c)

    sizes = sorted((s for s in shapes(n) if len(s) >= 3 and max(s) <= n//2),
                   key=lambda s:(len(s),s[::-1]))
    lists = [list(partitions(range(n),s)) for s in sizes]
    used = {p:sum(1<<(n*i+j) for b in p for i,j in combinations(b,2))
            for group in lists for p in group}
    counts = Counter()
    for i, first in enumerate(lists):
        p = first[0]
        for j in range(i,len(lists)):
            candidates = {q for q in lists[j] if not used[p]&used[q]}
            while candidates:
                q = min(candidates)
                candidates -= {relabel(q,h) for h in stabilizer(p)}
                counts['pairs'] += 1
                mask = used[p] | used[q]
                others = [x for group in lists[j:] for x in group
                          if not used[x]&mask and triple(p,q,x)]
                adjacency = []
                for a,x in enumerate(others):
                    nb = {b for b,y in enumerate(others[:a]) if not used[x]&used[y]
                          and triple(p,x,y) and triple(q,x,y)}
                    adjacency.append(nb)
                    for b in nb:
                        for c in nb & adjacency[b]:
                            y,z = others[b],others[c]
                            if triple(x,y,z):
                                counts['systems'] += 1
                                counts[test((p,q,x,y,z),n)] += 1
    return counts


if __name__ == '__main__':
    for size in range(6,11):
        result = census(size)
        print(size,dict(result))
        assert not result['unknown']
