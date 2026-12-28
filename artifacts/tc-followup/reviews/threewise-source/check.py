"""Independent rational checks of the supplied spaces and collision law."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor, prod


edges = (12, 13, 14, 15, 23, 24, 25, 34, 35, 45)
a, b = F(1, 2), F(1, 128)
d = dict(zip(edges, range(2, 12)))
d.update({23: 1-b, 24: 1-3*b})
c = {e: a/d[e] for e in edges}
good = {12: 1, 13: -1, 23: 1}
bad = {12: 2, 13: -1, 14: -1, 23: 1, 24: 1}


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for j, u in basis.items():
            v = [x-v[j]*y for x, y in zip(v, u)]
        if any(v):
            j = next(i for i, x in enumerate(v) if x)
            basis[j] = [x/v[j] for x in v]
    return len(basis)


def pair(i, x=0, y=0, shift=0):
    return [v*(e == i)+shift*(e == 23) for v in (x, y) for e in edges]


def inc(e, i):
    return int(e//10 == i)-int(e % 10 == i)


def slot(e, top=0, bottom=0, extra=0):
    return [top*(j == e) for j in edges]+[
        bottom*inc(e, i)+extra*inc(14, i) for i in range(1, 6)]


def normal(row, cycle):
    u, v = dict(zip(edges, row)), dict(zip(edges, row[10:]))
    return sum(w*(u[e]-d[e]*v[e]) for e, w in cycle.items())


target = [pair(e, a, c[e]) for e in edges]+[
    [b*inc(e, i) for e in edges]+[0]*10 for i in range(1, 6)]
prices = (F(10875, 4096), F(776209638477371, 632321316000000))


def verify(slots, full=False):
    xs, ys = zip(*slots)
    assert rank(xs) == 14 and rank(ys) == 19+full
    assert full or all(normal(y, good) == 0 for y in ys)
    assert all(sum(x[10:]) == 0 and max(map(abs, x+y)) <= 1 for x, y in slots)
    losses = [0, 0]
    for i, row in enumerate(target):
        for j, t in enumerate(row):
            q = [x[i]*y[j] for x, y in slots]
            assert sum(q) == t
            # Each independent channel takes both adjacent values if fractional.
            assert sum(map(floor, q)) == floor(t) and sum(map(ceil, q)) == ceil(t)
            losses[j//10] += sum(abs(v)-v*v for v in q)
    assert tuple(losses) == prices


def success():
    base = [(slot(23, c[23], -1), pair(23, 1-b, 1))]
    for e in edges:
        if e != 23:
            base.append((slot(e, 1), pair(e, a, c[e])))
            if e != 45:
                base.append((slot(e, 0, 1), pair(e, b, shift=-good.get(e, 0))))
    core = base+[(slot(45, 0, 1), pair(45, b))]
    assert len(core) == 19
    verify(core)
    assert normal(pair(23, 1), good) != 0
    verify(core+[(slot(23), pair(23, 1))], full=True)
    # Unit private row. The two fractional weights sum to -1.
    verify(base+[(slot(45, 0, b, 1), pair(45, 1)),
                 (slot(45, extra=-1), pair(45, 1))])
    # Fractional private row. Its extra second-task unit needs a correction.
    verify(base+[(slot(45, 0, 1), pair(45, b, 1)),
                 (slot(45, 0, -1), pair(45, 0, 1))])
    print('independent support and loss, widths 19, 20, 20, 20', *prices)


def obstruction():
    # Exhaust both halves on the five supported labels, relaxing L_jj.
    assert all(128*d[e] == int(128*d[e]) for e in bad)
    coeff = [128*w for w in bad.values()]+[-int(128*d[e])*w for e, w in bad.items()]
    allowed = {q: set() for q in (0, -1, 1, 2)}
    for row in product((-1, 0, 1), repeat=10):
        q = -sum(x*y for x, y in zip(row, coeff))
        if q in allowed:
            allowed[q].add(row[-2:])
    assert allowed == {0: {(0, 0)}, -1: {(1, 0)}, 1: {(-1, 0)}, 2: {(1, -1)}}
    forced = []
    for e in edges:
        w = bad.get(e, 0)
        u, v = next(iter(allowed[w]))
        shifts = [u*(j == 23)+v*(j == 24) for j in edges]
        assert shifts[edges.index(e)] in (-1, 0)
        assert normal([x+y for x, y in zip(pair(e, b), shifts*2)], bad) == 0
        forced.append(v)
    residual = [sum(v*inc(e, i) for e, v in zip(edges, forced)) for i in range(1, 6)]
    assert residual == [-1, 1, 0, 0, 0]
    print('restricted ternary assignments', 3**10, 'forced residual', residual)


def collision():
    means = (a, a, a, a, b, b, b, b)
    moments = {j: 0 for n in range(4) for j in combinations(range(8), n)}
    losses = []
    for coupled in (True, False):
        loss = 0
        for bits in product((0, 1), repeat=8):
            u, v = bits[:2]
            mass, err = F(1, 4), 0
            for i in (2, 4, 6):
                p = means[i]
                both = p*p*(2*(u != v) if coupled else 1)
                x, y = bits[i:i+2]
                mass *= (1-2*p+both, p-both, both)[x+y]
                z = u*x+v*y
                err += (z-p)**2
                assert not coupled or not mass or z <= 1
            assert mass >= 0
            loss += mass*err
            if coupled:
                for j in moments:
                    if all(bits[i] for i in j):
                        moments[j] += mass
        losses.append(loss)
    assert all(w == prod(means[i] for i in j) for j, w in moments.items())
    assert losses[0] == a*(1-a)+2*b*(1-b)
    assert losses[1]-losses[0] == F(2049, 16384)
    print('moments through order three', len(moments), 'three-entry losses', *losses)


if __name__ == '__main__':
    assert __debug__ and rank(target) == 14
    assert all(normal(row, cycle) == 0 for row in target for cycle in (good, bad))
    success()
    obstruction()
    collision()
