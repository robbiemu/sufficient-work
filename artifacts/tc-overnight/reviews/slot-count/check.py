"""Independent integer and rational checks. With --compare also test routing_count.py."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from sys import argv


def independent(rows):
    """Check independence using integer row operations."""
    pivots = {}
    for v in rows:
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = v
                break
            w = pivots[i]
            v = tuple(w[i] * a - v[i] * b for a, b in zip(v, w))
        else:
            return False
    return True


def census(lib):
    slots = range(6)
    x = (0, 1, 5, 29, 149, 907)
    big = [s for n in range(3, 7) for s in combinations(slots, n) if s[0] < 3 <= s[-1]]

    def relations(s):
        # Null vectors of the two rows 1 and x restricted to s.
        a, b, *rest = s
        for c in rest:
            v = [0] * 6
            v[a], v[b], v[c] = x[b] - x[c], x[c] - x[a], x[a] - x[b]
            assert sum(v) == dot(v, x) == 0
            yield tuple(v)

    basis = {s: tuple(relations(s)) for s in big}

    def robust(group, target):
        # Require independence outside target even after one extra deletion.
        outside = set(slots).difference(target)
        rows = [v for s in group if s != target for v in basis[s]]
        if not outside:
            return not rows
        for j in outside:
            keep = sorted(outside - {j})
            if not independent(tuple(v[c] for c in keep) for v in rows):
                return False
        return True

    def compare(group, count, spare):
        if lib is None:
            return
        answer = lib.screen((iter(s) for s in group), 2)
        assert (answer['count'], answer['spare']) == (count, spare)
        if not spare:
            used = answer['used']
            assert set(used) <= set(group)
            excess = len(set().union(*used)) - sum(len(t) - 2 for t in used)
            assert excess == answer['excess'] < 2 + int(count)

    bins = [0, 0, 0]
    small = [0, 0]
    for n in (1, 2, 3):
        for group in combinations(big, n):
            slack = min((len(set().union(*part)) - sum(len(s) - 2 for s in part)
                         for j in range(2, n + 1) for part in combinations(group, j)),
                        default=3)
            count, spare = slack >= 2, slack >= 3
            assert count == independent(v for s in group for v in basis[s])
            assert spare == all(robust(group, t) for t in group)
            compare(group, count, spare)
            bins[count + spare] += 1
            if spare:
                for t in product(range(3), range(3, 6)):
                    ok = all(len(set(t).intersection(s)) < 2 for s in group)
                    assert robust(group, t) == ok
                    compare(group + (t,), True, ok)
                    small[int(ok)] += 1
    print('Six slots, independent rank check, failed / tight / spare', *bins)
    print('One additional small row, tight / spare', *small)


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def normal(cols):
    a, b, c = cols
    cross = (det(b, c), det(c, a), det(a, b))
    for x in cross:
        if x:
            return tuple(F(y, x) for y in cross)
    return None


def shared_type(cols, overlap):
    # Classify ordered common columns up to a single GL(2) map.
    a, b, _ = cols
    if overlap == 1:
        return any(a)
    if det(a, b):
        return 'basis'
    for x, y in zip(a, b):
        if x or y:
            return (F(y, x) if x else 'first zero')
    raise AssertionError('The local matrix cannot have rank two')


def two_classes(lib):
    pool = ((0, 0), (1, 0), (0, 1), (1, 1), (1, -1))
    reps = {normal(c): c for c in product(pool, repeat=3) if normal(c)}
    totals = [0, 0]
    for overlap, right in ((1, (0, 2, 4)), (2, (0, 1, 4))):
        for a, b in product(reps.values(), repeat=2):
            pair_ok = shared_type(a, overlap) == shared_type(b, overlap)
            for small in ((), ((0, 3),)):
                ok = pair_ok and (not small or bool(det(a[0], a[2])))
                totals[int(ok)] += 1
                if lib is None:
                    continue
                local = [((0, 1, 3), a), (right, b)]
                words = lib.realize(5, 2, ((iter(s), map(iter, zip(*z))) for s, z in local),
                                    (iter(t) for t in small))
                assert (words is not None) == ok
                if ok:
                    v = tuple(zip(*words))
                    for s, z in local:
                        assert normal([v[j] for j in s]) == normal(z)
                    if small:
                        assert det(v[0], v[3])
    print('Two-class ordered overlap test, local types / rejected / fitted', len(reps), *totals)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def obstruction(lib):
    group = ((0, 1, 2), (0, 1, 3), (0, 2, 3))
    e, f, g, z = (1, 0), (0, 1), (-1, -1), (0, 0)
    cols = (e, f, g)
    assert normal(cols) == (1, 1, 1)
    assert all(det(a, b) for a, b in combinations(cols, 2))
    k = [tuple(int(j in s) for j in range(4)) for s in group]
    assert all(dot(a, b) == 2 + (a == b) for a in k for b in k)
    radius = F(2, 5)
    assert 2 * radius + radius**2 / 2 == F(22, 25) < 1
    lower = radius**2 / 6
    assert lower == F(2, 75)
    # Set the first two private words to zero and the last two to e and f.
    losses = [F(0), F(0)]
    for s, u in zip(group, ((g, z), (z, g), (f, g))):
        for j, target in zip(s, cols):
            task = int(j >= 2)
            predicted = u[j - 2] if task else z
            w = F(1, 3 * sum((c >= 2) == task for c in s))
            losses[task] += w * sum((x - y)**2 for x, y in zip(predicted, target))
    assert losses == [1, 0]
    if lib is not None:
        for size in (2, 3):
            for part in combinations(group, size):
                out = lib.realize(4, 2, [(s, tuple(zip(*cols))) for s in part], [])
                assert (out is None) == (size == 3)
    print('Three classes, sum of losses at least', lower, 'feasible losses', *losses)


def endpoint():
    # Orthogonal graph charts with nonunit column lengths.
    p, s = (1, 0, 1, 0), (0, 1, 0, 2)
    q, t = (-1, 0, 1, 0), (0, -2, 0, 1)
    u = tuple(x + y for x, y in zip(p, s))
    v = tuple(5 * x - 2 * y for x, y in zip(p, s))
    assert all(dot(a, b) == 0 for a, b in combinations((u, v, q, t), 2))
    bcols = [v] + [tuple(x + y for x, y in zip(u, w)) for w in (q, t)]
    assert independent([u, *bcols])
    d = (F(1, 6), F(1, 3), F(1, 2))
    spectrum = [w * dot(c, c) for w, c in zip(d, (v, q, t))]
    assert spectrum == [F(35, 3), F(2, 3), F(5, 2)]
    zb, wb = ((5, 1, 1), (-2, 1, 1)), ((0, 1, 0), (0, 0, 1))
    cross = [tuple(dot([x * y for x, y in zip(z, d)], w) for w in wb) for z in zb]
    assert cross[0] == cross[1] == (F(1, 3), F(1, 2))
    print('Priority rank one, projected secondary spectrum', *spectrum)


def prices():
    # The cycle parameter is tan(theta). An internal repeated top value is allowed.
    for a in (F(0), F(2, 7), F(3, 4), F(1)):
        first, second = 3 * a**2 / (1 + a**2), 3 * (1 - a)**2 / (1 + a**2)
        assert first <= F(3, 2)
        assert (1 - 2 * first / 3)**2 + (1 - second / 3)**2 == 1
        if a == 1:
            assert (first, second) == (F(3, 2), 0)
            continue
        price = a / (1 - a**2)
        top, bottom = 1 / (1 - a), a / (1 + a)
        assert top + bottom == 1 + 2 * price and top * bottom == price
        assert top > bottom and 4 > bottom
        assert top == 1 + price + price * a and top * a == price * (1 + a)
        assert first + price * second == 3 * bottom
        if a == F(3, 4):
            assert (price, top) == (F(12, 7), 4)
    print('Cycle including endpoints and an internal positive double eigenvalue passed')
    # Prescribe eigenvectors (x,1) on either side of the tight crossing.
    for x in (F(1, 10), F(0), F(-1, 10)):
        price = (1 + x - x*x) / (3 + 8*x - 3*x*x)
        a, b, c = 2 + price, 1 - 3 * price, 1 + 9 * price
        top = b*x + c
        assert a*x + b == top*x and 100 > top > a + c - top
        first = (1 + (1 - x)**2) / (1 + x*x)
        second = (1 + 3*x)**2 / (1 + x*x)
        assert first + price * second == a + c - top
        if x == 0:
            assert (price, first, second) == (F(1, 3), 2, 1)
        else:
            assert x * (F(1, 3) - price) > 0 and x * (second - 1) > 0
        print('Tight support, price / common coordinate / losses', price, x, first, second)


if __name__ == '__main__':
    impl = None
    if argv[1:] == ['--compare']:
        spec = spec_from_file_location('subject', 'artifacts/tc-overnight/shared/theory/routing_count.py')
        impl = module_from_spec(spec)
        spec.loader.exec_module(impl)
    elif argv[1:]:
        raise SystemExit('Use no flags or --compare')
    census(impl)
    two_classes(impl)
    obstruction(impl)
    endpoint()
    prices()
