"""python3 -B artifacts/hs-heavy/nonlinear.py

Exact checks for polynomial.md, classes.md and a finite split in sampler.md.
Only the small fixtures construct physical products. Dense selected rows
serve as independent test data and as the scalar fixture for the split.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from random import Random


def bound(r, a, sizes, runs):
    # In units of mu times squared length. p(0) is reconstructed from
    # p(m/r) using the same weights as interpolation on the integer m.
    p = [Q(u, sum(runs)) for u in runs]
    weights = [prod(Q(y, y-x) for y in sizes if y != x) for x in sizes]
    for j in range(len(sizes)):
        assert sum(w*x**j for w, x in zip(weights, sizes)) == (j == 0)
    c = sum(w*w/u for w, u in zip(weights, p))
    energy = Q(a*a, r)
    kernel = 1 - sum(u*energy/x for u, x in zip(p, sizes))
    # Bound p(0)^2 by c times the weighted mean of p(m/r)^2, then
    # bound the nonzero modes' norm coefficients by energy/min(sizes).
    return c, kernel, energy/(c*kernel + energy/min(sizes))


def large():
    r, t = 2**44, 2**11
    d, a, width = isqrt(isqrt(r))//128, 2*isqrt(r), r//t
    sizes = [a*(1+1024*i*i) for i in range(d+1)]
    assert d == 16 and sizes[-1] <= r//2
    # ceil(width/(32*i**(5/2))) without floating point.
    runs = [1+isqrt((width**2-1)//(1024*i**5)) for i in range(1, d+1)]
    for i, u in enumerate(runs, 1):
        assert (u-1)**2*1024*i**5 < width**2 <= u*u*1024*i**5
    runs.insert(0, width-sum(runs))
    c, kernel, gap = bound(r, a, sizes, runs)
    assert 10*runs[0] >= 9*width and c < Q(1047, 1000)
    assert kernel > Q(999999, 10**6) and gap > Q(3821, 1000)
    print("aggregated n=2^88 t=2048 degree<=16 quotient>3.821 kernel fraction>0.999999")


def times(x, y):
    return [a*b for a, b in zip(x, y)]


def chi(i, j):
    return 1 - 2*((i & j).bit_count() % 2)


def table(n, seed):
    rng = Random(seed)

    def axis():
        return [(i, rng.choice((-1, 1))) for i in rng.sample(range(n), n)]

    rows, cols = axis(), axis()

    def multiply(x, transpose=False):
        left, right = (cols, rows) if transpose else (rows, cols)
        v = [0]*n
        for (j, s), b in zip(right, x):
            v[j] = s*b
        k = 1
        while k < n:
            for start in range(0, n, 2*k):
                for j in range(start, start+k):
                    v[j], v[j+k] = v[j]+v[j+k], v[j]-v[j+k]
            k *= 2
        return [s*v[i] for i, s in left]

    return rows, cols, multiply


def tests(table_data, parts):
    rows, cols, multiply = table_data
    n = len(rows)

    def action(x, transpose=False):
        out = [0]*n if transpose else []
        it = iter(x)
        for indices, diagonal in parts:
            if transpose:
                v = [0]*n
                for i in indices:
                    v[i] = next(it)
                u = multiply(v, True)
                out = [b+d*a for b, d, a in zip(out, diagonal, u)]
            else:
                v = multiply(times(diagonal, x))
                out.extend(v[i] for i in indices)
        return out

    raw = [[rows[i][1]*chi(rows[i][0], j)*s*d for (j, s), d in zip(cols, diag)]
           for indices, diag in parts for i in indices]
    return action, raw


def learn(action, n, h):
    # Only physical products enter the search, including the anchor query.
    anchor = action([1]+[0]*(h-1), True)

    def counts(bits):
        first = action(times(anchor, bits))
        assert max(map(abs, first)) <= n
        raw = times(anchor, action(first, True))
        assert all(x % h == 0 for x in raw)
        return [x//h for x in raw]

    lo, hi = [0]*n, [n]*n
    rank = [(v+1)//2 for v in counts([1]*n)]
    for _ in range((n-1).bit_length()):
        mid = [(l+u)//2 for l, u in zip(lo, hi)]
        left = counts([lo[i] <= i < mid[i] for i in range(n)])
        for i, k in enumerate(left):
            if rank[i] <= k:
                hi[i] = mid[i]
            else:
                lo[i] = mid[i]
                rank[i] -= k
    assert rank == [1]*n
    return anchor, lo


def energy(action, raw, z):
    direct = [sum(times(row, z)) for row in raw]
    assert action(z) == direct
    return Q(sum(b*b for b in direct), len(z))


def checked_labels(action, raw):
    n, h = len(raw[0]), len(raw)
    anchor, labels = learn(action, n, h)
    assert anchor == raw[0]
    groups = defaultdict(list)
    for j, col in enumerate(zip(*raw)):
        groups[tuple(x*anchor[j] for x in col)].append(j)
    for sites in groups.values():
        assert all(labels[j] == sites[(len(sites)-1)//2] for j in sites)
    z = [s if j <= labels[j] else -s for j, s in enumerate(anchor)]
    odd = sum(len(sites) % 2 for sites in groups.values())
    assert all(abs(x) == 1 for x in z)
    assert energy(action, raw, z) == Q(odd*h, n)
    return anchor, labels


def balance(panels):
    # Pair sites locally, then propagate cancellations along each component.
    n = len(panels[0][0])
    links = [[] for _ in range(n)]
    for signs, labels in panels:
        waiting = {}
        for j, label in enumerate(labels):
            if label in waiting:
                k = waiting.pop(label)
                factor = -signs[j]*signs[k]
                links[j].append((k, factor))
                links[k].append((j, factor))
            else:
                waiting[label] = j
    z, load = [0]*n, Counter()
    reversals = 0
    for j in [k for k in range(n) if len(links[k]) < 2] + list(range(n)):
        if z[j]:
            continue
        component = [j]
        z[j] = 1
        delta = Counter()
        for k in component:
            for l, factor in links[k]:
                if not z[l]:
                    z[l] = factor*z[k]
                    component.append(l)
            for i, (signs, labels) in enumerate(panels):
                delta[i, labels[k]] += signs[k]*z[k]
        if sum(load[v]*x for v, x in delta.items()) > 0:
            reversals += 1
            for k in component:
                z[k] *= -1
            load.subtract(delta)
        else:
            load.update(delta)
    assert all(abs(x) == 1 for x in z) and max(map(abs, load.values())) <= 2
    return z, reversals


def split(raw):
    # Two masks handpicked for this layout. Both are enumerated on every
    # physical index. No extractor construction or efficiency claim.
    masks = (6, 9)
    anchor = raw[0]
    patterns = [tuple(a*anchor[j] for a in col) for j, col in enumerate(zip(*raw))]
    for mask in masks:
        assert set(Counter((p, chi(j, mask)) for j, p in enumerate(patterns)).values()) == {2}

    def visit(sites):
        def deficit(rows):
            sums = [0]*len(rows)
            for j in sites:
                for mask in masks:
                    k = int(chi(j, mask) < 0) % len(rows)
                    sums[k] += anchor[j]*raw[rows[k]][j]
            estimate = 1-Q(sum(map(abs, sums)), len(masks)*len(sites))
            exact = sum(abs(sum(patterns[j][i] for j in sites)) for i in rows)
            assert estimate == 1-Q(exact, len(rows)*len(sites))
            return estimate

        rows = [0, 1, 2, 0]
        while len(rows) > 1:
            k = len(rows)//2
            rows = max((rows[:k], rows[k:]), key=deficit)
        left = [j for j in sites if anchor[j] == raw[rows[0]][j]]
        if not left or left == sites:
            assert len({patterns[j] for j in sites}) == 1
            return 1
        return visit(left) + visit([j for j in sites if j not in left])

    assert visit(list(range(16))) == 4


def tiny():
    data = table(16, 1)
    rows, cols, _ = data
    R = [i for i, (v, _) in enumerate(rows) if v < 4]
    T = [i for i, (v, _) in enumerate(rows) if v & 10 == 8]
    A, B = [tests(data, [(indices, [1]*16)]) for indices in (R, T)]
    first = checked_labels(*A)
    signs, labels = checked_labels(*B)
    assert first[1] != labels
    hist, reversed_cases = Counter(), 0
    for negative in combinations(range(16), 8):
        D = [1]*16
        for j in negative:
            D[j] = -1
        # A known diagonal changes only the second panel's orientations.
        z, reversals = balance((first, (times(signs, D), labels)))
        reversed_cases += reversals > 0
        cost = energy(*A, z) + energy(*B, times(D, z))
        hist[cost] += 1
    assert hist == {0: 1600, 2: 9670, 4: 1600} and reversed_cases == 2726
    print("graph n=16 balanced diagonals=12870 energies 0:1600 2:9670 4:1600 reversals in 2726")

    # Split every size-four class into one singleton and one triple.
    T = [i for i, (v, _) in enumerate(rows) if 4 <= v < 8]
    D = [chi(4, j)*(-1 if j//4 == j % 4 else 1) for j, _ in cols]
    assert sum(D) == 0
    _, labels = checked_labels(*tests(data, [(R, [1]*16), (T, D)]))
    assert Counter(Counter(labels).values()) == {1: 4, 3: 4}

    # Removing one character destroys the integer counting promise.
    action, raw = tests(data, [(R[:3], [1]*16)])
    anchor = action([1, 0, 0], True)
    counts = times(anchor, action(action([anchor[0]]+[0]*15), True))
    assert counts == [anchor[j]*anchor[0]*sum(row[0]*row[j] for row in raw)
                      for j in range(16)]
    assert set(counts) == {-1, 1, 3}
    split(raw)
    print("odd classes=8 energy=4 three-row singleton minimum=-1/3 finite split=4 patterns")


def mixed():
    # Smaller analogue with different nodes and subtotal, outside the
    # large-order construction. Two parts of 32 fibers each.
    r, n = 64, 4096
    data = table(n, 20261231)
    rows, cols, multiply = data
    size = [60 if x % 32 < 8 else 24 for x in range(r)]
    diagonal = [chi(1, j)*(-1 if j % r < size[j//r] else 1) for j, _ in cols]
    assert sum(diagonal) == 0
    parts = [([i for i, (v, _) in enumerate(rows) if v % r == q], diag)
             for q, diag in enumerate(([1]*n, diagonal))]
    action, raw = tests(data, parts)
    _, labels = checked_labels(action, raw)
    assert Counter(Counter(labels).values()) == {24: 48, 40: 48, 60: 16, 4: 16}

    def bent(x):
        return chi(x & 21, x >> 1)

    words = {}
    for m in set(size):
        b = [bent(y) for y in range(r)]
        for l, u, target in ((0, m, 24), (m, r, 0)):
            delta = (sum(b[l:u])-target)//2
            for i in reversed(range(l, u)):
                if delta*b[i] > 0:
                    delta -= b[i]
                    b[i] *= -1
            assert sum(b[l:u]) == target
        words[m] = b

    # H = A^T A / (2r) = rK. Test the whole degree-one span directly
    # via the two diagonal blocks of its Gram form for H - qI.
    def H(v):
        w = action(action(v), True)
        assert all(x % (2*r) == 0 for x in w)
        return [x//(2*r) for x in w]

    for part in range(2):
        z = [s*bent(j//r)*words[size[j//r]][j % r]*(j//r//32 == part)
             for j, s in cols]
        assert [max(map(abs, multiply(v))) for v in (z, times(diagonal, z))] == [192, 192]
        # Peak squared per live site is 18 < 2 ln(8n), using ln 2 > 2/3.
        assert energy(action, raw, z) == 18*32
        u = H(z)
        v = H(u)
        assert all(a or (b == c == 0) for a, b, c in zip(z, u, v))
        a, b, c, d = (sum(times(x, y)) for x, y in ((z, z), (z, u), (u, u), (u, v)))
        assert a == n//2 and b == 9*a and sum(times(z, v)) == c
        q = Q(557, 250)
        assert b > q*a and (b-q*a)*(d-q*c) > (c-q*b)**2
        trial = [x-41*s for x, s in zip(u, z)]
        assert r*energy(action, raw, trial)/(2*sum(times(trial, trial))) == Q(2763, 1240)
        w = [x-84*y+1440*s for x, y, s in zip(v, u, z)]
        assert Q(sum(times(w, w)), 1440**2*a) == Q(109, 160)
        assert energy(action, raw, w) == 0
    _, kernel, gap = bound(r, 24, [24, 60], [24, 8])
    assert gap == Q(4860, 2219) and kernel == Q(109, 160)
    print("mixed n=4096 t=2 peaks=192 degree<=1 minimum in (2.228,2763/1240]"
          " degree=2 zero classes=128 energy=0")


if __name__ == "__main__":
    large()
    mixed()
    tiny()
