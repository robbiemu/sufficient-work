"""Run python3.11 -B <review-directory>/check.py from the project root."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path("artifacts/tc-overnight/shared/theory").resolve()))
from scale_graph import analyze, loss, realize


def tuples(n, length):
    return product(range(n), repeat=length)


def events(rows, u, v, w):
    return [(F(1, len(rows)), (u[x], v[y], w[z]), (x*y, x*z)) for x, y, z in rows]


@cache
def residual(weights, indices, targets):
    """Minimize over both private entries for specified scalar weights."""
    total = sum(y*y for y in targets)
    for j in range(2):
        pairs = [(u, y) for u, i, y in zip(weights, indices, targets) if i == j]
        gram = sum(u*u for u, y in pairs)
        if gram:
            total -= F(sum(u*y for u, y in pairs)**2, gram)
    return total / F(len(targets))


def two_weights(table, columns, low):
    """Test directly for vanishing weight ratio, then price its zero products."""
    u, *books = table
    zeros = [0, 0]
    peak = 0
    for t, (book, labels) in enumerate(zip(books, columns)):
        for j in range(2):
            uses = [(i, z) for i, k, z in zip(u, book, labels) if k == j]
            positive = {(i, z) for i, z in uses if z}
            if len(positive) > 1:
                return None
            if positive:
                (i, z), = positive
                if i == low:
                    peak = max(peak, abs(z))
                for k, y in uses:
                    if y == 0:
                        if k != low or i == low:
                            return None
                        zeros[t] += z*z
    assert peak and sum(zeros)
    return tuple(F(peak*peak*x, 4) for x in zeros)


def one_bit():
    cols = ((0, 4, 8, 8), (0, 0, 4, 8))
    counts = [Counter(), Counter()]
    totals = [0, 0]
    minima = [[None, None], [None, None]]
    for table in product(tuple(tuples(2, 4)), repeat=3):
        u, v, w = table
        local = u[2] == u[3] and v[0] == v[2] == v[3] and w[0] == w[1]
        classes = range(1 + int(local))
        for c in classes:
            totals[c] += 1
        # On either exact face one weight is zero, or the weight ratio is 2 or 1/2.
        for pair in ((0, 1), (1, 0), (1, 2), (2, 1)):
            values = tuple(pair[i] for i in u)
            costs = [residual(values, book, col) for book, col in zip((v, w), cols)]
            assert any(costs)
            for t, value in enumerate(costs):
                if costs[1-t] == 0:
                    for c in classes:
                        old = minima[c][t]
                        minima[c][t] = value if old is None else min(value, old)
        candidates = [two_weights(table, cols, low) for low in range(2)]
        candidates = [v for v in candidates if v is not None]
        data = [(F(1,4), ids, z) for ids, z in zip(zip(*table), zip(*cols))]
        tested = analyze(data)
        assert bool(candidates) == ("failure" not in tested)
        if candidates:
            assert len(candidates) == 1 and tested["height"] == 1
            assert candidates[0] == tested["leading"]
            assert all(x.denominator == 1 for x in candidates[0])
            for c in classes:
                counts[c][tuple(map(int, candidates[0]))] += 1
    assert totals == [4096, 256]
    assert minima == [[F(10,3), F(4,3)], [4, 2]]
    assert counts == [{(256,128):8, (256,320):16, (256,512):8},
                      {(256,128):8, (256,512):8}]
    for c, name in enumerate(("joint", "local")):
        print(name, totals[c], "tables, face minima", *minima[c], "leading pairs", dict(sorted(counts[c].items())))


def partitions(n):
    if not n:
        yield ()
        return
    for prev in partitions(n-1):
        yield prev + ((n-1,),)
        for k, block in enumerate(prev):
            yield prev[:k] + (block + (n-1,),) + prev[k+1:]


def local_faces():
    count = maps = 0
    for p, h in ((2,2), (3,2), (2,4)):
        for q in range(1,7):
            a = [4 * (2*q+1)**i for i in range(p-1)]
            T = (h-1) * sum(x*x for x in a)
            costs = []
            for x in a:
                weights = (x*x,) + (T,)*q
                for parts in partitions(q+1):
                    if len(parts) > q:
                        continue
                    cost = sum(w*i*i for i, w in enumerate(weights))
                    for group in parts:
                        s = sum(weights[i]*i for i in group)
                        cost -= F(s*s, sum(weights[i] for i in group))
                    costs.append(cost)
            assert min(costs) == F(16*T, T+16)
            count += len(costs)
            b = [q * (2*q+1)**j for j in range(h-1)]
            c = 2*b[-1]
            rows = [(0,b[0],0), (1,c,0), *product(a,b,range(1,q+1))]
            u = {**dict(zip(a,range(1,p))), 0:0, 1:0}
            v = dict(zip(b+[c],range(h)))
            for r in range(1,q+1):
                w = dict(zip(range(q+1), [r-1, *range(q)]))
                expected = (F((c*a[-1]*b[0])**2,len(rows)), F(2*(c*a[-1]*r)**2,len(rows)))
                assert analyze(events(rows,u,v,w))["leading"] == expected
                maps += 1
    print("local first-exact face, 18 alphabets,", count, "weight and partition choices")
    print("local family,", maps, "assignments checked for leading coefficients")


def merge_case():
    rows = ((1,0,1), (2,2,0), (3,3,3), (0,2,3))
    before = events(rows, (0,0,1,2), {0:0, 2:0, 3:1}, {0:1, 1:0, 3:1})
    after = events(rows, (1,0,0,2), {0:1, 2:0, 3:1}, {0:1, 1:0, 3:1})
    assert analyze(before)["height"] == 2
    assert analyze(after)["leading"] == (324,324)
    for r in (3, 5, 29):
        words = {(0,0):F(4,r), (0,1):0, (0,2):r,
                 (1,0):r, (1,1):F(9,r), (2,0):F(r,4), (2,1):F(9,r)}
        assert max(map(abs, words.values())) == r
        assert loss(after, words) == (F(324,r**4),)*2
    counts = Counter()
    for u, v, w in product(tuples(3,4), tuples(2,3), tuples(2,3)):
        table = events(rows, u, dict(zip((0,2,3),v)), dict(zip((0,1,3),w)))
        result = analyze(table)
        counts[result.get("height", -1)] += 1
    assert counts == {-1:5112, 1:24, 2:48}
    print("local merge example, failed / height 1 / height 2", *(counts[i] for i in (-1,1,2)))


def family():
    # Distinct signed observations. The first three rows pin three components.
    x, y, z = (1,-2,3), (2,-3,5), (-1,2,-3)
    base = list(zip(x, y, z))
    tested = moved = 0
    for d, j, mask in product(tuples(4,2), tuples(3,2), range(64)):
        adj = [set(j), set(), set()]
        rows = base + [(0,y[j[0]],z[j[1]])]
        for k, t in product(range(3), range(2)):
            if mask & (1 << (2*k+t)):
                rows.append((x[k],0,z[k]) if t == 0 else (x[k],y[k],0))
                if d[t] < 3:
                    adj[k].add(d[t])
        tested += 1
        # Three vertices admit cycles of lengths 1, 2 or 3 only.
        if any(i == k or i in adj[k] or any(i in adj[l] for l in adj[k])
               for i in range(3) for k in adj[i]):
            continue
        if not any(adj[k] for row in adj for k in row):
            continue
        u, v, w = [dict(zip(values, range(3))) for values in (x,y,z)]
        u[0], v[0], w[0] = 0, *d
        assert analyze(events(rows, u, v, w))["height"] == 2
        a, b = [i for i in range(3) if adj[i]]
        sink, = [i for i in range(3) if not adj[i]]
        u[0], u[x[b]] = b, a
        for book in (v,w):
            if book[0] != 3:
                book[0] = sink
        revised = events(rows, u, v, w)
        result = analyze(revised)
        assert result["height"] == 1
        for cap in (16,32):
            words = {(0,a):F(16,cap), (0,b):0, (0,sink):cap, (1,3):0, (2,3):0}
            for k, (r,s,t) in enumerate(base):
                words[1,k] = F(r*s, words[0,u[r]])
                words[2,k] = F(r*t, words[0,u[r]])
            assert max(map(abs, words.values())) <= cap
            ds = loss(revised, words)
            assert sum(ds) > 0
            if cap == 16:
                first = ds
            else:
                assert first == tuple(16*d0 for d0 in ds)
        moved += 1
    assert (tested, moved) == (9216, 402)
    print("signed three-component family,", tested, "tables,", moved, "height-two reassignments checked")


def signed_kernel():
    # Private IDs 0 and 1 distinguish the two nonzero components in each task.
    # ID 2 is inactive. The last two states randomize in opposite directions.
    initial = [((0,0,2),(-10,0)), ((1,0,2),(15,0)), ((1,2,0),(0,-21)),
               ((2,1,2),(8,0)), ((2,2,1),(0,-12)), ((3,2,1),(0,27))]
    for j in range(5):
        t = F(j,4)
        data = [(F(1,8), ids, labels) for ids, labels in initial]
        for i, prob in enumerate((1-t,t)):
            if prob:
                data += [(prob/8,(i,1,2),(0,0)), (prob/8,(1-i,2,1),(0,0))]
        pair = (((1-t)*252**2 + t*378**2)/8, ((1-t)*567**2 + t*378**2)/8)
        for order in (data, data[::-1], data[2:]+data[:2]):
            result = analyze(order)
            assert result["height"] == 1 and result["leading"] == pair
            for r in (6,17):
                words, cap = realize(result, r)
                assert tuple(cap**4*d for d in loss(order, words)) == pair
        print("signed mixture", t, "leading", *pair)


def escaping_mass():
    for r in (2, 8, 32, 128):
        for power in (4,5):
            t = F(1, r**power)
            data = [(F(1,2), (0,0,0), (1,1)), ((1-t)/2, (0,1,0), (2,1)),
                    (t/2, (0,0,0), (2,1))]
            assert analyze(data)["failure"] == "labels"
            words = {(0,0):1, (1,0):(1+2*t)/(1+t), (1,1):2, (2,0):1}
            assert loss(data, words) == (t/(2*(1+t)), 0)
            assert r**4 * loss(data, words)[0] == F(r**4, 2*(r**power+1))
    print("disappearing conflicting mass, powers 4 and 5, four caps")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    one_bit()
    local_faces()
    merge_case()
    family()
    signed_kernel()
    escaping_mass()
