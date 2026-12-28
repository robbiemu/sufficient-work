"""Independent loss cells in the two-choice activation menu. Exact integers only."""
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cell-access"))
from fixed import BITS, bank, print_rows, sweep

MASKS = tuple(product(BITS, repeat=4))


def read(row):
    known = {}

    def pay(t, w, j, x=0):
        q = (4*t+j, w, x)
        if q not in known:
            known[q] = row[4*t+j][w][x]
        return known[q]

    # The first pass sees only x = 0.
    options = sweep(4, pay)
    if len(options) == 1:
        w, = options
        for t in BITS:
            for j in range(4):
                pay(t, w, j, 1)
            while True:
                lower = 0
                possible = []
                for j in range(4):
                    f = 4*t+j
                    margin = [known.get((f, 1-w, x), 0)-known[f, w, x] for x in BITS]
                    lo = min(margin)
                    lower += lo
                    for x in BITS:
                        if margin[x] == lo and (f, 1-w, x) not in known:
                            possible.append((j, x))
                if lower >= 0:
                    break
                if not possible:
                    options = list(BITS)
                    break
                j, x = possible[0]
                pay(t, 1-w, j, x)
            if len(options) == 2:
                break
    for w in options:
        for j in range(8):
            for x in BITS:
                pay(j//4, w, j % 4, x)
    return options, known


def solve(allowed, tables):
    """One minimum per task for each shared setting. Return one mask per knot."""
    g = len(tables)
    work = 1 << sum(len(o) == 2 for o in allowed)
    assert work <= 1_000_000
    # Cache the common contributions and use ordinary enumeration on the rest.
    base = [[0, 0] for _ in range(8)]
    frozen = 0
    free = []
    for i, (o, row) in enumerate(zip(allowed, tables, strict=True)):
        if len(o) == 2:
            free.append(i)
        else:
            w, = o
            frozen |= w << i
            for j in range(8):
                for x in BITS:
                    base[j][x] += row[j, w, x]
    values = []
    for bits in product(BITS, repeat=len(free)):
        tag = frozen | sum(w << i for i, w in zip(free, bits))
        loss = [0, 0]
        for j in range(8):
            price, x = min((base[j][x]+sum(tables[i][j, w, x]
                                            for i, w in zip(free, bits)), x) for x in BITS)
            loss[j//4] += price
            tag |= x << (g+j)
        values.append([loss[1], loss[0], tag])
    out = []
    for value in sorted(values):
        if not out or value[1] < out[-1][1]:
            out.append(value)
    return work, out


def offers(rows, t):
    """At each tile list possible omissions and deficits against each task minimum."""
    z = [[[sum(r[4*t+j][w][v] for j, v in enumerate(x)) for x in MASKS]
          for w in BITS] for r in rows]
    best = [[min(a, b) for a, b in zip(*row)] for row in z]
    total = list(map(sum, zip(*best)))
    delta = [a-min(total) for a in total]
    menus = []
    nodes = 0
    for i, u in enumerate(rows):
        margin = [[a-b for a, b in zip(z[i][w], best[i])] for w in BITS]
        free = []
        for w in BITS:
            for j in range(4):
                for x in BITS:
                    loss = u[4*t+j][w][x]
                    idx = [p for p, q in enumerate(MASKS) if q[j] == x]
                    if all(loss <= margin[w][p]+delta[p] for p in idx):
                        free.append((w, idx, loss))
        used = [[0]*16 for _ in BITS]
        choices = {}

        def visit(k, start):
            nonlocal nodes
            nodes += 1
            assert nodes <= 1_000_000
            gaps = tuple(max(a-c, b-d) for a, b, c, d in
                         zip(used[0], used[1], margin[0], margin[1]))
            assert min(gaps) >= 0
            choices[gaps] = max(choices.get(gaps, -1), k)
            for e in range(start, len(free)):
                w, idx, loss = free[e]
                v = used[w]
                if all(v[p]+loss <= margin[w][p]+delta[p] for p in idx):
                    for p in idx:
                        v[p] += loss
                    visit(k+1, e+1)
                    for p in idx:
                        v[p] -= loss

        visit(0, 0)
        unconditional = choices.pop((0,)*16)
        rest = [(k-unconditional, gaps) for gaps, k in choices.items() if k > unconditional]
        menus.append((unconditional, rest))
    return min(total), delta, menus, nodes


def combined(delta, menus):
    """Upper bounds on omissions by nonnegative combinations of 16 constraints."""
    free = sum(u for u, _ in menus)
    extra = [o for _, o in menus if o]
    if not extra:
        return free, free, free, 0
    base = sum(max(k for k, _ in row) for row in extra)
    opt = base
    trials = 0
    weights = [[1]*16] + [[int(i == j) for i in range(16)] for j in range(16)]
    weights.append([(max(delta) << 8)//y if y else 0 for y in delta])
    for ratio in weights:
        def dot(x):
            return sum(y*z for y, z in zip(x, ratio))

        bound = dot(delta)
        cheapest = {0: 0}
        for row in extra:
            best = {}
            for k, g in row:
                used = dot(g)
                if used < best.get(k, bound+1):
                    best[k] = used
            prev = cheapest
            cheapest = prev.copy()
            for i, d in prev.items():
                for k, w in best.items():
                    trials += 1
                    assert trials <= 1_000_000
                    val = d+w
                    if val < cheapest.get(i+k, bound+1):
                        cheapest[i+k] = val
        opt = min(opt, max(cheapest))
    return free, free+opt, free+base, trials


def census():
    for i, layer, name, k, rows, saved in bank():
        allowed, tables = zip(*(read(r) for r in rows))
        work, result = solve(allowed, tables)
        assert result == saved["new"]
        full = len(rows)*32
        cost = sum(map(len, tables))
        simple = lo = full
        nodes = trials = 0
        for t in BITS:
            price, delta, menus, n = offers(rows, t)
            assert price == result[t-1][1-t]
            _, cap, local, h = combined(delta, menus)
            lo -= cap
            simple -= local
            nodes += n
            trials += h
        assert 0 <= simple <= lo <= cost <= full
        yield dict(i=i, layer=layer, name=name, k=k, knots=len(result), work=work,
                   full=full, single=simple, lower=lo, paid=cost, nodes=nodes, trials=trials,
                   fallback=sum(len(o) == 2 for o in allowed))


if __name__ == "__main__":
    assert __debug__
    print_rows(census())
