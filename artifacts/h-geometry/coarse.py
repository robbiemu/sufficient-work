"""Finite checks for coarse.md. Run python3 -B artifacts/h-geometry/coarse.py.

Supply the projection columns and singleton zero. Enumerate G instead of
constructing a hitting list. Use full tables and signatures throughout.
The checks cover the two cuts and assembly. They bypass singleton discovery
and signature compression and do not measure work or probes.
"""

from collections import Counter, defaultdict
from itertools import combinations, product


def walsh(x, y):
    return (-1)**((x & y).bit_count() % 2)


def fixture(t, swap):
    h = t//4
    table = []
    # Physical rows (i,x,a) and columns (w,u,b), with a and b fastest.
    for i, x, a in product(range(4), range(h), range(t)):
        z = (0, 1, 1, 2)[i]
        row = []
        for w, u, b in product(range(4), range(h), range(t)):
            y = (i, x)
            if swap and b == 2:
                y = {(1, 1): (3, 0), (3, 0): (1, 1)}.get(y, y)
            q = walsh(z, {3: 1, 5: 2}.get(b, 0))
            sign = walsh(a, b)*walsh(y[1], u)*walsh(y[0], w)*q
            row.append(sign*(-1)**(len(table) % 3 + len(row) % 5))
        table.append(row)
    bits = [sum((s < 0) << j for j, s in enumerate(row)) for row in table]
    assert all((x ^ y).bit_count() == t*t//2 for x, y in combinations(bits, 2))

    # Dephase in signs. Columns 3 and 5 include the corresponding outer
    # characters. Cancel them using the projected outer coordinates.
    M = [[s*row[0]*table[0][j]*table[0][0] for j, s in enumerate(row)]
         for row in table]
    rows = defaultdict(list)
    for p, row in enumerate(M):
        g = sum(e for e in powers(t*h) if row[e] < 0)
        z = (row[3] != walsh(g, 3)) + 2*(row[5] != walsh(g, 5))
        rows[z*t*h + g].append(p)
    counts = [len(rows.get(v, ())) for v in range(t*t)]
    assert counts == [1]*(t*h) + [2]*(t*h) + [1]*(t*h) + [0]*(t*h)
    assert periods(counts) == set(range(t*h))
    return table, M, rows


def powers(n):
    return [1 << i for i in range(n.bit_length()-1)]


def periods(values):
    G = range(len(values))
    support = [w for w in G if sum(values[g]*walsh(w, g) for g in G)]
    cut = {u for u in G if all(walsh(w, u) == 1 for w in support)}
    assert cut == {u for u in G if all(values[g] == values[g ^ u] for g in G)}
    return cut


def witness(left, right):
    # Keep signed differences, including the negative multiplicities.
    delta = left.copy()
    delta.subtract(right)
    active = [v for v in delta if delta[v]]
    tests = []
    while sum(delta[v] for v in active) == 0:
        j = next(j for j in range(len(active[0])) if len({v[j] for v in active}) > 1)
        active = min(([v for v in active if v[j] == s] for s in (-1, 1)), key=len)
        tests.append((j, active[0][j]))
    return tests


def stage(t, table, M, rows, n, pilot):
    G = range(n)
    h = n//t
    k = t//h
    # Singleton interpolation. Here every column passes the full test.
    fibers = defaultdict(list)
    for j in range(t*t):
        label = sum(e for e in powers(n) if M[rows[e][0]][j] < 0)
        assert all(M[rows[g][0]][j] == walsh(g, label) for g in G)
        fibers[label].append(j)
    assert len(fibers) == n and all(len(C) == k for C in fibers.values())

    C = fibers[pilot]
    sig = [tuple(row[j]*row[C[0]] for j in C) for row in M]
    classes = defaultdict(dict)
    for z in sorted({v - v % n for v in rows}):
        V = [Counter(sig[p] for p in rows[z+g]) for g in G]
        for g in G:
            if V[g] != V[0]:
                assert z == n and g == t and sum(V[g].values()) == 2
                tests = witness(V[0], V[g])
                counts = [sum(all(sig[p][j] == s for j, s in tests)
                              for p in rows[z+u]) for u in G]
                assert counts[g] != counts[0]
                return "signatures", periods(counts)
        for g in G:
            for p in rows[z+g]:
                assert g not in classes[sig[p]]
                classes[sig[p]][g] = p
    assert len(classes) == k and all(len(Y) == n for Y in classes.values())

    # U consists of multiples of k. Descending dephased signatures put
    # i=1 at c=2 for pilot zero in the first stage.
    mask = [0]*(t*t)
    pairs = range(0, 2*(h.bit_length()-1), 2)
    for c, key in enumerate(sorted(classes, reverse=True)):
        Y = classes[key]
        for u in range(h*h):
            label = c + k*u
            tensor = (-1)**sum(((u >> i) & 3) == 3 for i in pairs)
            for j in fibers[label]:
                error = [M[Y[g]][j]*M[Y[0]][j]*walsh(g, label) for g in G]
                if -1 in error:
                    assert label == 2 and Y[0] == n
                    return "assigned", periods(error)
                mask[j] = tensor*table[Y[0]][j]
    assert set(mask) <= {-1, 1}
    assert {abs(sum(a*s for a, s in zip(row, mask))) for row in table} == {t}
    return "flat", None


def replay(t):
    n = t*t//4
    plain = fixture(t, False)
    assert stage(t, *plain, n, 0) == ("flat", None)
    swapped = fixture(t, True)
    for pilot, reason in [(2, "signatures"), (0, "assigned")]:
        result, cut = stage(t, *swapped, n, pilot)
        assert result == reason and cut == set(range(t)) < set(range(n))
    assert stage(t, *swapped, len(cut), 0) == ("flat", None)
    print(f"t={t} h={n//t} peak={t} both cuts {n}->{t} restart peak={t}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for t in (8, 16):
        replay(t)
