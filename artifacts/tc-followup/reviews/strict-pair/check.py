"""Independent one-subject audit and fixed-readout extension. Standard library only."""
from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt, sqrt
from operator import add
from pathlib import Path
import gzip
import json

ROOT = Path(__file__).resolve().parents[2]
ROWS, BANK = range(64), range(64, 68)
TRI = list(combinations_with_replacement(range(68), 2))
OBS = [(i, j) for i, j in TRI if i == j or j >= 64]
WEIGHT = (8, 8, 9, 9)
GRID = 1 << 48


def unpack(values):
    a = [[None]*68 for _ in range(68)]
    for (i, j), x in zip(TRI, values, strict=True):
        a[i][j] = a[j][i] = Q(x)
    return a


def archive(z, mode, base):
    h = z["H"][mode]
    def entry(i, j):
        if j < 64:
            return z["n"][mode][i] if i == j else base[i][j]
        if i < 64:
            return z["d"][mode][i][j-64]
        return (Q(h[i-64][j-64])+Q(h[j-64][i-64]))/2
    return unpack(entry(i, j) for i, j in TRI)


def subtract(a, b):
    return unpack(a[i][j]-b[i][j] for i, j in TRI)


def positive(m):
    # Bareiss elimination on the upper triangle gives successive leading minors.
    scale = max(m[i][j].denominator for i, j in TRI)
    a = [[int(x*scale) for x in row] for row in m]
    assert all(a[i][j] == scale*m[i][j] for i, j in TRI)
    last = 1
    for k, row in enumerate(a):
        pivot = row[k]
        assert pivot > 0
        for i in range(k+1, 68):
            for j in range(i, 68):
                a[i][j], rem = divmod(pivot*a[i][j]-row[i]*row[j], last)
                assert rem == 0
        last = pivot


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def order(m):
    assert min(m[i][i] for i in ROWS) > 0
    assert dot(WEIGHT, [dot(WEIGHT, m[i][64:]) for i in BANK]) > 0
    t = [dot(WEIGHT, m[i][64:]) for i in ROWS]
    scores = [x*abs(x)/m[i][i] for i, x in enumerate(t)]
    assert len(set(scores)) == 64
    return sorted(ROWS, key=scores.__getitem__, reverse=True)


def check_keys(m, table):
    keys = [[Q(float(m[i][j])/sqrt(m[i][i])) for j in BANK] for i in ROWS]
    scale = max(x.denominator for row in keys for x in row)
    assert [[scale*x for x in row] for row in keys] == table
    a = order(m)
    scores = [dot(WEIGHT, table[i]) for i in a]
    assert all(x > y for x, y in zip(scores, scores[1:]))
    return a


def exclude_rays(tables, winners):
    for j in range(4):
        lo, hi = Q(0), Q(1)
        for table, win in zip(tables, winners, strict=True):
            for i in win:
                for k in set(ROWS)-win:
                    start = sum(table[i])-sum(table[k])
                    slope = 4*(table[i][j]-table[k][j])-start
                    if slope > 0:
                        lo = max(lo, Q(-start, slope))
                    elif slope < 0:
                        hi = min(hi, Q(-start, slope))
                    elif start < 0:
                        hi = Q(-1)
        assert lo > hi  # Even the weak membership inequalities are incompatible.


def moments(m, c, b):
    u, v = ([dot(w, m[i][:64]) for i in ROWS] for w in (c, b))
    return dot(c, u), dot(b, v), dot(c, v)


def digits(x, y, z, error=0):
    assert min(x, y, z) > error
    def bound(e):
        return isqrt(int(10**18*(z+e)**2/((x-e)*(y-e))))
    first = bound(-error)
    assert first == bound(error)
    return first


def project(full, visible, c, b):
    # Never read a full candidate off-diagonal. Orthogonalize the hidden queries.
    a = {(i, j): full[i][j]-visible[i][j] for i, j in OBS}
    x = y = z = Q()
    for k in BANK:
        pivot = a[k, k]
        assert pivot > 0
        u, v = [dot(w, [a[i, k] for i in ROWS]) for w in (c, b)]
        x, y, z = x+u*u/pivot, y+v*v/pivot, z+u*v/pivot
        def col(i):
            return a[min(i, k), max(i, k)]
        a = {(i, j): t-col(i)*col(j)/pivot for (i, j), t in a.items()}
    assert all(v == 0 for (i, j), v in a.items() if j in BANK)
    assert min(a[i, i] for i in ROWS) > 0
    r = [isqrt(int(a[i, i]*GRID**2)) for i in ROWS]
    return x, y, z, r


def split_bound(full, head, zero, c, b):
    # Any orthogonal head with these 330 entries. Off-diagonals in both blocks free.
    low = high = Q()
    for all_rows, fixed in ((head, zero), (full, head)):
        x, y, z, r = project(all_rows, fixed, c, b)
        low += x+y+2*z
        upper = sum(abs(c[i]-b[i])*(r[i]+1) for i in ROWS)
        high += x+y-2*z+Q(upper, GRID)**2
    assert low > high > 0
    assert (low-high)/(low+high) > Q(679, 1000)
    print("orthogonal head, exact old head and full, cosine above 0.679")


def complete(full, visible, c, b):
    x, y, z, r = project(full, visible, c, b)
    a, d, f = moments(visible, c, b)
    x, y, z = x+a, y+d, z+f
    common = [abs(c[i])*r[i] for i in ROWS if c[i] == b[i]]
    assert len(common) == 58 and sum(common) > 2*(max(common)+3)
    left = sum(r[i] for i in ROWS if c[i] > b[i])
    right = sum(r[i] for i in ROWS if c[i] < b[i])
    answer = []
    for sign in (1, -1):
        p = Q(3*left-sign*right, GRID)
        q = Q(-left+3*sign*right, GRID)
        # Each signed sum has absolute error at most 12 units of the grid.
        e = Q(12, GRID)
        err = e*(2*max(abs(p), abs(q))+e)
        answer.append(digits(x+p*p, y+q*q, z+p*q, err))
    assert answer[0] > 800000000 > answer[1]
    return answer


def main():
    raw = (ROOT/"span/rays.json").read_bytes()
    assert sha256(raw).hexdigest() == "b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"
    z = json.loads(raw)[4]
    paid = json.loads((ROOT/"span/regions/paid-04.json").read_bytes())
    wire = (ROOT/"selection/qwen/final-04.json.gz").read_bytes()
    assert sha256(wire).hexdigest() == "8dffe68be73655aa1a4c89481908085dc9a402cc21133dc844fe96426581df5a"
    data = json.loads(gzip.decompress(wire))
    for rec in (z, paid, data):
        assert rec["idx"] == 4 and rec["subject"] == "public_relations"
    assert data["groups"] == ["readout", "input", "cross", "small"]+[
        part+str(j) for j in range(24) for part in ("attention", "mlp")]
    g = data["grams"]
    assert len(g) == 52 and len(OBS) == 330
    head = unpack(g[0])
    full = unpack(reduce(add, col, 0.) for col in zip(*g, strict=True))
    old_head = archive(z, "head", head)
    old_full = archive(z, "full", full)
    for m in (head, old_head, subtract(full, head), subtract(old_full, old_head),
              subtract(old_full, head)):
        positive(m)
    orders = [check_keys(m, table) for m, table in zip((old_head, old_full), z["tables"], strict=True)]
    assert orders == [order(head), order(full)]
    winners = [set(a[:16]) for a in orders]
    assert len(winners[0] & winners[1]) == 13
    masks = [sum(1 << i for i in s) for s in winners]
    assert masks == [180145095730046104, 184653127428113560]
    assert 1-Q(4*min(WEIGHT), sum(WEIGHT)) == Q(1, 17) < Q(1, 16)
    for label in ("exact", "union"):
        assert paid[label]["witness"]["masks"] == masks
        assert Q(paid[label]["radius"]) < Q(1, 17) < Q(1, 16) < Q(paid[label]["ray"]["radius"])
    exclude_rays(z["tables"], winners)
    print("strict orders, 13 hits, all four rays excluded", *masks)
    for label, m, n in (("head", head, old_head), ("full", full, old_full)):
        changes = sum(m[i][j] != n[i][j] for i, j in OBS)
        assert changes > 0
        assert all((m[i][j]-n[i][j])**2*1024**2 < n[i][i]*n[j][j] for i, j in OBS)
        print(label, "changed observations", changes, "of 330")
    c, b = [[4*int(i in s)-1 for i in ROWS] for s in winners]
    zero = unpack([0]*len(TRI))
    print("old, supplied head", *complete(old_full, zero, c, b))
    print("old, fixed readout", *complete(old_full, head, c, b))
    print("old, fixed adjusted readout", *complete(old_full, old_head, c, b))
    print("measured, fixed readout", *complete(full, head, c, b))
    split_bound(old_full, old_head, zero, c, b)
    exact_sum = unpack(sum(map(Q, col)) for col in zip(*g, strict=True))
    for label, m in (("forward", full), ("exact sum", exact_sum), ("adjusted", old_full)):
        assert digits(*moments(m, c, b)) == 932148936
        print(label, "centered", digits(*moments(m, c, b)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
