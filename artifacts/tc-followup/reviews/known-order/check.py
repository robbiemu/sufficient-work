"""Independent upper replay using unmarked position counts and degree-first tables."""
from functools import cache
from math import comb
from pathlib import Path
from runpy import run_path


U = 1 << 48
W = tuple(500**(31-t) * 513**t for t in range(32))
BITS = 32 + 7 * max(W).bit_length()
TARGET = 505


def up(x, d):
    return -(-x // d)


@cache
def coefficient(weights, s):
    # Evaluate prod(1 + w X) at X = 2**BITS, truncating above degree s.
    mask = (1 << (BITS*(s+1))) - 1
    poly = 1
    for w in weights:
        poly = (poly + ((poly*w) << BITS)) & mask
    return poly >> (s*BITS)


@cache
def avoid(n, b, s):
    assert 0 <= b <= n <= 32 and 0 <= s <= min(n, 7)
    kept = W[32-n+b:]
    return up(U * coefficient(kept, s), coefficient(kept + W[:b], s))


@cache
def avoid_neighbors(x, y, d, s):
    # In units of 1/U**2, conditional on drawing a specified row.
    return max(avoid(31-x, a, s-1)*avoid(32-y, d-a, s)
               for a in range(32-x) if 0 <= d-a <= 32-y)


def graphs():
    # Work up in degree cap d, then edge count m. Use the exact light-row
    # exclusion probability in the affine combination.
    table = [[U]*(TARGET+1) for _ in range(64)]
    for s in range(1, 8):
        prev = table
        table = [[U] + [0]*TARGET]
        denominator = coefficient(W, s)
        excluded = coefficient(W[1:], s)
        for d in range(1, 64):
            row = table[-1].copy()
            survive = avoid_neighbors(0, 0, d, s)
            for m in range(d, min(TARGET, 32*d)+1):
                hit = up(survive * prev[d][max(m-d*d, 0)], U*U)
                miss = row[m-d]
                row[m] = max(row[m], hit + up(max(miss-hit, 0)*excluded, denominator))
            table.append(row)
    return table


def dominates(a, b):
    return all(x >= y for x, y in zip(a, b))


def scan(delta):
    # k marks in a prefix of t rows, scanned from the center. Retain all
    # nondominated unmarked polynomials, each truncated at degree 7.
    cap = (16-delta)//2 if delta else 16
    states = [{0: [(1,) + (0,)*7]}] + [{} for _ in range(cap)]
    for t, w in enumerate(W):
        nxt = [{} for _ in states]
        for k, bucket in enumerate(states):
            c = t-k
            gain = max(c, delta-c)
            for z, options in bucket.items():
                if k < cap:
                    assert z+gain not in nxt[k+1]
                    nxt[k+1][z+gain] = options.copy()
                choices = nxt[k].setdefault(z, [])
                for a in options:
                    keep = (1,) + tuple(a[s]+w*a[s-1] for s in range(1, 8))
                    if any(dominates(b, keep) for b in choices):
                        continue
                    choices[:] = [b for b in choices if not dominates(keep, b)]
                    choices.append(keep)
        states = nxt
    assert states[0][0][0][7] == coefficient(W, 7)
    return [{z: max(a[7] for a in options) for z, options in bucket.items()}
            for bucket in states]


def marked_scores(left, right, i, j):
    h = i+j
    base = 32*h-2*i*j+comb(h, 2)
    best = [0]*(TARGET+1)
    for u, a in left.items():
        for v, b in right.items():
            z = min(TARGET, base+u+v)
            best[z] = max(best[z], a*b)
    for z in reversed(range(TARGET)):
        best[z] = max(best[z], best[z+1])
    half = (65-h)//2
    return [best[max(0, TARGET-m-h*(m//half))] for m in range(TARGET+1)]


def boundary():
    marks = (32, 49, 50, 51, 53, 54, 55, 56, 57, 58)
    rest = tuple(i for i in range(1, 65) if i not in marks)
    order = marks[::-1] + rest
    inversions = sum(a > b for r, a in enumerate(order) for b in order[r+1:])
    naive = sum(max(i-1, 64-i) for i in marks)-9
    assert inversions == TARGET and naive == 497
    assert all(sum(j < i for j in order[order.index(i)+1:]) == i-1 for i in marks)
    first = tuple(W[32-i] for i in rest if i <= 32)
    last = tuple(W[i-33] for i in rest if i > 32)
    risk = up(U*coefficient(first, 7)*coefficient(last, 7), coefficient(W, 7)**2)
    print("inversions, naive limit, risk ceiling", inversions, naive, risk)
    return risk


def solve():
    g = graphs()
    print("scale", U)
    example = boundary()
    print("graph at 16 22 32 63", *(g[d][TARGET] for d in (16, 22, 32, 63)))
    scores = [scan(delta) for delta in range(17)]
    numerators = {}
    den_marks = coefficient(W, 7)**2
    rows = {}
    for h in range(16, -1, -1):
        n = 64-h
        children = rows
        rows = {}
        for i in range(h//2+1):
            j = h-i
            numerators[i, j] = marked_scores(scores[j-i][i], scores[0][j], i, j)
            mass = [up(U*t, den_marks) for t in numerators[i, j]]
            # Zero bounds on impossible states. Include the selected term
            # even if the child on missing the vertex has bound zero.
            levels = [[mass[0]] + [0]*TARGET]
            for d in range(1, 64):
                row = levels[-1].copy()
                levels.append(row)
                if d >= n:
                    continue
                terms = []
                if h < 16:
                    for x, y in ((i, j), (j, i)):
                        others = W[:31-x]
                        den = coefficient(others + W[-1:], 7)
                        take = den-coefficient(others, 7)
                        joint = up(take*avoid_neighbors(x, y, d, 7), den*U)
                        terms.append((children[min(x+1, y)][d], joint))
                for m in range(d, min(TARGET, n*d//2)+1):
                    bound = up(mass[m]*g[d][m], U)
                    if terms:
                        part = max(child[m-d] + up(mass[m]*joint, U)
                                   for child, joint in terms)
                        bound = min(bound, part)
                    row[m] = max(row[m], bound)
            rows[i] = levels
        if h >= 9:
            print("cover", h, max(z[0][0] for z in rows.values()))
    answer = rows[0][63][TARGET]
    print("upper", answer, "ceiling at scale 10^10", up(answer * 10**10, U))
    assert 0 < example <= answer and 20*answer < U
    assert up(answer*10**10, U) <= 496927925
    return g, numerators


def compare(g, numerators):
    # Import the submitted code only after completing the independent proof.
    path = Path(__file__).resolve().parents[2] / "probes/known-order/check.py"
    submitted = run_path(str(path))
    scale = submitted["UNIT"]
    original = submitted["local"]()
    diff = [original[m][d]-up(scale*g[d][m], U)
            for d in range(64) for m in range(TARGET+1)]
    print("graph cells and gap range", len(diff), min(diff), max(diff))
    assert min(diff) >= 0
    diff = []
    den = coefficient(W, 7)**2
    for (i, j), entries in numerators.items():
        h = i+j
        for m, a in enumerate(entries):
            need = TARGET-m-h*(m//((65-h)//2))
            reported = submitted["marked"](i, j, need)
            assert (reported < 0) == (a == 0)
            diff.append(max(0, reported)-up(scale*a, den))
    print("marked cells and gap range", len(diff), min(diff), max(diff))
    assert min(diff) >= 0 and max(diff) <= 2


if __name__ == "__main__":
    assert __debug__
    compare(*solve())
