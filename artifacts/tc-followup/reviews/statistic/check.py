"""Independent certificate checks. Run from the repository root."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb as C, lcm
from runpy import run_path
import sys

sys.path.insert(0, "artifacts/tc-followup/pilot/statistic")
import extension
import moments
import seven

D = C(64, 32)
LIMIT = Q(674801, 13496250)


def collisions():
    # Count ties via the 26 unchosen vertices. For i >= j exclusive
    # neighbors, i-j more must be omitted on the first side.
    den = C(55, 26)
    slack = 1000*den
    cases = 0
    for i in range(56):
        for j in range(min(i, 55-i)+1):
            hit = sum(C(i, k+i-j)*C(j, k)*C(55-i-j, 26-2*k-i+j)
                      for k in range(j+1) if 2*k+i-j <= 26)
            for h in range(57-i):
                x, y = i+h-3, j+h-3
                cap = 310-48*(x+y)+29*(x*x+y*y)+270*h
                slack = min(slack, cap*den-1000*hit)
                cases += 1
    assert slack >= 0 and cases == 23954
    print("collision checks", cases, "minimum slack", Q(slack, 1000*den))


def interpolate():
    # One representative per isomorphism type through four edges.
    graphs = [
        "", "01", "01 12", "01 23",
        "01 12 23", "01 02 12", "01 02 03", "01 12 34", "01 23 45",
        "01 12 23 03", "01 12 02 03", "01 12 23 34", "01 02 03 34",
        "01 02 03 04", "01 02 12 34", "01 02 03 45", "01 12 23 45",
        "01 12 34 45", "01 12 34 56", "01 23 45 67",
    ]
    # Statistics in moments.stats order, prepending the constant.
    degrees = (0, 2, 3, 4, 3, 4, 4, 3, 4, 4, 4)
    powers = [(i, j) for i, d in enumerate(degrees) for j in range(5-d)]
    matrix = []
    for graph in graphs:
        edges = [tuple(map(int, e)) for e in graph.split()]
        stats = (1, *moments.stats(8, edges))
        row = [Q(stats[i]*len(edges)**j) for i, j in powers]
        for r in range(5):
            def ways(subset):
                v = len(set().union(*subset))
                return C(57-v, 31-v)
            row.append(Q(sum(map(ways, combinations(edges, r))), C(57, 31)))
        matrix.append(row)
    for i in range(20):
        pivot = next(k for k in range(i, 20) if matrix[k][i])
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        row = matrix[i] = [v/matrix[i][i] for v in matrix[i]]
        for k in range(20):
            if k != i:
                matrix[k] = [a-matrix[k][i]*b for a, b in zip(matrix[k], row)]
    return [(i, j, row[20:]) for (i, j), row in zip(powers, matrix)]


def quartics():
    basis = interpolate()
    tables = {(m, 26): rows for m, rows in seven.ROWS.items()} | extension.ROWS
    bounds = {}
    used = 0
    for (m, cutoff), rows in tables.items():
        start = abs(2*m-171)
        lower = Q(1)
        for row in rows:
            poly = moments.minorant(*row[1:4])
            delta = [sum((-1)**(r-j)*C(r, j)*poly(j) for j in range(r+1))
                     for r in range(5)]
            coeff = [Q(0)]*11
            for i, j, values in basis:
                coeff[i] += m**j*sum(a*b for a, b in zip(values, delta))
            assert coeff == moments.functional(poly, 57, 31, m)
            lower = min(lower, seven.certify(m, start, row, cutoff, False))
            start = row[0]
            used += 1
        bounds[m, cutoff] = lower
    risk = max((C(57, 32)+C(57, 31)*(7-(92-m)*bounds[m, 26]))/D for m in seven.ROWS)
    assert risk == Q(4113686817047, 82343477056500) < LIMIT
    print("quartics", used, "coefficients per quartic", len(coeff), "risk", risk)
    return bounds


def assembly(bounds):
    # Use the reviewed conditional bounds. Independently generate profiles
    # and maximize over missing marked edges by dynamic programming.
    worst = Q(0)
    for z in range(4, 10):
        m = 85+z
        profiles = [p for p in combinations_with_replacement(range(z+1), 7)
                    if sum(p) <= z]
        top = Q(0)
        for d in range(4, 57):
            assert 57*d >= 2*m > 57*3
            one = [1-bounds.get((m-(m%2 == 0), 26+i), Q(0)) for i in range(z+1)]
            if z >= 8:
                one[0] = min(one[0], 1-extension.high_lower(m, d))
            pairs = {(i, j, f): extension.pair(z, d, i, j, f)
                     for i, j in combinations_with_replacement(range(z+1), 2)
                     if i+j <= z for f in (0, 1)}
            unit = lcm(*(q.denominator for q in [*one, *pairs.values()]))
            single = [int(v*unit) for v in one]
            dual = {k: int(v*unit) for k, v in pairs.items()}
            for profile in profiles:
                flags = z-sum(profile)
                best = [0]
                for i, j in combinations(profile, 2):
                    a, b = dual[i, j, 0], dual[i, j, 1]
                    nxt = [x+a for x in best]
                    if len(best) <= flags:
                        nxt.append(0)
                    for k in range(1, len(nxt)):
                        nxt[k] = max(nxt[k], best[k-1]+b)
                    best = nxt
                count = C(57, 32)*unit + C(57, 31)*sum(single[i] for i in profile)
                top = max(top, Q(count + C(57, 30)*best[flags], unit*D))
        print("missing", z, "profiles", len(profiles), "risk", top)
        worst = max(worst, top)
        for func in (extension.cantelli, extension.exact_degree, extension.upper_counts,
                     extension.at_overlap, extension.pair):
            func.cache_clear()
    assert worst == Q(6844964983669090484, 137384293115594188125) < LIMIT


def examples():
    count = run_path("artifacts/tc-overnight/reviews/pilot57/check.py")["check_order"]
    ids = list(range(64))
    six = ids[:]
    for j in range(36, 52, 2):
        six[j:j+2] = reversed(six[j:j+2])
    six = six[63:57:-1]+six[35:31:-1]+six[:32]+six[36:58]
    order = [63, 62, 61, 60, 0, 59, 58, 57]
    for size in [5]*8+[2]*8:
        pos = len(order)-7
        order += ids[pos:pos+size][::-1]
    a = count(ids, six, ids[58:]+ids[32:36], 57, 1, (Q(300783, 16), -229435))
    b = count(ids, order, [0]+ids[57:], 57, 4, (Q(277583, 16), -193522))
    assert (a, b) == (57501175946935587, 64119516605033659)
    print("example counts", a, b)
    # Four missing pairs allow a sample with two marked vertices to pass.
    boundary = ids[63:57:-1] + ids[:4] + [57] + ids[4:30]
    boundary += ids[42:29:-1]+ids[47:42:-1]+[49, 48]+ids[50:57]
    assert sorted(boundary) == ids
    edges = [(u, v) for u, v in combinations(boundary, 2) if u > v]
    sample = set(range(30)) | {57, 58}
    assert len(edges) == 505 and sum(u >= 57 for u, v in edges) == 416
    assert sum(u in sample and v in sample for u, v in edges) == 57
    print("boundary with four missing pairs and two sampled marks", 57)


def six_risk():
    p = [Q(C(31, j), C(58, j)) for j in range(5)]
    mean = 142*p[2]
    var = mean + 142*141*p[4] + (3419-284)*(p[3]-p[4]) - mean**2
    small = var/(var+(mean-26)**2)
    assert small <= Q(4411, 10000)
    assert (C(58, 32)+6*C(58, 31)*Q(4411, 10000))/D == LIMIT
    assert 20*91324341290165553 < D and Q(91324341290165553, D) < LIMIT
    print("small degree square bound", small, "final risk", LIMIT, "slack", Q(1, 20)-LIMIT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    collisions()
    assembly(quartics())
    examples()
    six_risk()
