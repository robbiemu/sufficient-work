"""Independent exact arithmetic for the two 32-of-64 pilot bounds."""
import ast
from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm
from pathlib import Path


ROOT = Path("artifacts/tc-overnight/t/theory")
K = 32
N = 64
M = 505
L = comb(N, K)


def constants(stem, name):
    # Read literals only. No proof or enumeration code from either source runs here.
    tree = ast.parse((ROOT / (stem + ".py")).read_text())
    value, = [node.value for node in tree.body if isinstance(node, ast.Assign)
              and node.targets[0].id == name]
    return ast.literal_eval(value)


def differences(values):
    """Newton coefficients in the basis binom(x, r)."""
    coeff = []
    while values:
        coeff.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return coeff


def marginal(n, scores):
    d = len(scores) - 1
    return F(sum(w * comb(d, r) * comb(n - 1 - r, n - K)
                 for r, w in enumerate(differences(scores))), comb(n, K))


def joint_sums(n, b, left, right, edge):
    """For each possible common-neighbor count return sum of products over draws."""
    a, z = differences(left[edge:]), differences(right[edge:])
    i, j = len(a) - 1, len(z) - 1
    assert i <= j and i + j <= n - 2 and i <= n - b
    parts = []
    for k in range(i + 1):
        # Mark k common members of the r- and s-subsets in the Newton terms.
        parts.append(sum(
            a[r] * z[s] * comb(i-k, r-k) * comb(j-k, s-k) * comb(n-2-r-s, n-b-k)
            for r in range(k, i+1) if a[r]
            for s in range(k, j+1) if z[s]))
    return [sum(comb(c, k) * parts[k] for k in range(c + 1)) for c in range(i + 1)]


def tiny_pairs():
    # Explicitly construct the two neighborhood sets, with the pair fixed at 0,1.
    n, b = 10, 5
    w = [[0 if x < 2 else d*x + 7 for x in range(d+1)] for d in range(5)]
    draws = [set(r) for r in combinations(range(2, n), b - 2)]
    count = 0
    for e in range(2):
        for i in range(e, 5):
            for j in range(i, 5):
                for c, total in enumerate(joint_sums(n, b, w[i], w[j], e)):
                    a = set(range(2, 2+i-e))
                    z = set(range(2+i-e-c, 2+i-e-c+j-e))
                    assert total == sum(w[i][e+len(s & a)] * w[j][e+len(s & z)]
                                        for s in draws)
                    count += 1
    print("explicit neighborhood pairs", count, "draws containing both", len(draws))


def degree_bound():
    data = constants("pilot_six", "CERTIFICATES")
    assert [(x[0], x[2], x[3]) for x in data] == [
        (60, 16, 750), (61, 19, 370), (62, 21, 184), (63, 22, 94), (64, 22, 50)]
    transcript = (ROOT / "pilot_six.txt").read_text().splitlines()
    prior = F(1)
    total = 0
    for n, m, cap, r, T, rows, gamma, f, g, h in data:
        assert comb(n, 2) - m == comb(N, 2) - M and T > 0
        alpha = F(r, 1000)
        # Given inclusion, place cap+1 neighbors among the remaining n-1 positions.
        few = F(sum(comb(K-1, x) * comb(n-K, cap+1-x) for x in range(7)),
                comb(n-1, cap+1))
        high = ((n-K)*prior + K*few) / n
        assert high < alpha
        prior = alpha
        w = [[0]*(i+1) for i in range(7)] + [[0]*7 + list(row) for row in rows]
        assert all(v > 0 for row in rows for v in row)
        assert list(map(len, w)) == list(range(1, cap+2))
        mu = [marginal(n, row) for row in w]
        odds = alpha / (1 - alpha)
        diag = [marginal(n, [v*v for v in row]) - u*u + odds*T*(F(T, n)-2*u)
                for row, u in zip(w, mu)]
        count, minimum = 0, None
        for e in range(2):
            for i in range(e, cap+1):
                for j in range(i, cap+1):
                    const = (gamma * (n*(i+j)-4*m) - i*f[i] - j*f[j]
                             - (2*m-i)*h[i] - (2*m-j)*h[j])
                    linear = (j*h[i] + i*h[j]
                              + e*(f[i]+f[j]-(j-1)*g[i]-(i-1)*g[j]))
                    for c, num in enumerate(joint_sums(n, K, w[i], w[j], e)):
                        cov = F(num, comb(n, K)) - mu[i]*mu[j]
                        rhs = const + (n-1)*(linear + c*(g[i]+g[j]))
                        gap = rhs - 10000*(diag[i]+diag[j]+2*(n-1)*cov)
                        assert gap > 0
                        if minimum is None or gap < minimum[0]:
                            minimum = gap, i, j, e, c
                        count += 1
        scaled = minimum[0]*n*(1000-r)*comb(n, K)**2
        fields = transcript[n-59].split()
        assert high == F(fields[6]) and count == int(fields[9]) and scaled == int(fields[-1])
        print(n, "large", high, "checks", count, "least gap and pair", *minimum)
        total += count
    assert prior == F(1, 20) and total == 17098
    print("total pair inequalities", total)


def moments(n, m, v, w, cross, weighted):
    # Use sample inclusion indicators for the linear and mixed moments.
    p1, p2, p3, p4 = [F(comb(n//2, j), comb(n, j)) for j in range(1, 5)]
    two = (p1-p2)*v/4
    four = (p1*w + p2*(3*v*v-7*w) + p3*(12*w-6*v*v) + p4*(3*v*v-6*w))/16
    mixed = ((p2-2*p3+p4)*(weighted+2*cross) + (p3-p4)*(m*v-weighted))/4 - m*p2*two
    # Direct variance of sign products indexed by edges.
    rho, theta = F(-1, n-1), F(3, (n-1)*(n-3))
    incident = v + F(4*m*m, n) - 2*m
    apart = m*(m-1)-incident
    residual = (m + rho*incident + theta*apart - (rho*m)**2)/16
    return two, four, residual, mixed


def explicit_moments():
    edges = [(0, i) for i in range(1, 6)] + [(1, 2), (2, 3), (4, 6)]
    n, m = 8, len(edges)
    deg = [sum(i in pair for pair in edges) for i in range(n)]
    z = [d - F(2*m, n) for d in deg]
    formula = moments(n, m, sum(x*x for x in z), sum(x**4 for x in z),
                      sum(z[i]*z[j] for i, j in edges), sum(d*x*x for d, x in zip(deg, z)))
    rows = []
    for sample in combinations(range(n), n//2):
        x = sum(i in sample and j in sample for i, j in edges)
        other = sum(i not in sample and j not in sample for i, j in edges)
        y, q = F(x-other, 2), F(x+other, 2) - F(m*comb(n//2, 2), comb(n, 2))
        rows.append((y*y, y**4, q*q, q*y*y))
    assert formula == tuple(sum(col)/len(rows) for col in zip(*rows))
    print("eight-vertex example", len(rows), "draws, moments", *formula)


def projection_bound():
    rows = ((0, 9000, 300, 0, 0, 1103, 451),
            (9000, 13000, 400, 700, 59, 672, 102),
            (13000, 16500, 500, 920, 59, 945, 49),
            (16500, 24000, 500, 1050, 31, 3143, 142))
    assert rows == constants("pilot_projection", "ROWS")
    transcript = (ROOT / "pilot_projection.txt").read_text().splitlines()
    r = 38 - F(2*M, N)
    mean = F(M*comb(K, 2), comb(N, 2))
    scale = lcm(mean.denominator, 40000)
    center = int(mean*scale)
    unit = lcm(16*10**10, 10**6*scale**2)

    def bounds(v):
        return moments(N, M, v, F(v*v, N), r*v - M*r*r, F(v*v, 2*M))

    assert bounds(0)[2] > 0 > bounds(24000)[2]
    assert bounds(0)[2] + bounds(24000)[2] == 2*bounds(12000)[2]
    print("residual at 0 and 24000", bounds(0)[2], bounds(24000)[2])
    for row, (lo, hi, s, t, bb, cc, aa) in enumerate(rows, 1):
        a, b, c = F(aa, 10**10), F(bb, 10**4), F(cc, 10**6)
        assert a > 0 and c > 0 and b >= 0 and (lo >= 9000 or b == 0)
        base = [aa*(k*k - 4*s)**2*(unit//(16*10**10)) for k in range(M+1)]
        target = [center + bb*(k*k-4*t)*(scale//40000) for k in range(M+1)]
        factor = cc*(unit//(10**6*scale**2))
        # The midpoint of the two counts is the variable minimized on each half-line.
        least = min(base[k] + factor*max(0, target[k]-57*scale+sign*k*(scale//2))**2
                    - required for k in range(M+1)
                    for sign, required in ((-1, unit//2), (1, unit)))
        assert least > 0
        # Check all integer count pairs with a pass, including infeasible graph pairs.
        tested = 0
        for x in range(58):
            for z in range(x, min(M-x, comb(K, 2))+1):
                k = z-x
                cost = base[k] + factor*((x+z)*(scale//2)-target[k])**2
                assert 2*cost >= (1 + (z <= 57))*unit
                tested += 1

        def upper(v):
            two, four, residual, mixed = bounds(v)
            return ((a+c*b*b)*four - 2*(a*s+c*b*b*t)*two + a*s*s
                    + c*(residual + b*b*t*t - 2*b*mixed))

        curvature = (upper(-1) + upper(1))/2 - upper(0)
        left, right = upper(lo), upper(hi)
        assert curvature > 0 and max(left, right) < F(49, 1000)
        fields = transcript[row].split()
        assert (F(least, unit), left, right) == tuple(F(fields[i]) for i in (4, 7, 8))
        print(lo, hi, "half-lines", 2*(M+1), "count pairs", tested,
              "min slack", F(least, unit), "max bound", max(left, right))


def graph(order):
    assert sorted(order) == list(range(len(order)))
    rank = {x: k for k, x in enumerate(order)}
    edges = [(i, j) for i, j in combinations(range(len(order)), 2) if rank[i] > rank[j]]
    return edges, [sum(x in pair for pair in edges) for x in range(len(order))]


def examples():
    sample = [v ^ 6 for v in range(K)]  # Reverse the four pairs in each eight.
    edges, deg = graph(sample)
    assert len(edges) == 96 and set(deg) == {6}
    assert max(graph([31]+list(range(31)))[1]) == 31
    print("degree six", len(edges), "sample edges, degree-31 star rejected")
    order = [63, 62, 61, 60] + [10*(i//10) + 9 - i%10 for i in range(60)]
    edges, deg = graph(order)
    assert len(edges) == 516 and deg == [13]*60+[63]*4
    # Inclusion-exclusion on j blocks violating the cap, u of them full.
    seven = F(sum((-1)**j*comb(6, j)*comb(j, u)*10**(j-u)*comb(60-10*j, 32-9*j-u)
                  for j in range(4) for u in range(j+1)), L)
    assert seven == F(565750599880365, 10717100239430354) > F(1, 20)
    edges, deg = graph([i ^ 7 for i in range(N)])
    assert len(edges) == 224 and set(deg) == {7}
    six = F(sum((-1)**j*comb(8, j)*comb(64-8*j, 32-8*j) for j in range(5)), L)
    transcript = (ROOT / "pilot_six.txt").read_text().splitlines()
    assert [seven, six] == [F(s.split()[-1]) for s in transcript[-2:]]
    print("degree seven witness", seven, "reversed eights at six", six)
    clique = list(range(31, -1, -1)) + [v ^ 1 for v in range(32, 50)] + list(range(50, 64))
    star = list(range(63, 55, -1)) + list(range(26)) + [55] + list(range(26, 55))
    for name, order in (("clique", clique), ("star", star)):
        edges, deg = graph(order)
        assert len(edges) == M
        v = sum((d-F(2*M, N))**2 for d in deg)
        h = sum((38-deg[i])*(38-deg[j]) for i, j in edges)
        if name == "clique":
            assert v == F(237295, 16) > 9000 and h > 0 and max(deg) == 31
        else:
            assert v == F(339119, 16) > 9000 and h == -306059
            assert all(j >= 55 for i, j in edges)
        print(name, "edges", len(edges), "V", v, "H", h)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tiny_pairs()
    degree_bound()
    explicit_moments()
    projection_bound()
    examples()
