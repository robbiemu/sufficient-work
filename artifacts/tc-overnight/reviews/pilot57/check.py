"""Independent exact checks of the pilot at 57. Run from the project root."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb as C
from pathlib import Path

THEORY = Path("artifacts/tc-overnight/t/theory")
DEN = C(64, 32)
LOW = C(55, 32) + 9 * C(55, 31)
GMAX, RMAX = 91221158388108425, 91324341290165553


def ceil_div(a, b):
    return -(-a // b)


def weighted(groups, n, draws):
    """Histogram of sampled sums, with implicit zero weights."""
    hist = Counter({(0, 0): 1})
    left = n
    for count, value in groups:
        left -= count
        nxt = Counter()
        for (k, z), mult in hist.items():
            for i in range(max(0, draws-k-left), min(count, draws-k)+1):
                nxt[k+i, z+i*value] += C(count, i)*mult
        hist = nxt
    result = Counter()
    for (k, z), mult in hist.items():
        result[z] += mult*C(left, draws-k)
    assert sum(result.values()) == C(n, draws)
    return result


# The auxiliary selections at the advertised maximum all have equal degrees.
# Thus no interpolation in the negative total is needed here.
@cache
def hinges(r, k, pos, neg):
    t = C(32, 2) - C(32-r, 2) + C(k, 2) - 57
    law = weighted([(pos, r), (neg, -k)], 52, 32-r-k)
    return [sum(n*max(0, z+a-t) for z, n in law.items())
            for a in range(C(r+k, 2)+13)]


@cache
def mixed(r, k, a, twice, neg):
    sums = [0]*12
    p, b = divmod(a, r)
    for size, w in [(p, r-b), (p+1, b)]:
        if w:
            h = hinges(r, k, size, neg)
            for j in range(12):
                sums[j] += w*(h[1+j+twice//2] + h[1+j+ceil_div(twice, 2)])
    return sums  # Multiply the ordinary hinge by 2r.


@cache
def pair(a, k, m):
    if k == 0 and a <= 30:
        return max(sum(v for z, v in weighted([(dbl, 2), (a-2*dbl, 1)], 52, 30).items()
                       if z+m >= 4) for dbl in range(a//2+1))
    vals = mixed(2, k, a, 2*m, 16 if k else 0)
    return min(C(52, 30-k), min(ceil_div(x, 4*s) for s, x in enumerate(vals, 1)))


def pair_envelope(budget, patterns):
    values = Counter()
    for a in range(min(72, budget)+1):
        for e, x, y, z in product(range(2), range(3), range(3), range(3)):
            cost = a + 8*e + x + y + z
            score = sum(pair(a, len(J), e+w+sum((x, y, z)[i] for i in J))
                        for J, w in patterns)
            values[cost] = max(values[cost], score)
    # Optimize a two-point mixture of costs directly, without a hull scan.
    b = 8*budget
    best = max(36*v for i, v in values.items() if 36*i <= b)
    for i, j in combinations(sorted(values), 2):
        if 36*i < b < 36*j:
            best = max(best, ceil_div((36*j-b)*values[i]+(b-36*i)*values[j], j-i))
    return best


@cache
def higher(r, k, budget, w, cap=36, neg=16):
    hit = C(32, 2) - C(32-r, 2) + C(k, 2) - w - 57
    m = r-1+2*k
    best = 0
    for u in range(budget+1):
        if min(r*cap, budget-u) + min(r*m//2, u) < hit:
            continue
        rows = [(min(cap, max(0, budget-u-i*cap)), min(m, max(0, 2*u-i*m)))
                for i in range(9)]
        types = Counter(tuple(map(sum, zip(*group))) for group in combinations(rows, r))
        total = [0]*12
        for (a, h), count in types.items():
            vals = mixed(r, k, a, 2*w+h, neg if k else 0)
            total = [x + count*y for x, y in zip(total, vals)]
        best = max(best, min(ceil_div(v, 2*r*s) for s, v in enumerate(total, 1)))
    return min(best, C(9, r)*C(52, 32-r-k))


def check_global():
    n = sum(31+b+c+d <= 66+9*(52-d)
            for b, c, d in combinations_with_replacement(range(53), 3))
    assert n == 17746
    direct = weighted([(9, 3), (1, 2), (2, -1)], 52, 28)
    true = sum(v*((28 if z+5 >= 33 else 0) + (56 if z+3 >= 33 else 0))
               for z, v in direct.items())
    bound = higher(3, 1, 107, 0, 10, 3)
    assert (true, bound) == (8143660543200, 124370623104000)
    print("global triples", n, "example", true, "<=", bound)
    peaks = []
    for g in range(4):  # At (16,16,16) each g determines a unique type.
        miss = list(combinations(range(3), 2))[:g]
        patterns = [(J, sum(i in J and j in J for i, j in miss))
                    for k in range(4) for J in combinations(range(3), k)]
        t = 79-g
        pairs = pair_envelope(t, patterns)
        rest = sum(higher(r, len(J), t, w) for J, w in patterns
                   for r in range(3, 10-len(J)))
        peaks.append(LOW+pairs+rest)
    assert max(peaks) == GMAX and 20*GMAX < DEN
    print("global (16,16,16) upper counts by missing auxiliary edges", *peaks)


# Verify each residual transcript's maximizing profile. All reported u are zero.
@cache
def profiles(total, slots, cap):
    if total == 0:
        return 1
    if slots == 0 or cap == 0 or total > slots*cap:
        return 0
    return profiles(total, slots, cap-1) + profiles(total-cap, slots-1, cap)


@cache
def cap_incident(m):
    return max(min(2*m*(d-1), 2*(C(d, 2)+2*(m-d)+C(m-d, 2))) for d in range(1, m-4))


@cache
def label_data(a, w):
    counts = (55-a+w, a-2*w, w)
    labels = {}
    for size in (0, 2, 3, 4):
        for key in combinations_with_replacement(range(3), size):
            left = [v-key.count(i) for i, v in enumerate(counts)]
            if min(left) < 0:
                continue
            law = weighted([(left[1], 1), (left[2], 2)], 55-size, 30-size)
            labels[key] = [law[z-sum(key)] for z in range(4, a+1)]
    # Two unordered edge types. Remove one common label for incident edges.
    edges = [key for key in labels if len(key) == 2]
    types = {3: [], 4: []}
    for e, f in combinations_with_replacement(edges, 2):
        combined = sorted(e+f)
        for drop in [None, *sorted(set(e).intersection(f))]:
            both = combined.copy()
            if drop is not None:
                both.remove(drop)
            if tuple(both) in labels:
                types[len(both)].append((e, f, tuple(both)))
    return labels, types


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


@cache
def coeffs(m, a):
    scale = 100000
    out = set()
    for alpha, beta in product(range(6, 10), range(12, 53, 4)):
        c = []
        for j in range(a-3):
            d = max(0, alpha*m-25*j)
            lam = 25*scale*d//(d*d+beta*m*m)
            assert 0 <= lam <= scale
            b = scale + j*lam
            c.append((b*b, (b-lam)**2 - b*b, lam*lam))
        out.add(tuple(zip(*c)))
    return out


@cache
def square(m, a, w):
    counts, types = label_data(a, w)
    P, h = m*(m-1), cap_incident(m)
    best = C(55, 30)
    for bb, uu, vv in coeffs(m, a):
        base = dot(counts[()], bb)
        value = {key: dot(rows, uu if len(key) == 2 else vv) for key, rows in counts.items()}
        peaks = [max(m*(value[e]+value[f])+2*P*value[z] for e, f, z in types[size])
                 for size in (3, 4)]
        num = 2*P*base + P*peaks[1] + h*max(0, peaks[0]-peaks[1])
        best = min(best, ceil_div(num, 2*P*10**10))
    return best


@cache
def residual_pair(m, a, b):
    if a+b < 4:
        return 0
    if a+b > 24:
        return C(55, 30)
    return max(square(m, a+b, w) for w in range(min(a, b)+1))


@cache
def residual_triple(c, b, a):
    if a+b+c < 30:
        return 0
    law = weighted([(c, 3), (b-c, 2), (a-b, 1)], 55, 29)
    bounds = (ceil_div(sum(v*max(0, z+s-33) for z, v in law.items()), s)
              for s in range(1, 13))
    return min(C(55, 29), min(bounds))


def check_residual():
    rows = (THEORY/"pilot_residual.txt").read_text().splitlines()[1:27]
    assert len(rows) == 26
    total = highest = 0
    for expect, row in enumerate(rows, 6):
        m, h, n, value, u, *path = map(int, row.split())
        assert m == expect and h == cap_incident(m) <= m*(m-1)
        assert n == sum(profiles(m+26-i, 9, 55) for i in range(min(36, m+26)+1))
        assert u == 0 and sum(path) == m+26 and len(path) == 9 and path == sorted(path)
        pairs = sum(residual_pair(m, a, b) for a, b in combinations(path, 2))
        triples = sum(residual_triple(*p) for p in combinations(path, 3))
        assert LOW+pairs+triples == value, m
        total += n
        highest = max(highest, value)
    assert total == 7186182 and highest == RMAX and 20*highest < DEN
    print("residual profiles", total, "reported maximizing profiles checked", len(rows))
    print("residual largest upper count", highest, "slack", DEN-20*highest)


def means(v, n, integer):
    """At each possible total, minimize the average and round down."""
    if integer:
        # A list of exactly n indices can be minimized by discrete convolution.
        row = [0]
        for _ in range(n):
            row = [min(row[s-i]+v[i] for i in range(max(0, s-len(row)+1), min(s, 3)+1))
                   for s in range(len(row)+3)]
        return lambda b: row[min(3*n, max(0, b))]//n
    hull = []
    for j, x in enumerate(v):
        while len(hull) >= 2:
            a, b = hull[-2:]
            if (v[b]-v[a])*(j-b) < (x-v[b])*(b-a):
                break
            hull.pop()
        hull.append(j)

    def lower(b):
        b = min(3*n, max(0, b))
        i, j = next((i, j) for i, j in zip(hull, hull[1:]) if n*j >= b)
        return v[i]+(b-n*i)*(v[j]-v[i])//(n*(j-i))

    return lower


def update(f, integer=False):
    result = {}
    for s in range(47):
        bonus = 10**6*(s >= 27)
        keep, drop, out = [], [], []
        for x in range(4):
            no, yes = ([f[i, min(46, max(0, s+y-x))] for y in range(4)] for i in (0, 1))
            h = 90-2*s+x
            keep.append(means(yes, 26, integer)(h-1))
            drop.append(means(no, 26, integer)(h))
            rest = means(no, 25, integer)
            out.append(min(yes[j]+25*rest(h-j) for j in range(3))//26)
        others = means(keep, 30, integer)
        result[1, s] = bonus+min(drop[x]+30*others(2*s-x) for x in range(3))//31
        result[0, s] = bonus+means(out, 31, integer)(2*s)
    return result


def check_swap():
    f = dict.fromkeys(product(range(2), range(47)), 0)
    for _ in range(80):
        f = update(f)
    g, h = update(f), update(f, integer=True)
    assert all(h[key] >= g[key] for key in f)
    gap = min(g[k]-v for k, v in f.items())
    gap_int = min(h[k]-v for k, v in f.items())
    assert gap == 48650
    risk = Fraction(C(57, 32)*10**6 + 7*C(57, 31)*(10**6-gap), DEN*10**6)
    loose = Fraction(C(57, 32) + 7*C(57, 31), DEN)
    assert risk == Fraction(448317, 8997500) < Fraction(1, 20) < loose
    print("swap gaps, convex hull and integer lists", gap, gap_int)
    print("swap upper risk", risk, "charging all with at most one universal", loose)


def check_order(H, F, marked, cutoff, residual_cap, expected_metrics=None):
    """Form the inversion graph and count all samples by ordinary components."""
    assert sorted(H) == sorted(F) and len(set(F)) == len(F) == 64
    pos = {x: i for i, x in enumerate(F)}
    graph = {x: set() for x in H}
    edges = [(x, y) for x, y in combinations(H, 2) if pos[x] > pos[y]]
    assert len(edges) == 505
    for x, y in edges:
        graph[x].add(y)
        graph[y].add(x)
    degree = {x: len(v) for x, v in graph.items()}
    if expected_metrics:
        variance = sum(v*v for v in degree.values()) - Fraction(1010**2, 64)
        metric = sum((38-degree[x])*(38-degree[y]) for x, y in edges)
        assert (variance, metric) == expected_metrics
    ordinary = set(H)-set(marked)
    assert max(len(graph[x] & ordinary) for x in ordinary) == residual_cap
    if len(marked) == 7:
        assert all(degree[x] == 63 for x in marked)
    if len(marked) == 12:
        assert max(degree.values()) == 48
    if len(marked) == 9 and residual_cap == 1:
        assert min(degree[x] for x in marked) == 59
        assert sum(len(graph[x] & ordinary) for x in ordinary) == 12

    components = []
    rest = ordinary.copy()
    while rest:
        comp = {min(rest)}
        while any(graph[x] & (rest-comp) for x in comp):
            comp |= set().union(*(graph[x] & rest for x in comp))
        rest -= comp
        components.append(sorted(comp))
    vertices = sum(components, [])
    types = Counter()
    for k in range(len(marked)+1):
        for pick in combinations(marked, k):
            inside = sum(y in graph[x] for x, y in combinations(pick, 2))
            types[k, inside, tuple(len(graph[x].intersection(pick)) for x in vertices)] += 1
    total = passed = 0
    for (k, inside, cross), multi in types.items():
        external = dict(zip(vertices, cross))
        hist = Counter({(k, inside): multi})
        for comp in components:
            increments = Counter()
            for b in range(len(comp)+1):
                for choice in combinations(comp, b):
                    cost = sum(external[x] for x in choice)
                    cost += sum(y in graph[x] for x, y in combinations(choice, 2))
                    increments[b, cost] += 1
            nxt = Counter()
            for (a, z), count in hist.items():
                for (b, w), n in increments.items():
                    if a+b <= 32:
                        nxt[a+b, z+w] += count*n
            hist = nxt
        for (a, z), count in hist.items():
            if a == 32:
                total += count
                if z <= cutoff:
                    passed += count
    assert total == DEN
    return passed


def check_examples():
    O, A, B = list(range(52)), list(range(52, 59)), list(range(59, 64))
    H = O[:15]+A+[15]+B+O[16:]
    twelve = check_order(H, O+B[::-1]+A[::-1], A+B, 57, 0, (Fraction(263471, 16), -103750))
    assert twelve <= GMAX
    O, A, B = list(range(1, 56)), list(range(56, 60)), list(range(60, 65))
    H = A+O+B
    F = O[:2]+[64, 3]+B[-2::-1]+O[3:52]+A[::-1]+O[52:]
    lose = check_order(H, F, A+B, 58, 0)
    assert Fraction(lose, DEN) == Fraction(21540077, 408580074) > Fraction(1, 20)
    H = O[:3]+A+[4]+B+O[4:]
    F = O[:4]+[x for i in range(5, 17, 2) for x in (i+1, i)]+O[16:]+B[::-1]+A[::-1]
    six = check_order(H, F, A+B, 57, 1, (Fraction(323855, 16), -264865))
    assert six == 54578428334886051
    H = list(range(64))
    U = H[63:56:-1]
    F = U+[i+j for i in range(0, 52, 4) for j in (3, 2, 1, 0)]+[55, 56, 53, 52, 54]
    swap = check_order(H, F, U, 57, 3, (Fraction(280399, 16), -199654))
    assert Fraction(swap, DEN) <= Fraction(448317, 8997500)
    F = U.copy()
    for width in [5]*8+[2]*5+[1]*7:
        a = len(F)-7
        F.extend(reversed(range(a, a+width)))
    other = check_order(H, F, U, 57, 4, (Fraction(282671, 16), -203530))
    assert other == 68326830543273659 and 20*other < DEN
    print("denominator", DEN, "58 obstruction", lose)
    print("57 passes for twelve marks, six disjoint edges, swap and degree-four boundary",
          twelve, six, swap, other)


def check_sizes():
    # Upper bounds before integer conversions in the C++ programs.
    limit = 2**63
    h = 69*C(52, 26)
    assert max(36*h, 126*h, 2**55, DEN) < limit
    assert 2*18*126*h < 2**127
    assert 72*C(55, 30)+84*C(55, 29)+LOW < limit
    q = C(55, 30)*(22*22+31*44+930)
    num = q*2*930*10**10
    assert q < limit and num < 10**33 < 2**127
    print("global hinge quotient cap", 126*h, "residual square quotient cap", q)
    print("residual square absolute numerator cap", num)


if __name__ == "__main__":
    check_sizes()
    check_global()
    check_residual()
    check_swap()
    check_examples()
