"""Independent rational corner checks. Run with python3.11 -B audit.py."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

ZERO = F(0)
ONE = F(1)
HALF = F(1, 2)
FAIR = (HALF, HALF)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), ZERO)


def mean(p, points):
    return tuple(dot(p, values) for values in zip(*points))


class Marginals:
    """Small full joint LP. Basic initial law couples all quantiles.

    In order of increasing marginal thresholds, each indicator I_j of
    crossing threshold j has known expectation. The differences I_j-I_{j+1},
    including the endpoints 1 and 0, have identity columns on the initial
    quantile path. Every solved LP checks explicit primal and dual witnesses
    on the *original* atoms with exact arithmetic.
    """

    def __init__(self, laws):
        self.laws = laws
        assert all(sum(p) == 1 and min(p) >= 0 for p in laws)
        self.atoms = list(product(*(range(len(p)) for p in laws)))
        thresholds = sorted((sum(p[:k]), i, k) for i, p in enumerate(laws)
                            for k in range(1, len(p)))
        cuts = [ZERO] + [v for v, _, _ in thresholds] + [ONE]
        self.rhs = [b-a for a, b in zip(cuts, cuts[1:])]
        self.coords = []
        for atom in self.atoms:
            seq = [ONE] + [F(atom[i] >= k) for _, i, k in thresholds] + [ZERO]
            self.coords.append([a-b for a, b in zip(seq, seq[1:])])
        self.thresholds = thresholds
        self.initial = [self.coords.index([F(j == i) for j in range(len(self.rhs))])
                        for i in range(len(self.rhs))]

    def verify(self, probabilities):
        assert sum(probabilities) == 1 and min(probabilities) >= 0
        for i, law in enumerate(self.laws):
            for j, q in enumerate(law):
                assert sum(p for x, p in zip(self.atoms, probabilities) if x[i] == j) == q

    def solve(self, costs):
        # Bland pivots. The optimal dual is read off at the initial identity columns.
        obj = list(map(F, costs))
        assert len(obj) == len(self.atoms)
        basis = self.initial.copy()
        rows = [list(r) + [b] for r, b in zip(zip(*self.coords), self.rhs)]
        for _ in range(1000):
            c = [obj[i] for i in basis]
            gap = [v-dot(c, a) for v, a in zip(obj, zip(*rows))]
            j = next((i for i, g in enumerate(gap) if g < 0), None)
            if j is None:
                break
            _, _, out = min((row[-1]/row[j], basis[i], i) for i, row in enumerate(rows)
                            if row[j] > 0)
            pivot = [v/rows[out][j] for v in rows[out]]
            for i, row in enumerate(rows):
                if i != out and row[j]:
                    rows[i] = [a-row[j]*b for a, b in zip(row, pivot)]
            rows[out], basis[out] = pivot, j
        else:
            raise RuntimeError('pivot cap')
        prob = [ZERO]*len(obj)
        for i, row in zip(basis, rows):
            prob[i] = row[-1]
        self.verify(prob)
        dual = [obj[i]-gap[i] for i in self.initial]
        assert all(dot(dual, a) <= v for a, v in zip(self.coords, obj))
        assert dot(dual, self.rhs) == dot(prob, obj)
        self.prices = {(i,k): dual[h+1]-dual[h]
                       for h, (_,i,k) in enumerate(self.thresholds)}
        return dot(prob, obj), prob


def lower(points):
    # Keep strictly efficient corners, in increasing D2 order.
    out = []
    for x, y in sorted(set(points)):
        if out and y >= out[-1][1]:
            continue
        while len(out) > 1:
            u, v = out[-2]
            a, b = out[-1]
            if (a-u)*(y-b) > (b-v)*(x-a):
                break
            out.pop()
        out.append((x, y))
    return out


def support_check(lp, costs, vertices):
    # Costs stored as (D2,D1). Strictly positive edge directions plus the axes.
    directions = [(0, 1), (1, 0)]
    directions.extend((v-y, x-u) for (u, v), (x, y) in zip(vertices, vertices[1:]))
    for direction in directions:
        value, _ = lp.solve([dot(direction, p) for p in costs])
        assert value == min(dot(direction, p) for p in vertices)


def roots(c):
    # Switches of alternating sums, enumerating simple directed cycles.
    result = set()
    for h in range(2, min(len(c), 4)+1):
        for us in permutations(range(len(c)), h):
            for zs in permutations(range(4), h):
                a, b = [sum(c[u][z][t]-c[us[i-1]][z][t] for i, (u, z)
                             in enumerate(zip(us, zs))) for t in (0, 1)]
                if a*b < 0:
                    result.add(a/(a-b))
    return result


def price_lines(p, c, s):
    # State order 00,01,10,11 with fair column bits. A full-rank
    # price intersection is equivalent to a labeled spanning tree.
    table = [[(1-s)*a+s*b for a, b in row] for row in c]
    slopes = {}
    for edges in combinations(combinations(range(4), 2), 3):
        for labels in product(range(len(p)), repeat=3):
            y = {0: ZERO}
            for _ in range(3):
                for (z, w), u in zip(edges, labels):
                    d = table[u][z]-table[u][w]
                    if z in y:
                        y[w] = y[z]-d
                    elif w in y:
                        y[z] = y[w]+d
            if len(y) < 4:
                continue
            intercept = (y[1]+y[2])/2 + dot(p, [min(row[z]-y[z] for z in y)
                                                for row in table])
            slope = y[0]-y[1]-y[2]+y[3]
            slopes[slope] = max(slopes.get(slope, intercept), intercept)
    return list(slopes.items())


def envelope(lines, q):
    return max(a*q+b for a, b in lines)


def envelope_knots(lines):
    for (a, b), (c, d) in combinations(lines, 2):
        q = (d-b)/(a-c)
        if 0 < q < HALF and a*q+b == envelope(lines, q):
            yield q


def polynomial_case():
    # Each block uses the full ternary 4-coordinate grid, clipped at 1.
    # An upper rounding at a coordinate uses the same threshold throughout
    # that block. The first row has three positive words.
    source = [(HALF, F(23,16), F(17,16), F(1,32)),
              (HALF, F(3,2), F(11,8), 0),
              (F(1,4), F(45,32), F(45,32), 0)]
    words = [[(0,1,1,0), (1,1,1,0), (1,1,1,1)],
             [(0,1,1,0), (1,1,1,0)],
             [(0,1,1,0), (1,1,1,0)]]
    laws = [(HALF, F(15,32), F(1,32)), FAIR, (F(3,4), F(1,4))]
    for p, w, raw in zip(laws, words, source):
        assert mean(p, w) == tuple(min(ONE, v) for v in raw)
    v1 = [(y, 1, 0, 1) for y in (0, 1)]
    v2 = [(y, 0, 1, -1) for y in (0, 1)]
    def loss(i, u, w, y):
        return (dot(words[i][u], w[y])-dot(source[i], mean(FAIR, w)))**2
    joint = Marginals(laws+[FAIR, FAIR])
    costs = [tuple(sum(loss(i, x[i], w, x[t]) for i in range(len(laws)))
                   for w, t in [(v2, -1), (v1, -2)]) for x in joint.atoms]
    tables = [[[(loss(i, u, v2, w), loss(i, u, v1, v))
                for v, w in product(range(2), repeat=2)]
               for u in range(len(p))] for i, p in enumerate(laws)]
    cuts = sorted({ZERO, ONE}.union(*(roots(c) for c in tables)))
    endpoints = {s: [price_lines(p, c, s) for p, c in zip(laws, tables)] for s in cuts}
    candidates = set()
    knots = set()
    for left, right in zip(cuts, cuts[1:]):
        s = (left+right)/2
        grids = {ZERO, HALF}
        for lines in endpoints[left]+endpoints[right]:
            grids.update(envelope_knots(lines))
        knots.update(grids)
        for q in grids:
            gamma = (q, HALF-q, HALF-q, q)
            plans = []
            for p, c in zip(laws, tables):
                row_lp = Marginals([p, gamma])
                _, plan = row_lp.solve([(1-s)*c[u][z][0]+s*c[u][z][1]
                                        for u, z in row_lp.atoms])
                plans.append(dict(zip(row_lp.atoms, plan)))
            glued = []
            for x in joint.atoms:
                z = 2*x[-2]+x[-1]
                mass = gamma[z]
                if mass:
                    for i, plan in enumerate(plans):
                        mass *= plan[x[i], z]/gamma[z]
                glued.append(mass)
            joint.verify(glued)
            point = mean(glued, costs)
            for t in (left, right):
                assert dot((1-t,t), point) == sum(envelope(lines, q) for lines in endpoints[t])
            candidates.add(point)
    vertices = lower(candidates)
    support_check(joint, costs, vertices)
    assert len(vertices) >= 3
    print(f"Finite clipped vector law. {len(joint.atoms)} atoms, {len(cuts)-1} direction intervals, "
          f"{len(knots)} distinct q knots including endpoints, {len(vertices)-1} efficient segments.")
    print("Exact (D2,D1) vertices", ' '.join(f"({x},{y})" for x,y in vertices))


def obstruction():
    # 2x3 input supports. Test all proper subfamilies on the joint LP.
    a, b = F(1,2), F(1,3)
    e = F(1,48)
    rows = [({0}, {0}, a*b+e), ({0}, {1}, a*b+e),
            ({1}, {0,1}, a*(1-b)-F(3,2)*e)]
    for n in range(4):
        for subset in combinations(rows, n):
            lp = Marginals([(1-p, p) for _, _, p in subset]+[FAIR, (b,b,b)])
            targets = [[r[2]*(1-len(r[t])*q) for r in subset] for t,q in enumerate([a,b])]
            baselines = tuple(dot(v, v) for v in targets)
            costs = [tuple(sum((x[i]*int(x[t-2] not in row[t])-targets[t][i])**2
                               for i, row in enumerate(subset))
                           for t in (0,1)) for x in lp.atoms]
            for t in (0,1):
                opt, _ = lp.solve([c[t] for c in costs])
                assert opt == baselines[t]
            if n < 3:
                assert lp.solve([sum(c) for c in costs])[0] == sum(baselines)
            else:
                excess = tuple((1-2*max(v))*e/2 for v in targets)
                lam = excess[0]/excess[1]
                assert lp.solve([c[0]+lam*c[1] for c in costs])[0] == (
                    baselines[0]+lam*baselines[1]+excess[0])
                for t, w in enumerate((2*lam,lam/2)):
                    _, p = lp.solve([c[0]+w*c[1] for c in costs])
                    assert mean(p, costs) == tuple(baselines[i]+(excess[i] if t == i else 0)
                                                   for i in (0,1))
                print("2x3 obstruction. All 7 proper subsets compatible. Full excess endpoints",
                      *(str(v) for v in excess))


def column_scope():
    # A=1/2, B1=(1/2,1/2), B2=(1/2). A full block law can force
    # incompatible column decisions, even when every coefficient is fair.
    full = Marginals([FAIR]*3)
    free = Marginals([FAIR]*4)
    def costs(x, v, w, y):
        return ((x*v-F(1,4))**2+(x*w-F(1,4))**2, (x*y-F(1,4))**2)
    for law, values, target in [(full, [costs(x,v,1-v,y) for x,v,y in full.atoms], F(3,8)),
                                (free, [costs(*a) for a in free.atoms], F(1,8))]:
        _, p = law.solve([sum(c) for c in values])
        assert mean(p, values) == (target, F(1,16))
        assert law.solve([v[0] for v in values])[0] == target
    print("Same scalar marginals at D2=1/16. D1=3/8 with anticorrelated first block, "
          "D1=1/8 with free columns.")


def many_columns():
    # Three 2-channel rows, three distinct columns. Only scalar marginals
    # prescribed. Test the flow reconstruction and Bellman dual against
    # the full joint LP. Test merged prefixes using a second full-support law.
    from collections import defaultdict
    A = [(F(1,4), F(3,4)), (F(1,4), F(3,4)), (F(3,4), ONE)]
    B = [(F(1,4), ONE), (F(3,4), ZERO), (ONE, F(3,4))]
    weights = (ONE, ONE, F(3,2))
    source = [v for row in A+B for v in row]
    lp = Marginals([(1-x,x) if 0 < x < 1 else (ONE,) for x in source])
    words = [list(product(*((0,1) if 0<x<1 else (x,) for x in row))) for row in A+B]
    def decode(atom):
        values = [int(v) if v in (0,1) else x for x, v in zip(atom,source)]
        return tuple(zip(values[::2], values[1::2]))
    def risks(atom):
        decoded = decode(atom)
        return tuple(sum((dot(u, v)-dot(a, b))**2 for a, u in zip(A, decoded[:3]))
                     for b, v in zip(B, decoded[3:]))
    costs = [risks(a) for a in lp.atoms]
    value, optimum = lp.solve([dot(weights,c) for c in costs])
    prices = [lp.prices.get((i,1), ZERO) for i in range(len(source))]
    def advance(z, i, u):
        x,y = u
        a,b = A[i]
        return tuple(v+d for v,d in zip(z, (x*x,x*y,y*y,x*a,x*b,y*a,y*b)))
    initial = (ZERO,)*7
    def reconstruct(law):
        lp.verify(law)
        edges = [defaultdict(F) for _ in A]
        layers = [defaultdict(F) for _ in range(4)]
        tabs = [defaultdict(F) for _ in B]
        for atom,p in zip(lp.atoms,law):
            if not p:
                continue
            decoded = decode(atom)
            z = initial
            for i,u in enumerate(decoded[:3]):
                layers[i][z] += p
                edges[i][z,u] += p
                z = advance(z,i,u)
            layers[3][z] += p
            for j,v in enumerate(decoded[3:]):
                tabs[j][z,v] += p
        def probability(atom):
            path = ONE
            decoded = decode(atom)
            z = initial
            for i,u in enumerate(decoded[:3]):
                path *= edges[i][z,u]/layers[i][z]
                if not path:
                    return ZERO
                z = advance(z,i,u)
            for j,v in enumerate(decoded[3:]):
                path *= tabs[j][z,v]/layers[-1][z]
            return path
        reconstructed = [probability(a) for a in lp.atoms]
        lp.verify(reconstructed)
        assert mean(reconstructed,costs) == mean(law,costs)
        return reconstructed
    assert dot(weights, mean(reconstruct(optimum),costs)) == value
    independent = [prod(p[i] for p,i in zip(lp.laws,x)) for x in lp.atoms]
    eps = min(independent)/4
    mixed = [p+eps*((-1)**(x[0]+x[4])+(-1)**(x[6]+x[8]))
             for p,x in zip(independent,lp.atoms)]
    assert min(mixed) > 0 and reconstruct(mixed) != mixed
    all_states = [{initial}]
    for i in range(3):
        all_states.append({advance(z,i,u) for z in all_states[-1] for u in words[i]})
    def entry(z,j,v):
        g,h,k,d,e,f,r = z
        x,y = v
        u,w = B[j]
        const = sum(dot(a,B[j])**2 for a in A)
        return x*x*g+2*x*y*h+y*y*k-2*(x*(d*u+e*w)+y*(f*u+r*w))+const
    for atom,target in zip(lp.atoms,costs):
        z = initial
        decoded = decode(atom)
        for i,u in enumerate(decoded[:3]):
            z = advance(z,i,u)
        assert tuple(entry(z,j,v) for j,v in enumerate(decoded[3:])) == target
    def price(i, v):
        return dot(prices[2*i:2*i+2],v)
    val = {z:sum(min(weights[j]*entry(z,j,v)-price(j+3,v) for v in words[j+3])
                 for j in range(3)) for z in all_states[3]}
    for i in (2,1,0):
        val = {z:min(val[advance(z,i,u)]-price(i,u) for u in words[i])
               for z in all_states[i]}
    assert val[initial]+dot(prices,source) == value
    print("Full support. Merging histories changes the joint law but preserves marginals and both losses.")
    print(f"Three distinct 2-channel columns, {len(lp.atoms)} joint atoms, "
          f"{len(all_states[3])} reachable terminal states, D1+3D2/2={value}. "
          "Flow reconstruction, original LP dual and backward dual agree.")


if __name__ == '__main__':
    polynomial_case()
    obstruction()
    column_scope()
    many_columns()
