"""Exact graph test for fixed scalar assignments, including leading constants.

An event is (positive rational mass, (weight ID, private IDs...), (targets...)).
IDs in separate fields can coincide. The checker accepts non-negative integers
for IDs and int or Fraction data. Use ordinary Python with assertions enabled.
"""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import product


def analyze(events):
    edges = {}
    weight = defaultdict(F)
    graph = defaultdict(list)
    m = len(events[0][2])
    vertices = set()
    assert m > 0 and sum(e[0] for e in events) == 1
    for mass, ids, z in events:
        assert isinstance(mass, (int, F)) and mass > 0
        assert len(z) == m and len(ids) == m+1
        assert all(isinstance(t, (int, F)) for t in z)
        assert all(type(i) is int and i >= 0 for i in ids)
        left = (0, ids[0])
        for t, target in enumerate(z, 1):
            right = (t, ids[t])
            vertices.update([left, right])
            pair = left, right
            if pair in edges and edges[pair] != target:
                return {"failure":"labels"}
            weight[pair] += mass
            if pair not in edges:
                edges[pair] = F(target)
                if target:
                    graph[left].append((right, F(target)))
                    graph[right].append((left, F(target)))
    root, factors, alpha, beta = {}, {}, {}, {}
    for x in graph:
        if x in root:
            continue
        assert x[0] == 0
        root[x] = x
        factors[x] = F(1)
        alpha[x] = beta[x] = F(0)
        todo = [x]
        while todo:
            u = todo.pop()
            norm = alpha if u[0] == 0 else beta
            norm[x] = max(norm[x], abs(factors[u]))
            for v, z in graph[u]:
                if v in factors:
                    if factors[v]*factors[u] != z:
                        return {"failure":"cycle label"}
                    continue
                root[v] = x
                factors[v] = z / factors[u]
                todo.append(v)
    arrows, degree = defaultdict(list), {c:0 for c in alpha}
    costs = [F(0)] * m
    for (u, v), z in edges.items():
        if z or u not in root or v not in root:
            continue
        c, d = root[u], root[v]
        arrows[c].append(d)
        degree[d] += 1
        costs[v[0]-1] += weight[u,v] * (factors[u]*beta[c]*alpha[d]*factors[v])**2
    ready = deque(c for c in degree if degree[c] == 0)
    depth = {c:0 for c in degree}
    while ready:
        u = ready.popleft()
        for v in arrows[u]:
            depth[v] = max(depth[v], depth[u]+1)
            degree[v] -= 1
            if degree[v] == 0:
                ready.append(v)
    if any(degree.values()):
        return {"failure":"scale cycle"}
    height = max(depth.values(), default=0)
    return dict(height=height, factors=factors, root=root, alpha=alpha, beta=beta, depth=depth,
                leading=tuple(costs) if height <= 1 else None, vertices=vertices)


def realize(result, base):
    """Use cap base^max(1,height) for exact rational powers."""
    h = result["height"]
    scale = {}
    for c, d in result["depth"].items():
        factor = 1
        if h and d == 0:
            factor = result["beta"][c]
        if h and d == h:
            factor = 1/result["alpha"][c]
        scale[c] = factor * F(base)**(2*d-h)
    words = {}
    cap = base**max(1,h)
    for v in result["vertices"]:
        z = result["factors"].get(v, F(0))
        if z:
            s = scale[result["root"][v]]
            z *= 1/s if v[0] else s
        assert abs(z) <= cap, "choose a larger cap"
        words[v] = z
    return words, cap


def loss(events, words):
    return tuple(sum(mass*(words[0,ids[0]]*words[t+1,ids[t+1]]-z[t])**2
                     for mass, ids, z in events) for t in range(len(events[0][2])))


def one_bit(joint):
    source = [(0,2,0), (1,4,0), (4,2,1), (4,2,2)]
    labels = [(x*y, x*z) for x, y, z in source]
    keys = [[(t, i if joint else val) for t, val in enumerate(row)]
            for i, row in enumerate(source)]
    keys_flat = sorted({k for row in keys for k in row})
    feasible = defaultdict(int)
    failed = defaultdict(int)
    total = 0
    for values in product(range(2), repeat=len(keys_flat)):
        table = dict(zip(keys_flat, values))
        events = [(F(1,4), tuple(table[k] for k in row), z) for row,z in zip(keys,labels)]
        result = analyze(events)
        total += 1
        if "failure" in result:
            failed[result["failure"]] += 1
            continue
        assert result["height"] == 1
        feasible[result["leading"]] += 1
        for base in (16, 32):
            words, cap = realize(result, base)
            assert tuple(v*cap**4 for v in loss(events,words)) == result["leading"]
    print("joint" if joint else "local", total, sum(feasible.values()), "passing")
    for v, count in sorted(feasible.items()):
        print(*v, count)
    return feasible

def small():
    def single(triples):
        return analyze([(F(1, len(triples)), (i,j), (z,)) for i,j,z in triples])

    assert single([(1,0,0),(1,0,5)])["failure"] == "labels"
    assert single([(1,1,1),(1,2,-1),(2,1,2),(2,2,2)])["failure"] == "cycle label"
    assert single([(0,0,1),(1,1,-1),(0,1,0),(1,0,0)])["failure"] == "scale cycle"
    assert single([(0,0,1),(0,1,0),(1,1,-1),(1,0,-2)])["failure"] == "scale cycle"
    assert single([(1,1,-1),(1,2,-2),(2,1,3),(2,2,6)])["height"] == 0
    assert single([(1,1,0),(1,2,0)])["height"] == 0
    for h in range(1,9):
        prob = F(1, 2*h+1)
        events = [(prob, (i,i), (1,)) for i in range(h+1)]
        events += [(prob, (i,i+1), (0,)) for i in range(h)]
        result = analyze(events)
        assert result["height"] == h
        for base in [2, 5, 25]:
            words, cap = realize(result, base)
            assert cap == base**h and loss(events, words) == (h*prob/base**4,)
    print("conflicts, cycles, a signed rectangle, all-zero table, chains 1 to 8")


if __name__ == "__main__":
    small()
    one_bit(False)
    one_bit(True)
