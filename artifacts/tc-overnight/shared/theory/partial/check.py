"""Finite replays for closedness.md. Run with Python 3.11, assertions enabled."""
from fractions import Fraction as F
from itertools import count, permutations


def components(vertices, adj):
    left = set(vertices)
    while left:
        seen = {left.pop()}
        stack = list(seen)
        while stack:
            fresh = adj[stack.pop()] & left
            seen.update(fresh)
            stack.extend(fresh)
            left -= fresh
        yield seen


def graph(r, c, mask):
    adj = [set() for _ in range(r + c)]
    for i in range(r):
        for j in range(c):
            if mask >> (i * c + j) & 1:
                adj[i].add(r + j)
                adj[r + j].add(i)
    return adj


def tested_vertices(r, adj):
    # Complete components (isolates included) are set aside.
    tested = set()
    for comp in components(range(len(adj)), adj):
        rows = [x for x in comp if x < r]
        if sum(len(adj[x]) for x in rows) < len(rows) * (len(comp) - len(rows)):
            tested.update(comp)
    return tested


def forest_test(adj, high, low):
    labels = {}
    for k, tree in enumerate(components(high, adj)):
        if sum(len(adj[x] & tree) for x in tree) != 2 * (len(tree) - 1):
            return False
        labels.update((x, k) for x in tree)
    for u in low:
        incident = {labels[x] for x in adj[u] & high}
        if len(incident) < len(adj[u] & high):
            return False
        for v in adj[u] & low:
            if any(labels[x] in incident for x in adj[v] & high):
                return False
    return True


def cycles(r, c):
    # Enumerate unoriented simple cycles of the complete graph, shortest first.
    for k in range(2, min(r, c) + 1):
        for a in permutations(range(r), k):
            if a[0] != min(a):
                continue
            for b in permutations(range(c), k):
                if b[0] > b[-1]:
                    continue
                bits = sum(1 << (a[i] * c + j) for i in range(k)
                           for j in (b[i], b[i - 1]))
                cycle = tuple(x for i in range(k) for x in (a[i], b[i] + r))
                yield bits, cycle


def marked_paths(mask, all_cycles, tested, high):
    for bits, cycle in all_cycles:
        if bits & mask != bits or cycle[0] not in tested:
            continue
        for j in range(len(cycle)):
            path = cycle[j:] + cycle[:j]
            if high.issuperset(path[1:-1]):
                yield path
                yield path[::-1]


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def check_completion(r, adj, mask, high, low):
    # One mixed-sign rational table on each passing graph's tested components.
    z, table = {}, {}
    for x in high | low:
        for y in adj[x]:
            table[x, y] = F(((x+1)*(y+1) + mask) % 5 - 2)

    def extend(u, x, shift=1):
        a = z[u]
        t = table[u, x] / dot(a, a)
        z[x] = (t*a[0] - shift*a[1], t*a[1] + shift*a[0])

    def solve(u, x, v):
        a, b = z[u], z[v]
        p, q = table[u, x], table[x, v]
        d = det(a, b)
        assert d
        z[x] = ((p*b[1] - q*a[1])/d, (q*a[0] - p*b[0])/d)

    for tree in components(high, adj):
        previous = list(z.values())
        root = min(tree)
        z[root] = (1, 0)
        stack = [root]
        while stack:
            u = stack.pop()
            for x in (adj[u] & tree) - z.keys():
                extend(u, x)
                stack.append(x)
        # Rational half-angle parameter avoids floating-point decisions.
        for t in count():
            c, s = F(1-t*t, 1+t*t), F(2*t, 1+t*t)
            rotated = {x: (c*z[x][0] - s*z[x][1], s*z[x][0] + c*z[x][1])
                       for x in tree}
            if all(det(a, b) and dot(a, b) for a in previous for b in rotated.values()):
                z.update(rotated)
                break

    for part in components(low, adj):
        exits = [(x, u) for x in part for u in adj[x] & high]
        assert len(exits) <= 2
        if not exits:
            for x in part:
                if x < r:
                    z[x] = (1, x)
            for x in part:
                if x >= r:
                    neighbors = sorted(adj[x])
                    if len(neighbors) == 1:
                        extend(neighbors[0], x)
                    else:
                        solve(neighbors[0], x, neighbors[1])
            continue
        x, u = exits[0]
        chain = [u, x]
        while fresh := (adj[chain[-1]] & part) - {chain[-2]}:
            chain.append(fresh.pop())
        if len(exits) == 1:
            for a, b in zip(chain, chain[1:]):
                extend(a, b)
            continue
        assert chain[-1] == exits[1][0]
        chain.append(exits[1][1])
        while len(chain) > 5:
            extend(chain[0], chain[1])
            chain.pop(0)
        if len(chain) == 3:
            solve(*chain)
        elif len(chain) == 4:
            a, x, y, b = chain
            extend(a, x)
            if not det(z[x], z[b]):
                extend(a, x, shift=2)
            solve(x, y, b)
        else:
            a, x, y, w, b = chain
            z[y] = next((1, i) for i in range(3) if det(z[a], (1, i)) and det(z[b], (1, i)))
            solve(a, x, y)
            solve(y, w, b)
    assert all(dot(z[x], z[y]) == value for (x, y), value in table.items())


def check_obstruction(r, adj, paths):
    size = len(paths[0])
    for path in paths:
        if len(path) > size:
            break
        a, b = path[0], path[-1]
        ring = set(path)
        assert all(len(adj[x] & ring) == 2 for x in path)
        if any(not (adj[x] - ring - adj[a]) for x in path[2:-1:2]):
            continue
        # Each term is (epsilon exponent, vector). Check exact Laurent limits.
        e, f = (1, 0), (0, 1)
        z = {}
        for x in range(len(adj)):
            if x in ring:
                v = e if (x < r) == (a < r) else f
            elif (x < r) == (a < r):
                v = f
            else:
                v = (0, 0) if x in adj[a] else e
            z[x] = [(0, v)]
        z[a] = [(-1, e)]
        z[b] = [(0, f), (1, e)]
        limit = {}
        for x in range(r):
            for y in adj[x]:
                terms = [(i + j, dot(u, v)) for i, u in z[x] for j, v in z[y]]
                assert all(i >= 0 or w == 0 for i, w in terms)
                limit[x, y] = limit[y, x] = sum(w for i, w in terms if i == 0)
        assert limit[a, b] == 1
        assert all(limit[x, y] == 0 for x, y in zip(path, path[1:]))
        assert all(any(limit[x, y] == 1 for y in adj[x] - ring) for x in path[1:-1])
        return
    raise AssertionError('no shortest cycle supplied the promised orientation')


def triangular_masks(r, c):
    # Directly enumerate every pivot ordering in Theorem 2.
    for rows in permutations(range(r)):
        for cols in permutations(range(c), r):
            needed = sum(1 << (i * c + j) for s, j in enumerate(cols) for i in rows[s:])
            full = sum(1 << (i * c + j) for j in cols for i in rows)
            yield needed, full


def exhaustive(r, c):
    all_cycles = list(cycles(r, c))
    triangular = list(triangular_masks(r, c)) if r == 3 else None
    rejected = 0
    for mask in range(1 << (r * c)):
        adj = graph(r, c, mask)
        tested = tested_vertices(r, adj)
        high = {x for x in tested if len(adj[x]) >= 3}
        passed = forest_test(adj, high, tested - high)
        paths = list(marked_paths(mask, all_cycles, tested, high))
        assert passed == (not paths)
        if triangular is not None:
            assert bool(paths) == any(mask & p == p and mask & q != q for p, q in triangular)
        if paths:
            check_obstruction(r, adj, paths)
            rejected += 1
        else:
            check_completion(r, adj, mask, high, tested - high)
    total = 1 << (r * c)
    print(f'{r}x{c}: {total} supports, {total-rejected} pass, {rejected} obstruction certificates')


STATES = [(2, 0, 1, 5, 0, 1), (1, 2, 1, 'g', 0, 1), (1, 2, 3, 'g', 0, 1),
          (1, 4, 3, 5, 0, 0), (1, 4, 'f', 5, 1, 0),
          (2, 's', 1, 'h', 1, 0), (2, 't', 3, 'j', 1, 0)]


def example():
    # Complex multiplication on rational pairs. Orientations are unit vectors.
    def rotate(u, v):
        return (u[0] * v[0] - u[1] * v[1], u[1] * v[0] + u[0] * v[1])

    rows = {i for _, i, *_ in STATES}
    adj = {i: {v for _, x, j, k, _, _ in STATES if i == x for v in (j, k)} for i in rows}
    assert all(len(adj[x] & adj[y]) < 2 for x in rows for y in rows if x != y)
    assert sum(s[0] for s in STATES) == 10
    for d in (4, 10, 100, 1000):
        # phi = 2 atan(1/d), theta = 3 phi < pi/2, A^2 = 1/sin(theta).
        minus_phi = (F(d*d-1, d*d+1), F(-2*d, d*d+1))
        minus_theta = rotate(rotate(minus_phi, minus_phi), minus_phi)
        assert minus_theta[0] > 0 and minus_theta[1] < 0
        a2 = -1 / minus_theta[1]
        for exact_second in (True, False):
            z = {0: (1, 0)}
            for i in range(1, 6):
                z[i] = rotate(z[i-1], (0, 1))
                if exact_second and 2 <= i <= 4:
                    z[i] = rotate(z[i], minus_phi)
                if not exact_second and i == 5:
                    z[i] = rotate(z[i], minus_theta)
            z.update(dict(zip('sgtf', [z[i] for i in range(1, 5)])))
            assert all(dot(u, u) == 1 for u in z.values())
            z['h'] = z['j'] = (0, 0)
            power = {x: (-1 if x in (1, 2, 3, 4) else 1) for x in z}

            def product(i, j):
                return dot(z[i], z[j]) * a2**((power[i] + power[j]) // 2)

            l1 = sum(F(w, 10) * (product(i, j) - u)**2 for w, i, j, _, u, _ in STATES)
            l2 = sum(F(w, 10) * (product(i, k) - v)**2 for w, i, _, k, _, v in STATES)
            if exact_second:
                assert l2 == 0 and l1 == F(3, 10) * (minus_phi[1] / a2)**2
                print(f'd={d}: exact L2=0, A^8 L1={float(a2**4 * l1):.12f}')
            else:
                assert l1 == 0 and l2 == 1 / (5 * a2**2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    exhaustive(4, 4)
    exhaustive(3, 5)
    example()
