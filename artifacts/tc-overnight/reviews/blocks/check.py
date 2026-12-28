"""Independent exact checks. Run with assertions enabled from the project root."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def components(vertices, graph):
    left = set(vertices)
    while left:
        group = {left.pop()}
        while new := left & set.union(*(graph[u] for u in group)):
            left -= new
            group |= new
        yield group


def visit(graph):
    """Compare marked paths with a high forest test and check oriented witnesses."""
    reject = False
    for part in components(graph, graph):
        a = min(part)
        if all(graph[v] == graph[a] for v in part - graph[a]):
            continue
        high = {v for v in part if len(graph[v]) >= 3}
        low = part - high
        bad = False
        for tree in components(high, graph):
            bad |= sum(len(graph[v] & tree) for v in tree) != 2*(len(tree)-1)
            attached = {v for v in low if graph[v] & tree}
            bad |= any(len(graph[v] & tree) > 1 or graph[v] & attached for v in attached)

        # Remove a possible mark, then enumerate simple paths between its ends.
        paths = []
        for start in part:
            for end in graph[start]:
                todo = [(start,)]
                while todo:
                    path = todo.pop()
                    v = path[-1]
                    if len(path) >= 3 and end in graph[v]:
                        paths.append(path + (end,))
                    for u in (graph[v] & high) - set(path) - {end}:
                        todo.append(path + (u,))
        assert bool(paths) == bad
        if not bad:
            continue
        reject = True
        shortest = min(map(len, paths))
        for path in paths:
            if len(path) != shortest:
                continue
            ring = set(path)
            assert all(len(graph[v] & ring) == 2 for v in path)
            if all(graph[v] - ring - (graph[path[0]] if i % 2 == 0 else set())
                   for i, v in enumerate(path[1:-1], 1)):
                break
        else:
            raise AssertionError("No usable orientation")
    return reject


def graphs():
    counts = []
    for rows, cols in ((3, 3), (3, 4)):
        total = 0
        for mask in range(1 << (rows*cols)):
            graph = {v: set() for v in range(rows + cols)}
            for i in range(rows):
                for j in range(cols):
                    if mask & (1 << (i*cols+j)):
                        graph[i].add(j+rows)
                        graph[j+rows].add(i)
            total += visit(graph)
        counts.append((rows, cols, total))
    for length in (6, 8, 10):
        graph = {v: {(v-1) % length, (v+1) % length} for v in range(length)}
        for v in range(1, length-1):
            graph[v].add(v+length)
            graph[v+length] = {v}
        assert visit(graph)
        graph[2].remove(length+2)
        graph[length+2].clear()
        assert not visit(graph)
    # Split each side of a three-edge path into equal groups.
    for size in (1, 2):
        graph = {v: set() for v in range(4*size)}
        for i in range(2*size):
            for j in range(2*size, 4*size):
                if i < size or j < 3*size:
                    graph[i].add(j)
                    graph[j].add(i)
        assert visit(graph) == (size == 2)
    print("Marked graph checks (rows, columns, rejections)", counts)
    print("Marked cycles with and without an interior branch passed for lengths 6, 8, 10")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True) if x and y)


def transpose(a):
    return list(zip(*a, strict=True))


def mat(a, b):
    columns = transpose(b)
    return [[dot(row, col) for col in columns] for row in a]


def sub(a, b):
    return [[x-y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]


def square(a):
    return sum(dot(row, row) for row in a)


def basis(k):
    return [[int(i == j) for i in range(k)] for j in range(k)]


def reduce_rows(a, width):
    out = [list(map(F, row)) for row in a]
    pivot = 0
    for j in range(width):
        pos = next((i for i in range(pivot, len(out)) if out[i][j]), None)
        if pos is None:
            continue
        out[pivot], out[pos] = out[pos], out[pivot]
        u = out[pivot] = [x/out[pivot][j] for x in out[pivot]]
        for i in range(len(out)):
            if i != pivot and out[i][j]:
                out[i] = [x-out[i][j]*y for x, y in zip(out[i], u, strict=True)]
        pivot += 1
    return pivot, out


def bridge(a, b, l, r):
    aug = [list(x)+list(y) for x, y in zip(a+b, l+transpose(r), strict=True)]
    pivots, out = reduce_rows(aug, 4)
    assert pivots == 4
    return transpose([row[4:] for row in out])


def paths():
    labels = [[[0, 0], [0, 0]], [[0, 1], [0, 0]], [[0, 0], [-2, 0]]]
    a = [[1, 0, 1, 2], [0, 1, 0, 1]]
    b = [[1, 0, 0, 0], [0, 1, 0, 0]]
    c = [[0, 0, 1, 0], [0, 0, 0, 1]]
    count = 0
    for n in (2, 3, 4):
        for targets in product(labels, repeat=n):
            if n == 2:
                chain = [a, bridge(a, b, *targets), b]
            elif n == 3:
                # The particular solution with last two columns zero cannot stack with b.
                left = sub(targets[0], [row[2:] for row in a])
                x = [list(u)+v for u, v in zip(transpose(left), basis(2), strict=True)]
                chain = [a, x, bridge(x, b, *targets[1:]), b]
            else:
                chain = [a, bridge(a, c, *targets[:2]), c, bridge(c, a, *targets[2:]), a]
            for u, v, target in zip(chain[:-1], chain[1:], targets, strict=True):
                assert mat(u, transpose(v)) == target
            count += 1
    print("Zero and nonsymmetric singular label chains passed", count)


def turn(a, b):
    return [F(3*x+4*y, 5) for x, y in zip(a, b, strict=True)]


def proj(rows):
    assert mat(rows, transpose(rows)) == basis(len(rows))
    return mat(transpose(rows), rows)


def corners():
    count = 0
    for d in range(1, 7):
        for k in range(1, 2*d):
            h = min(d, k)
            assert 2*h > k
            frame = basis(k)[:h]+[[0]*k for _ in range(d-h)]
            target = mat(frame, transpose(frame))
            assert reduce_rows(target, d)[0] == h
            for n in (3, 17):
                large = [[x*n for x in row] for row in frame]
                small = [[F(x, n) for x in row] for row in frame]
                assert mat(small, transpose(large)) == target
                assert square(mat(small, transpose(frame))) == F(h, n*n)
                assert square(mat(frame, transpose(large))) == h*n*n
            count += 1
    print("Three-corner limits passed for", count, "dimension pairs")


def projections():
    for d in range(1, 7):
        for k in range(d, 2*d):
            b = 2*d-k
            e = basis(k)
            a = e[:d]
            z = a[:b]+e[d:]
            assert square(mat(a, transpose(z))) == b
            z = a[:b]+[turn(a[i], z[i]) for i in range(b, d)]
            assert square(mat(a, transpose(z))) == b + F(9, 25)*(d-b)
    ranks = []
    for d, s in ((2, 0), (3, 1), (5, 2)):
        k = 2*d+s
        e = basis(k)
        u = e[::-1]
        p1 = proj(e[:d])
        p2 = proj([turn(e[i], e[d+i]) for i in range(d)])
        p3 = proj(u[:d])
        p4 = proj([turn(u[i], u[d+i]) for i in range(d)])
        w = [turn(u[d+i], [-x for x in u[i]]) for i in range(d)]
        p5 = proj([turn(w[i], u[d+s+i]) if i >= d-s else w[i] for i in range(d)])
        assert square(mat(p4, p5)) == 0
        c1, c2, c3, c4 = [sub(e, p) for p in (p1, p2, p3, p4)]
        zero = sub(e, e)
        r12 = proj(e[2*d:]) if s else zero
        r34 = proj(u[2*d:]) if s else zero
        t1, t2, t3 = mat(p1, p2), mat(p2, p3), mat(p3, p4)
        assert square(sub(mat(c1, c2), r12)) == square(t1)
        assert square(sub(mat(c3, c4), r34)) == square(t3)
        approx = sub(mat(r12, p5), sub(zero, mat(mat(c1, p2), mat(r34, p5))))
        rank, _ = reduce_rows(approx, k)
        assert rank == 2*s  # These particular examples use both rank allowances.
        residual = sub(mat(c1, p5), approx)
        errors = [mat(sub(mat(c1, c2), r12), p5), mat(mat(c1, t2), p5),
                  mat(mat(c1, p2), mat(sub(mat(c3, c4), r34), p5))]
        assert sub(sub(residual, errors[0]), errors[1]) == errors[2]
        for error, bound in zip(errors, (t1, t2, t3), strict=True):
            assert square(error) <= square(bound)
        assert square(residual) <= 3*(square(t1)+square(t2)+square(t3))
        ranks.append((d, s, rank))
    print("Intersection tests passed for d=1..6 and d<=k<2d")
    print("Noncommuting projections (d, s, approximation rank)", ranks)


def table():
    text = Path("artifacts/tc-overnight/shared/theory/partial/closedness.md").read_text()
    entries = [row[1:-1].split("|") for row in text.splitlines()
               if row.startswith(("| 1 |", "| 2 |"))]
    draws = [(int(w), x.strip(), y.strip(), z.strip(), int(a), int(b))
             for w, x, y, z, a, b in entries]
    assert len(draws) == 7 and sum(w for w, *_ in draws) == 10
    assert [sum(w for w, x, y, *_ in draws if {x, y} == {str(i), str(i+1)})
            for i in range(4)] == [2, 1, 1, 1]
    return draws


def routing(draws):
    rows = {x: i for i, x in enumerate(sorted({w[1] for w in draws}), 1)}
    columns = {j: i for i, j in enumerate(sorted({v for w in draws for v in w[2:4]}), 1)}
    assert len(rows) == 5 and len(columns) == 7
    trace = set()
    for joint in (False, True):
        for n, (_, x, y, z, a, b) in enumerate(draws, 1):
            multiplier = n if joint else rows[x]
            for j, t in ((y, a), (z, b)):
                private = F(t, multiplier)
                assert multiplier*private == t
                if joint:
                    assert draws[multiplier-1][1:4] == (x, y, z)
                    if b == 1 and j == y:
                        assert private == 0
                        trace.add(j)
                else:
                    assert next(i for i, v in columns.items() if v == columns[j]) == j
                # With free rerouting the first d rows tell the private encoder its bit.
                assert int(private != 0) == t
    assert trace == {"1", "3"}
    print("Literal routing, k=d local collision and free binary rerouting passed")


def scaled_channels(d, k, t, positive=False):
    # Store true factors divided by A. beta=1/A^2 gives rational products and cap tests.
    s, c = F(2*t, t*t+1), F(t*t-1, t*t+1)
    beta = 3*s-4*s**3
    cos3 = 4*c**3-3*c
    assert 0 < beta < 1 and cos3 > 0
    b = max(0, 2*d-k)
    r = min(d, max(0, 2*k-4*d))
    m = d-r-b
    if r == d:
        beta = F(1)
    z = {i: [] for i in "012345sgtfhj"}

    def append(block):
        start = len(z["0"])
        for v, rows in block.items():
            for row in rows:
                z[v].append([0]*offset+list(row)+[0]*(k-offset-len(row)))
        for v in "hj":
            z[v].extend([[0]*k for _ in range(len(z["0"])-start)])

    offset = 0
    for _ in range(b):
        words = dict(zip("012345sgtf", [beta]*4+[0, 1, 1, 1, 1, 0], strict=True))
        append({v: [[w]] for v, w in words.items()})
        offset += 1
    # Use width-five pairs and a possible width-three singleton for the exact part.
    for n in [2]*(r//2)+[1]*(r%2):
        loc = [[0, 1], [3, 4], [2, 1], [0, 4], [2, 3], [0, 1]] if n == 2 else [
            [0], [2], [1], [0], [1], [0]]
        width = 2*n+1
        block = {}
        for v, idx in zip("012345sgtf", [0, 1, 2, 3, 4, 5, 1, 2, 3, 4], strict=True):
            scale = 1 if v in "024st" else beta
            block[v] = [[scale*int(j == a) for j in range(width)] for a in loc[idx]]
        append(block)
        offset += width
    for _ in range(m):
        path = [(1, 0), (0, 1), (-c, s), (-2*s*c, 1-2*c*c), (cos3, -beta), (beta, cos3)]
        if positive:
            path[2:5] = [(-1, 0), (0, -1), (1, 0)]
        words = dict(zip("012345sgtf", path+path[1:5], strict=True))
        append({v: [[x*(beta if v in "1234" else 1) for x in row]] for v, row in words.items()})
        offset += 2
    assert offset == 2*d-b+(r+1)//2 <= k
    for word in z.values():
        assert len(word) == d and all(len(row) == k for row in word)
        for i, row in enumerate(word):
            assert dot(row, row) <= 1 and all(dot(row, v) == 0 for v in word[:i])
    return z, beta, s, b, m


def widths(draws):
    count = 0
    for d in range(1, 7):
        for k in range(d, 2*d+(d+1)//2+2):
            for t in ([5] if k >= 2*d+(d+1)//2 else [5, 47]):
                for positive in ([False, True] if k == 2*d else [False]):
                    z, beta, s, b, m = scaled_channels(d, k, t, positive)
                    loss = [F(0), F(0)]
                    for w, x, y, v, a, c in draws:
                        for j, (label, target) in enumerate(((y, a), (v, c))):
                            err = mat(z[x], transpose(z[label]))
                            for i in range(d):
                                err[i][i] -= beta*target
                            loss[j] += F(w, 10)*square(err)/beta**2
                    if positive:
                        assert loss == [0, d*beta**2/5]
                    else:
                        expected = b*(F(1, 10)+F(2, 5)*beta**2)+F(3*m, 10)*(beta*s)**2
                        assert loss == [expected, 0]
                        if k >= 2*d+(d+1)//2:
                            assert beta == 1 and expected == 0
                    count += 1
    print("Exact losses and operator caps passed", count, "cases for d=1..6")


if __name__ == "__main__":
    graphs()
    paths()
    corners()
    projections()
    draws = table()
    routing(draws)
    widths(draws)
