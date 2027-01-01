"""python3 -B artifacts/hs-flags/rounds_check.py

decode() has only scalar access and charges repeated reads, too. Fixture
construction and independent checks are outside the decoder's probe count.
"""

from math import isqrt
from random import Random


def regular(n, i, j):
    sign = 1
    while n > 1:
        if i % 4 == j % 4:
            sign = -sign
        i, j, n = i // 4, j // 4, n // 4
    return sign


def walsh(x):
    y = x.copy()
    d = 1
    while d < len(y):
        for a in range(0, len(y), 2*d):
            for i in range(a, a+d):
                y[i], y[i+d] = y[i]+y[i+d], y[i]-y[i+d]
        d *= 2
    return y


def four(x):
    total = sum(x)
    return [total - 2*v for v in x]


def label(z):
    """Pack the unit columns relative to the first sign."""
    return sum((s != z[0]) << k for k, s in enumerate(z[1:]))


class Node:
    def __init__(self, rows, offset, stride, layout):
        self.rows, self.n = rows, len(rows)
        self.offset, self.stride, self.layout = offset, stride, layout
        units = [1 << b for b in range(self.n.bit_length()-1)]
        self.cols = [0, *units]
        if layout:
            self.cols.insert(3, 3)  # include all four e values
        self.wires = [None] * self.n

    def wire(self, start, i, z, ref):
        ratio = [s*t for s, t in zip(z, ref)]
        k = start + label(ratio)
        assert self.wires[k] is None
        self.wires[k] = i, ratio[0]

    def learn(self, replies):
        samples = [[s*next(replies) for _ in self.cols] for _, s in self.rows]
        if not self.layout:
            self.base = [regular(self.n, 0, j) for j in range(self.n)]
            ref = [self.base[j] for j in self.cols]
            for i, z in enumerate(samples):
                self.wire(0, i, z, ref)
            return []

        self.p, self.h = p, h = self.layout[0]
        assert self.n == 4*p*h
        split = 4 + (h.bit_length()-1)  # e values, then j units, then c units
        reps = [None] * (4*h)
        for i, z in enumerate(samples):
            w = z[:4].index(-sum(z[:4]) // 2)
            g = w*h + label([z[0], *z[4:split]])
            if reps[g] is None:
                reps[g] = i
            ref = samples[reps[g]]
            self.wire(g*p, i, [z[0], *z[split:]], [ref[0], *ref[split:]])

        self.children = []
        for w in range(4):
            rows = []
            for i in reps[w*h:(w+1)*h]:
                r, s = self.rows[i]
                rows.append((r, s*regular(4, w, 0)))
            for c in range(p):
                off = self.offset + self.stride*4*h*c
                layout = self.layout[1:] if w == 3 else ()
                self.children.append(Node(rows, off, 4*self.stride, layout))
        return self.children

    def apply(self, x, transpose=False):
        if transpose:
            x = [s*x[i] for i, s in self.wires]
        if not self.layout:
            def diagonal(v):
                return [s*t for s, t in zip(self.base, v)]
            y = diagonal(walsh(x)) if transpose else walsh(diagonal(x))
        else:
            p, h = self.p, self.h
            if transpose:
                z = [walsh(x[i:i+p]) for i in range(0, self.n, p)]
                u = [self.children[w*p+c].apply([z[w*h+a][c] for a in range(h)], True)
                     for w in range(4) for c in range(p)]
                y = [v for c in range(p) for j in range(h)
                     for v in four([u[w*p+c][j] for w in range(4)])]
            else:
                z = [four(x[i:i+4]) for i in range(0, self.n, 4)]
                u = [self.children[w*p+c].apply([z[c*h+j][w] for j in range(h)])
                     for w in range(4) for c in range(p)]
                y = [v for w in range(4) for a in range(h)
                     for v in walsh([u[w*p+c][a] for c in range(p)])]
        if transpose:
            return y
        out = [0] * self.n
        for (i, s), v in zip(self.wires, y):
            out[i] = s*v
        return out


def decode(n, layout, read):
    root = Node([(i, 1) for i in range(n)], 0, 1, layout)
    level, trace = [root], []
    while level:
        addresses = [(i, node.offset + node.stride*j)
                     for node in level for i, _ in node.rows for j in node.cols]
        values = [read(i, j) for i, j in addresses]
        trace.append((addresses, values))
        replies = iter(values)
        level = [child for node in level for child in node.learn(replies)]
        assert next(replies, None) is None
    return root, trace


def defects(root):
    n = root.n
    return tuple({i: v-isqrt(n) for i, v in enumerate(root.apply([1]*n, t))
                  if v != isqrt(n)} for t in (False, True))


# Fixtures use literal tensor entries, independent of the recovered wires.
def table(rows, p, h, blocks):
    def read(i, col):
        w, a, b, sign = rows[i]
        c, t = divmod(col, 4*h)
        j, e = divmod(t, 4)
        v = blocks[w, c](a, j) if (w, c) in blocks else regular(h, a, j)
        return sign * regular(4, w, e) * regular(p, b, c) * v
    return read


def hide(rng, p, h, queries):
    buckets = [[] for _ in range(p)]
    for i, j in queries:
        buckets[j // (4*h)].append(i)
    c = min(reversed(range(p)), key=lambda c: len(buckets[c]))
    forbidden = set(buckets[c])
    free = [i for i in range(4*p*h) if i not in forbidden]
    rng.shuffle(free)
    rest = free[p*h:] + sorted(forbidden)
    rng.shuffle(rest)
    rows = [None] * (4*p*h)
    for k, i in enumerate(rest + free[:p*h]):
        rows[i] = k // (p*h), k // p % h, k % p, 1
    assert all(rows[i][0] != 3 for i in forbidden)
    return rows, c


def check_pair():
    rng = Random(4096)
    # Budget 4096. Learn some w labels, then probe every inner c on
    # 32 rows known to enter the outer w=3 branch.
    first = [(i, e) for i in range(256) for e in range(4)]
    first += [(256+i, c*1024) for c, count in [(1, 384), (2, 384), (3, 256)]
              for i in range(count)]
    rows, c = hide(rng, 4, 256, first)
    assert c == 3
    partial = table(rows, 4, 256, {(3, c): None})  # a premature read would fail
    answers = [partial(*q) for q in first]
    picks = [i for i in range(256) if answers[4*i] != answers[4*i+3]
             and answers[4*i] == answers[4*i+1] == answers[4*i+2]]
    second = [(i, 3072+16*k) for i in picks[:32] for k in range(64)]
    assert len(first) == len(second) == 2048
    assert all(rows[i][0] == 3 for i, _ in second)
    projected = [(rows[i][1], j//4 % 256) for i, j in second]
    inner, d = hide(rng, 64, 1, projected)
    assert d == 63

    def complete(s):
        child = table(inner, 64, 1, {(3, d): lambda i, j: s})
        return table(rows, 4, 256, {(3, c): child})

    A, B = complete(1), complete(-1)
    assert [A(*q) for q in first] == answers == [B(*q) for q in first]
    assert all(A(*q) == B(*q) for q in second)
    print("budgeted probe batches agree", [len(first), len(second)])

    layout = [(4, 256), (64, 1)]
    # New experiment, no 4096-read cap. All four w=3 children are
    # decoded recursively, including the three ordinary tensors.
    F, left = decode(4096, layout, A)
    G, right = decode(4096, layout, B)
    counts = [len(q) for q, _ in left]
    assert counts == [len(q) for q, _ in right] == [57344, 37888, 1024]
    assert left[:2] == right[:2] and left[2][0] == right[2][0]
    assert sum(x != y for x, y in zip(left[2][1], right[2][1])) == 1
    print("decoder probes per branch", counts, sum(counts), "first difference in batch 3")

    I = [i for i, (w, a, _, _) in enumerate(rows) if w == 3 and inner[a][0] == 3]
    J = [j for j in range(4096) if j//1024 == c and j//16 % 64 == d]
    assert (len(I), len(J)) == (256, 16)
    u = {i: A(i, J[0]) for i in I}
    v = {j: A(I[0], j)*u[I[0]] for j in J}
    assert all(A(i, j) == u[i]*v[j] == -B(i, j) for i in I for j in J)
    assert defects(F) == ({}, {})
    dr, dc = defects(G)
    U, V = sum(u.values()), sum(v.values())
    assert dr == {i: -2*s*V for i, s in u.items()}
    assert dc == {j: -2*t*U for j, t in v.items()}
    # Compare both directions against literal entries on sparse inputs.
    x = [0]*4096
    x[0], x[1134], x[I[-1]], x[J[-1]] = 1, -3, 4, 7
    terms = [(i, s) for i, s in enumerate(x) if s]
    assert G.apply(x) == [sum(s*B(i, j) for j, s in terms) for i in range(4096)]
    assert G.apply(x, True) == [sum(s*B(i, j) for i, s in terms) for j in range(4096)]
    print("recovered switch", len(dr), "x", len(dc))


def check_small():
    rng = Random(64)
    rows = [(w, a, b, rng.choice([-1, 1])) for w in range(4)
            for a in range(4) for b in range(4)]
    rng.shuffle(rows)
    blocks = {}
    for w in range(4):
        for c in range(4):
            perm = rng.sample(range(4), 4)
            signs = rng.choices([-1, 1], k=4)
            blocks[w, c] = lambda i, j, p=perm, s=signs: s[i]*regular(4, p[i], j)
    signed = table(rows, 4, 4, blocks)
    plain = [(w, a, b, 1) for w, a, b, _ in rows]
    switched = table(plain, 4, 4, {(3, 1): lambda i, j: (-1)**(i == 2)*regular(4, i, j)})
    for read in (signed, switched):
        root, trace = decode(64, [(4, 4)], read)
        assert [len(q) for q, _ in trace] == [512, 192]
        for i in range(64):
            unit = [int(j == i) for j in range(64)]
            assert root.apply(unit) == [read(j, i) for j in range(64)]
            assert root.apply(unit, True) == [read(i, j) for j in range(64)]
    dr, dc = defects(root)
    assert sorted(map(abs, dr.values())) == [8]*4
    assert sorted(map(abs, dc.values())) == [4]*16

    def balanced(i, j):
        return regular(4, i, j)*(-1)**(i < 2 and j < 2)

    root, _ = decode(4, [], balanced)
    assert defects(root) == ({}, {})
    print("dense products at 64 and balanced switch at 4 passed")


if __name__ == "__main__":
    check_small()
    check_pair()
