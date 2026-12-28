"""Independent rational checks of the four-state law. Python 3.11, stdlib only."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod

# Matrices are pairs of columns. Draw order is L1, L2, H1, H2.
states = range(4)
bits = (0, 1)
basis = ((1, 0), (0, 1))
g, z = (1, 1), (1, 2)
s0, s1 = (g, z), (g, (3, 6))
f = ((1, 1), (2, 3))
E = ((1, F(1, 20)), (F(1, 20), 1))


def det(m):
    (a, c), (b, d) = m
    return a*d - b*c


def inv(m):
    (a, c), (b, d) = m
    r = F(1, det(m))
    return ((d*r, -c*r), (-b*r, a*r))


def mv(m, v):
    return tuple(a*v[0] + b*v[1] for a, b in zip(*m, strict=True))


def mm(m, n):
    return tuple(mv(m, v) for v in n)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


latent = ((s0, (1, 0), (0, 2)), (s0, (2, 0), (0, 2)),
          (s1, f[0], (0, 1)), (s1, f[1], (0, 1)))
source = tuple((mm(s, inv(E)), mv(E, v), mv(E, w)) for s, v, w in latent)
first = tuple(mv(m, v) for m, v, w in source)
second = tuple(mv(m, w) for m, v, w in source)
assert first == ((1, 1), (2, 2), (4, 7), (11, 20))
assert second == ((2, 4), (2, 4), (3, 6), (3, 6))
for d, (m, v, w) in enumerate(source):
    assert all(F(1, 20) <= x <= 7 for col in (*m, v, w) for x in col)
    assert det(m) >= 1 and det((first[d], second[d])) >= 1
print("source and target bounds, products and determinants passed")


def residual(y, columns):
    # Exact Gram-Schmidt handles singular rows and unused words.
    axes = []
    for col in columns:
        for x in axes:
            coeff = dot(col, x) / dot(x, x)
            col = subtract(col, (coeff*t for t in x))
        if dot(col, col):
            axes.append(col)
            coeff = dot(y, col) / dot(col, col)
            y = subtract(y, (coeff*t for t in col))
    return dot(y, y)


def price(rows, messages):
    total = F(0)
    for word in bits:
        group = [(rows[i], second[d]) for d, (i, j, k) in enumerate(messages) if k == word]
        target = tuple(x for m, t in group for x in t)
        columns = [tuple(x for m, t in group for x in m[j]) for j in bits]
        total += residual(target, columns)
    return total / 4


def local(messages):
    # Each distinct observation must induce only one bit.
    return all(len(set(zip(obs, sent, strict=True))) == len(set(obs))
               for obs, sent in zip(zip(*source), zip(*messages), strict=True))


# Zero first loss assigns distinct targets bijectively to (i,j).
# Some row is invertible in each placement, so the first words form a basis.
joint, separate = [], []
minima = {}
for layout in permutations(states):
    rows = tuple(tuple(first[layout[2*i+j]] for j in bits) for i in bits)
    assert any(det(m) for m in rows)
    for slots in product(bits, repeat=4):
        messages = tuple((*divmod(layout.index(d), 2), slots[d]) for d in states)
        cost = price(rows, messages)
        joint.append(cost)
        if local(messages):
            separate.append(cost)
        if layout[0] == 0:
            minima[layout] = min(minima.get(layout, cost), cost)
cut = F(1565, 7252)
assert (len(joint), min(joint), joint.count(cut)) == (384, cut, 8)
assert (len(separate), min(separate)) == (32, 1)
assert tuple(minima.values()) == (1, 1, F(5, 4), F(101, 292), F(2909, 2768), cut)
print("joint assignments", len(joint), "minimum", min(joint), "ties", joint.count(cut))
print("local assignments", len(separate), "minimum", min(separate))
print("layout minima with L1 first", *minima.values())


def errors(d, message, books):
    i, j, k = message
    u, v, w = books
    a = subtract(mv(u[i], v[j]), first[d])
    b = subtract(mv(u[i], w[k]), second[d])
    return dot(a, a), dot(b, b)


def means(messages, books):
    losses = [errors(d, messages[d], books) for d in states]
    return tuple(sum(col)/4 for col in zip(*losses))


loc = ((0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1))
win = ((0, 0, 0), (1, 1, 1), (1, 0, 0), (0, 1, 1))
opt = (((first[0], first[3]), (first[2], first[1])), basis,
       ((F(1410, 1813), F(270, 1813)), (F(2510, 5439), F(1445, 5439))))
assert local(loc) and not local(win)
assert means(loc, ((first[:2], first[2:]), basis, ((3, 0), (-2, 1)))) == (0, 1)
assert means(win, opt) == (0, cut)
print("both endpoint codes attain the respective minima")

# Randomize the second word while keeping first error zero. A wrong cell has mass zero.
kernel = []
for d, (i, j, k) in enumerate(win):
    p = F(d+1, 6)
    kernel.append(((1-p, (i, j, k)), (p, (i, j, 1-k)), (0, (1-i, j, k))))
direct = tuple(sum(p*errors(d, m, opt)[t] for d in states for p, m in kernel[d])/4
               for t in bits)
table = []
for row in product(*kernel):
    probabilities, messages = zip(*row, strict=True)
    table.append((prod(probabilities), means(messages, opt)))
assert sum(p for p, xy in table) == 1
assert direct == tuple(sum(p*xy[t] for p, xy in table) for t in bits)
assert direct[0] == 0 and direct[1] > cut
print("joint kernel equals product table", len(table), "entries, mean losses", *direct)

for cap in map(F, (16, "33/2", 127)):
    eps = 12 / cap**2
    D = ((cap/6, 0), (-cap*eps/12, cap/6))
    u = (mm((g, (eps, 2*eps)), D), mm(s1, D))
    v = mm(inv(D), f)
    w = mm(inv(D), ((0, 2/eps), (0, 1)))
    entries = [x for col in (*u[0], *u[1], *v, *w) for x in col]
    assert min(entries) > 0 and max(entries) == cap and all(det(m) > 0 for m in u)
    losses = means(loc, (u, v, w))
    assert losses == (1800/cap**4, 0)
    print("positive books at cap", cap, "mean losses", *losses)
