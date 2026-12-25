"""Independent small exact tests of the fixed-routing forest result."""

from fractions import Fraction as Q
from itertools import combinations, product


def span(slots, groups):
    reached = set(slots)
    while True:
        new = reached.union(*(s for s in groups if reached & s))
        if new == reached:
            return new
        reached = new


def graph(rows, k):
    # Count edges in each connected incidence component, including singletons.
    big = {r for r in rows if len(r) > k}
    unseen = set().union(*rows)
    while unseen:
        component = span([min(unseen)], big)
        unseen -= component
        if sum(len(s) - 1 for s in big if s <= component) != len(component) - 1:
            return False
        if any(len(r & component) > 1 for r in rows if len(r) <= k):
            return False
    return True


def colorings(slots, rows, k):
    # Color 0 denotes e1. Color j>0 denotes e1 + e_(j+1).
    # A row seeing all colors forces equal words at its zero-colored slots.
    options = {r: [] for r in rows}
    for labels in product(range(k), repeat=len(slots)):
        if labels.count(0) < 2 or len(set(labels)) < k:
            continue
        colors = dict(zip(slots, labels))
        plain = {s for s in slots if colors[s] == 0}
        full = {r for r in rows if len({colors[s] for s in r}) == k}
        for end in rows:
            ends = end & plain
            if len(ends) >= 2 and all(colors[s] != 1 for s in end):
                options[end].append((plain, full, ends))
    return options


def conflict(rows, options):
    for end in rows:
        for plain, full, ends in options[end]:
            groups = [r & plain for r in rows if r in full]
            if any(len(ends & span([s], groups)) > 1 for s in ends):
                return True
    return False


def supports():
    def subsets(xs):
        return [frozenset(s) for n in range(1, len(xs)+1) for s in combinations(xs, n)]

    choices = [a | b for a in subsets("ace") for b in subsets("bd")]
    for k in (2, 3, 4):
        options = colorings("abcde", choices, k)
        counts = [0, 0]
        for n in (1, 2, 3):
            for rows in combinations(choices, n):
                ok = graph(rows, k)
                assert ok == graph(rows + rows, k) == (not conflict(rows, options))
                counts[not ok] += 1
        print(f"k={k} compatible families, pass {counts[0]}, forced conflict {counts[1]}")

    # Three large sets on a cycle, then a tree with a closing small row.
    # The final family permits repeated small-row intersections.
    for sets, expected in [(("abx", "bcy", "caz"), False),
                           (("abx", "bcy", "cdz", "ad"), False),
                           (("abx", "bcy", "cdz", "ah", "dh", "ch"), True)]:
        rows = tuple(map(frozenset, sets))
        atlas = colorings(sorted(set().union(*rows)), rows, 2)
        assert graph(rows, 2) == expected == (not conflict(rows, atlas))
    print("cycle, tree closure and overlapping small rows checked")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def plus(x, y, scale=1):
    return tuple(a + scale*b for a, b in zip(x, y, strict=True))


def sq(x, y):
    d = plus(x, y, -1)
    return dot(d, d)


def mv(M, v):
    return tuple(dot(row, v) for row in M)


def spectral():
    # Two tasks with word widths 2 and 1. One duplicate class and one
    # singleton class share b, with different conditional frequencies.
    assert graph(tuple(map(frozenset, ("acbh", "acbh", "deb"))), 2)
    u, w, z = [tuple(Q(c, 2) for c in v)
               for v in [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1)]]
    alpha = (Q(1, 3), Q(2, 3), Q(2, 3))  # square roots
    beta = dict(a=1, c=1, b=Q(3, 5), h=Q(4, 5))
    delta = Q(1, 64)
    for skew in (0, 1):
        target = dict(a=plus(u, plus(z, w, skew), Q(1, 4)),
                      c=plus(u, plus(z, w, skew), Q(-1, 4)),
                      b=plus(u, w, Q(1, 4)), h=plus(u, w, Q(-1, 4)))
        means = [{c: tuple(a / (alpha[i]*beta[c]) for a in col[2*i:2*i+2])
                  for c, col in target.items()} for i in (0, 1)]
        means.append(dict(d=(2, 1), e=(2, 3), b=(1, 2)))
        for j in range(17):
            x, y = Q(16 if skew else 16-j), Q(j)
            v = plus(tuple(x*a for a in w), z, y)
            length2 = dot(v, v)
            if y or not skew:
                price = (x/y - y/x) if skew else Q(1)
                # On the w,z plane, check the selected direction maximizes
                # the priced trace, including equality on a two-dimensional tie.
                vx, vy = (price + skew**2)*x + skew*y, skew*x + y
                assert price >= 0 and y*vx == x*vy
                assert 2*(x*vx+y*vy) >= length2*(price + skew**2 + 1)
            weights = [tuple((u[h]/alpha[i], v[h]/alpha[i]) for h in (2*i, 2*i+1))
                       for i in (0, 1)]
            books = {c: (dot(u, col)/beta[c], dot(v, col)/(length2*beta[c]))
                     for c, col in target.items()}
            a, b = books["b"]
            weights.append(((1/a, 0), ((2-b)/a, 1)))
            for c in "de":
                h, l = means[2][c]
                books[c] = (h*a, l-h*(2-b))
            loss = [0, 0]
            mass = 0
            enc = [{}, {}]
            for i in range(3):
                for second, sign in product("bh" if i < 2 else "b", (-1, 1)):
                    prob = alpha[i]**2 * (beta[second]**2 if i < 2 else 1) / 2
                    mass += prob
                    for task, word in enumerate(("ac" if i < 2 else "de", second)):
                        obs = []
                        for c in word:
                            val = plus(means[i][c], (1, 0), sign*delta)
                            assert min(val) > 0
                            obs.extend(Q(r, 10**i) for r in val)  # X_i = 10^i I
                            loss[task] += prob * sq(mv(weights[i], books[c]), val)
                        assert enc[task].setdefault(tuple(obs), word) == word
            assert mass == 1
            assert loss == [2*delta**2 + (x-skew*y)**2/(8*length2),
                            delta**2 + y**2/(8*length2)]
        print("unequal masses and residuals,", "infinite price" if skew else "tied price",
              "17 exact budget witnesses including both ends")


def nested():
    # k=4. T is a proper subset of S. The two copies of T differ at a.
    # Both private tasks have width 2. The visible anchors c,C have colors 2,3.
    sets = ("aAcCeEbB",)*2 + ("aAcCbB",)*2
    assert not graph(tuple(map(frozenset, sets)), 4)
    multiplier = {c: 4**j for j, c in enumerate(sets[0])}
    E = tuple(tuple(1 + (i == j) for j in range(4)) for i in range(4))
    for s in (2, 3, 7, 13):
        eps = Q(1, s*s)
        d = eps**2
        loss = [0, 0]
        enc = [{}, {}]
        cap = 2 * max(multiplier.values()) * s
        for i, row in enumerate(sets):
            X = tuple(tuple((i+1)*a for a in r) for r in E)
            P = tuple(mv(E, r) for r in X)  # X E by symmetry
            weight = []
            for h, j, l, n in P:
                if i == 2:
                    j, l, n = j/eps, 0, 0
                r = (h-d*(j+l+n))/(1+2*d*d)
                weight.append((r/s, Q(j, s), (l+d*r)/s, (n+d*r)/s))
            assert all(0 < a <= cap for r in weight for a in r)
            for t, slots in enumerate((row[:-2], row[-2:])):
                for f in range(0, len(slots), 2):
                    word = slots[f:f+2]
                    obs = []
                    for c in word:
                        g = multiplier[c]
                        z = (1, int(c == "e" or (c == "a" and i == 2)),
                             int(c == "c" and i != 2), int(c == "C" and i != 2))
                        src = tuple(g*a for a in mv(E, z))
                        assert g <= min(src) <= max(src) <= 3*g
                        obs.extend(src)
                        r, h, j = eps if c == "a" else int(c == "e"), int(c == "c"), int(c == "C")
                        private = tuple(s*g*a for a in (1-d*(h+j), r+d, h+d, j+d))
                        assert all(0 < a <= cap for a in private)
                        w = Q(i+1, 10) * Q(2, len(slots))
                        loss[t] += w * sq(mv(weight, private), mv(X, src))
                    assert enc[t].setdefault(tuple(obs), word) == word
        assert loss == [Q(1099, 2*s**4), 0]
    print("nested duplicate large sets, k=4, strict positive books, D1*s^4=1099/2, D2=0")


def boundaries():
    # All three deciding slots belong to task two. S has f | a,b,h and
    # T has g | a,b. The hard second budget is infeasible.
    assert not graph(tuple(map(frozenset, ("fabh", "gab"))), 2)
    P = ((2, 1), (1, 2))
    for n in (2, 4, 8):
        eps = Q(1, n)
        W = ((2, n), (1, 2*n))
        assert mv(W, (1, eps)) == mv(P, (1, 1))
        assert mv(W, (1, 0)) == mv(P, (1, 0))
        assert sq(mv(P, (1, eps)), mv(P, (1, 0)))/6 == 5*eps**2/6
    print("second-task obstruction, D1=0, D2=5*epsilon^2/6")

    assert graph(tuple(map(frozenset, ("acb", "db"))), 2)
    a, c, b = [tuple(Q(j, 3) for j in r) for r in [(2, 2, -1), (-1, 2, 2), (2, -1, 2)]]
    assert all(dot(p, q) == (p == q) for p, q in product((a, c, b), repeat=2))
    for n in (1, 3, 9, 27):
        t = Q(1, n)
        h = t/(1+t*t)
        S = tuple(zip(plus(a, b, t), c))
        T = tuple(zip((j/h for j in b), c))
        assert sq(mv(S, (1, 0)), a)/4 == t*t/4
        assert mv(S, (0, 1)) == mv(T, (0, 1)) == c
        assert mv(T, (h, 0)) == b
        assert sq(mv(S, (h, 0)), b)/2 == Q(1, 2)/(1+t*t) < Q(1, 2)
    roots = [(Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)), (Q(5, 13), Q(12, 13))]
    assert all(x*x+y*y == 1 for x, y in roots)
    (x, y), (p, q), (a, b) = roots
    det = (p-x)*(b-y)-(q-y)*(a-x)
    assert det
    print("signed nonattainment sequence and nonseparable frequency determinant", det)


if __name__ == "__main__":
    supports()
    spectral()
    nested()
    boundaries()
