"""Exact finite checks for positive-uniform.md. Python 3.11, standard library."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def sq(x):
    return dot(x, x)


def plus(x, y, t=1):
    return tuple(a + t*b for a, b in zip(x, y, strict=True))


def apply(P, w):
    return tuple(dot(v, w) for v in zip(*P))


def error(P, w, c):
    return plus(apply(P, w), (1, 2), -c)


def shifts(p):
    return [Q()] + [(1 + Q(i, 4000*p)) / (100000 * 40**3) for i in range(2, p)]


def labels(p):
    return [(1, 1), (2, 2)] + [v for t in shifts(p)
                                for v in ((4+t, 7), (11+2*t, 20))]


def multipliers(q):
    return tuple(1 + Q(j, q-1) for j in range(1, q))


def strict(p, q):
    # Two first words are the coordinate unit vectors. Construct each
    # mixed first matrix from the ordered pair of first labels in its row.
    X, S = labels(p), multipliers(q)
    W = [(-2, 1)]
    rows = []

    def row(a, b, low, high):
        rows.append(((a, b), low, high))

    if q == 2 and p > 2:
        W.append((Q(-3, 5), Q(9, 10)))
        row(0, 2, 0, 1)
        row(1, 4, 1, 1)
        row(3, 5, None, 1)
        start = 6
        t = shifts(p)[1]
        expected = Q(381, 100) + Q(9, 5)*t + Q(81, 10)*t*t
    elif q <= 4:
        W.extend([(Q(3, 4), Q(3, 20)), (Q(9, 20), Q(4, 15))])
        row(0, 3, 1, 2)
        row(2, 1, 2, 1)
        start = 4
        expected = {2: Q(3313, 3600), 3: Q(829, 240), 4: Q(23557, 3600)}[q]
    else:
        for j, scale in enumerate((3, 9)):
            for c in (sum(S)/len(S), Q(3)):
                W.append((-c/scale, c/scale))
            row(j, j+2, 2*j+1, 2*j+2)
        start = 4
        expected = Q(10*((q-1)**2-1), 12*(q-1))
    for j in range(start, 2*p, 2):
        row(j, j+1, None, 0)

    assert sorted(k for pair, _, _ in rows for k in pair) == list(range(2*p))
    total = Q()
    used = set()
    for pair, low, high in rows:
        P = tuple(X[k] for k in pair)
        for j, k in enumerate(pair):
            assert apply(P, (1-j, j)) == X[k]
            w = low if k < 2 else high
            used.add(w)
            total += sum(sq(error(P, W[w], c)) for c in (S if k < 2 else (3,)))
    assert len(used) <= q and total == expected < sq(S)


def alignments(p):
    X = labels(p)
    xy = [(2*u-v, v-u) for u, v in X]
    # A mixed row with low first fixes a null direction (-R,1).
    for low, high in product((0, 1), range(2, 2*p)):
        R = Q(xy[high][0], xy[low][0])
        u = (-R, 1)
        y = xy[high][1]
        for a, b in permutations(range(2*p), 2):
            if low in (a, b) or high in (a, b):
                continue
            v, w = apply((xy[a], xy[b]), u)
            if v:
                continue
            if min(a, b) >= 2:
                assert w < y
            else:
                d = (dot(X[low], (1, 2)), dot(X[high], (1, 2)))
                e = (dot(X[a], (1, 2)), dot(X[b], (1, 2)))
                assert d[0]*e[1] != d[1]*e[0]
                assert w < 0 or max(w, y) >= 3*min(w, y)


def scalar_costs(m):
    # Translate by -1 and multiply by m, so the last scalar target is 2m.
    # Dynamic programming over consecutive one-dimensional clusters.
    x = tuple(range(1, m+1)) + (2*m,)
    S, T = [0], [0]
    for a in x:
        S.append(S[-1]+a)
        T.append(T[-1]+a*a)

    @cache
    def opt(lo, n, k):
        return min(T[n] - T[i] - Q((S[n]-S[i])**2, n-i)
                   + (opt(lo, i, k-1) if k > 1 else 0)
                   for i in (range(lo+k-1, n) if k > 1 else (lo,)))

    for k in range(1, (m+1)//2 + 1):
        # Keep the final point 2m and delete just the first point 1.
        assert opt(0, m+1, k) > opt(1, m+1, k) + 1
    for k in range((m+1)//2, m+1):
        assert opt(0, m+1, k) == opt(0, m, k-1)


def partitions(n, q):
    # Encode a set partition by its successive disjoint bit masks.
    def visit(rest, free):
        if rest == 0:
            yield ()
            return
        if free == 1:
            yield (rest,)
            return
        first = rest & -rest
        tail = rest ^ first
        sub = tail
        while True:
            for other in visit(tail ^ sub, free-1):
                yield (first | sub,) + other
            if not sub:
                break
            sub = (sub-1) & tail
    yield from visit((1 << n) - 1, q)


def mixed(p, q):
    X, S = labels(p), multipliers(q)
    N = 2 * (p+q-2)
    groups = list(partitions(N, q))
    best, winners, cases = None, [], 0
    for suffix in permutations(range(1, 2*p)):
        a = (0,) + suffix
        if a[1] == 1 or list(a[::2]) != sorted(a[::2]):
            continue
        P = tuple((X[i], X[j]) for i, j in zip(a[::2], a[1::2]))
        m = tuple(q-1 if k < 2 else 1 for k in a)
        draws = [(k//2, c) for k, label in enumerate(a)
                 for c in (S if label < 2 else (3,))]
        assert sum(m) == len(draws) == N

        @cache
        def word(mask):
            A = B = D = u = v = y = Q()
            for j, (i, c) in enumerate(draws):
                if mask & (1 << j):
                    l, r = P[i]
                    A += sq(l)
                    B += dot(l, r)
                    D += sq(r)
                    u += c * dot(l, (1, 2))
                    v += c * dot(r, (1, 2))
                    y += 5*c*c
            det = A*D - B*B
            assert det > 0
            w = ((D*u-B*v)/det, (A*v-B*u)/det)
            return y - dot(w, (u, v)), w

        for masks in groups:
            cost = sum(word(mask)[0] for mask in masks)
            cases += 1
            if best is None or cost < best:
                best, winners = cost, []
            if cost == best:
                events = [(i, c, next(word(z)[1] for z in masks if z & (1 << j)))
                          for j, (i, c) in enumerate(draws)]
                winners.append((P, m, events))
    C = best/N
    assert 0 < best < sq(S)
    H2 = Q()
    for P, m, events in winners:
        g = [(0, 0)] * (2*p)
        for i, c, w in events:
            e = error(P[i], w, c)
            for j in (0, 1):
                k = 2*i+j
                g[k] = plus(g[k], e, Q(2, N)*w[j])
        h2 = N * sum(sq(v)/n for v, n in zip(g, m))
        if not h2:
            continue
        if q > 2:
            assert h2 < N * sum(sq(v) for v in g)
        H2 = max(H2, h2)
        E = [tuple(-N*a/(n*h2) for a in v) for v, n in zip(g, m)]
        assert sum(n*sq(v) for n, v in zip(m, E))/N == 1/h2
        assert sum(dot(x, v) for x, v in zip(g, E)) == -1
        R = sum(sq(apply(E[2*i:2*i+2], w)) for i, _, w in events)/N
        assert 4*C*R >= 1
        for power in (8, 24, 60):
            t = 1 / ((1+R)*2**power)
            U = [tuple(plus(v, E[2*i+j], t) for j, v in enumerate(M))
                 for i, M in enumerate(P)]
            first = sum(m[2*i+j]*sq(plus(v, P[i][j], -1))
                        for i, M in enumerate(U) for j, v in enumerate(M))/N
            second = sum(sq(error(U[i], w, c)) for i, c, w in events)/N
            assert first == t*t/h2 and second == C-t+R*t*t
            gap = C-second
            assert 0 < gap <= t and gap**2/h2 <= first <= gap**2/h2 * (1+4*R*t)
    assert H2 > 0
    if (p, q) == (2, 2):
        assert (C, H2) == (Q(1565, 7252), Q(4455805000, 5959274797))
    if (p, q) == (2, 3):
        assert C == Q(7085, 43512)
    print(f"p={p} q={q}  cases {cases}  minimizers {len(winners)}  strict cutoff, H^2 positive")
    if p == 2:
        print(f"  C={C}  H^2={H2}")


def balanced(p, h, q, A, theta):
    L = 10*h*h
    a = [1+Q(j, L) for j in range(h-1)] + [Q(2)]
    b = [(x+1)/2 for x in a[:-1]] + [Q(3)]
    s = dot(a, b)/sq(a)
    r = plus(b, a, -s)
    ts = [Q()] + [(1 + Q(i, 100*p*L))/(100000*L**3) for i in range(2, p)]
    S, z, g, c = multipliers(q), (1, 2), (1, 1), (Q(-1, 2), Q(1, 2))
    lam = Q(3*theta, A*A-18)
    D = ((Q(A, 2), Q(A, 12)), (-Q(A, 2), Q(A, 4)))  # columns
    low = (plus(g, c, -lam*s), tuple(lam*t for t in c))
    high = [((1+t, 1), (3, 6)) for t in ts]
    U = [tuple(apply(P, v) for v in D) for P in (low, *high)]

    def encode(x, y):
        w = (Q(3*x+6*y, 2*A), Q(-x+6*y, 2*A))
        assert apply(D, w) == (x, y)
        return w

    V = [encode(x, y) for x, y in zip(a, b)]
    W = [encode(3*t/2, 3*s*t/2 + (min(t, theta)/lam if lam else 0)) for t in S]
    top = encode(0, 1)
    assert all(abs(x) <= A for P in U for v in P for x in v)
    assert all(abs(x) <= A for v in V+W+[top] for x in v)
    for P, M in zip(high, U[1:]):
        assert M[0][1] == M[1][1] == A
        assert apply(M, top) == (3, 6)
        for x, y, v in zip(a, b, V):
            assert apply(M, v) == apply(P, (x, y))
    first = sum(sq(plus(apply(U[0], v), g, -x)) for x, v in zip(a, V))
    second = sum(sq(plus(apply(U[0], w), z, -t)) for w, t in zip(W, S))
    assert first == 9*sq(r)*theta**2 / (2*(A*A-18)**2)
    assert second == sum(max(t-theta, 0)**2 for t in S) / Q(2)


def inverse_and_tie():
    # With phi(theta) = const * V(theta), sqrt(V) falls at speed >= 1.
    # The finite-difference check squares twice to stay rational.
    for q in range(2, 19):
        S = multipliers(q)
        knots = (Q(), Q(1, 2**60)) + S[:-1] + (2-Q(1, 2**60), Q(2))
        for a, b in zip(knots, knots[1:]):
            u = sum(max(v-a, 0)**2 for v in S)
            v = sum(max(w-b, 0)**2 for w in S)
            s = u-v-(b-a)**2
            assert s >= 0 and s*s >= 4*(b-a)**2*v
    H2 = Q(4455805000, 5959274797)
    C = Q(1565, 7252)
    # tau_*^2 = (9/10) H^2 (1 - sqrt(C))^2
    def below(tau):
        w = 1+C-tau*tau/(Q(9, 10)*H2)
        return w > 0 and w*w > 4*C
    assert below(Q(439248, 10**6)) and not below(Q(439249, 10**6))
    print("Inverse bound at knots and near endpoints, q=2..18")
    print("One-bit crossover tau between 0.439248 and 0.439249")


def main():
    for args in product((2, 3, 7), (2, 3, 6), (2, 3, 8), (8, 16, 129),
                        (Q(), Q(1, 2**60), Q(3, 2), Q(2))):
        balanced(*args)
    print("Balanced cap construction, 324 tests incl. A=8 and both endpoints")
    for p in (2, 3, 4, 5, 11):
        alignments(p)
        for q in range(2, 19):
            strict(p, q)
    print("Strict mixed witnesses and aligned directions, p=2,3,4,5,11 q=2..18")
    for m in range(3, 41):
        scalar_costs(m)
    print("Scalar cluster inequalities, m=3..40")
    for p, q in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3)):
        mixed(p, q)
    print("Weighted perturbation identities checked at powers 8, 24, 60")
    inverse_and_tie()


if __name__ == "__main__":
    main()
