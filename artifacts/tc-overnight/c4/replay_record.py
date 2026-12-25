"""Independent exact examples for C4 record b1d6efdb. Run with python3 -B."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("These checks require Python assertions.")

T = (-1, 0, 1)
rules = ("low", "high", "toward", "away")


def q(book, x, rule="toward"):
    def order(r):
        priority = {"low": r, "high": -r, "toward": abs(r), "away": -abs(r)}
        return abs(r-x), priority[rule], r
    return min(book, key=order)


def dot(a, b):
    assert len(a) == len(b)
    return sum(u*v for u, v in zip(a, b))


def rounded(A, B, x, y, ra="toward", rb="toward"):
    return dot([q(A, u, ra) for u in x], [q(B, v, rb) for v in y])


def matmul(M, N):
    return tuple(tuple(dot(row, col) for col in zip(*N)) for row in M)


def inverse(M):
    if len(M) == 1:
        return ((F(1)/M[0][0],),)
    (a, b), (c, d) = M
    r = F(1)/(a*d-b*c)
    return ((d*r, -b*r), (-c*r, a*r))


def witness(A, B, a, b, z):
    k, c = len(a), dot(a, b)
    I = tuple(tuple(int(i == j) for i in range(k)) for j in range(k))
    if c == 0:
        t = min(abs(F(r)) for r in A if r)/(2+2*sum(map(abs, a)))
        G = tuple(tuple(t*r for r in row) for row in I)
    else:
        if z == 0:
            # Start with the all-zero representation and manufacture a right pivot.
            alpha, beta = (0,)*k, (next(r for r in B if r),) + (0,)*(k-1)
        else:
            alpha, beta = next((p, r) for p in product(A, repeat=k)
                               for r in product(B, repeat=k) if dot(p, r) == z)
        j = next(i for i, r in enumerate(beta) if r)
        x = list(alpha)
        x[j] += F(c-z)/beta[j]
        if k == 1:
            G = ((x[0]/a[0],),)
        else:
            source = ((beta[0], -x[1]), (beta[1], x[0]))
            target = ((b[0], -a[1]), (b[1], a[0]))
            G = matmul(target, inverse(source))
    H = inverse(G)
    assert matmul(G, H) == matmul(H, G) == I
    left, right = matmul((a,), G)[0], tuple(dot(row, b) for row in H)
    assert dot(left, right) == c
    if c:
        assert left == tuple(x) and right == beta
    else:
        assert all(q(A, u) == 0 for u in left)
    return left, right


def alphabet(A, B, k):
    P = {u*v for u, v in product(A, B)}
    return sorted({sum(terms) for terms in product(P, repeat=k)})


def check_scalar():
    books = ((T, T), ((F(-5, 3), 0, F(1, 2)), (-2, 0, F(3, 2))),
             ((0, 2), (0, 3, 5)), ((-4, -2, 0), (0, 1, 5)))
    gauges = checks = changes = zeros = 0
    for k, (A, B) in product((1, 2), books):
        S = alphabet(A, B, k)
        cases = set(S) | {F(i+j)/2 for i, j in zip(S, S[1:])}
        cases.update((S[0]-11, S[-1]+11, F(-1, 37), F(1, 37)))
        inputs = [((0,)*k, (0,)*k), ((0,)*k, (1,)*k), ((1,)*k, (0,)*k)]
        for c in sorted(cases):
            inputs.append(((2,), (F(c)/2,)) if k == 1 else ((1, 2), (c-6, 3)))
        for a, b in inputs:
            c = dot(a, b)
            z = min(S, key=lambda w: abs(w-c))
            x, y = witness(A, B, a, b, z)
            gauges += 1
            zeros += c == 0
            for ra, rb in zip(rules, reversed(rules)):
                u = rounded(A, B, x, y, ra, rb)
                assert u in S and (u-c)**2 == (z-c)**2
                checks += 1
                changes += u != z
    assert changes
    print(f"Scalar gauges {gauges}, zero contractions {zeros}, checks {checks},")
    print(f"alternate nearest outputs {changes}. All exact squared losses passed.")


def check_corollaries():
    h = F(2, 3)*F(5, 7)
    for k, L, M in product((1, 2, 3), repeat=3):
        A = [F(2, 3)*i for i in range(-L, L+1)]
        B = [F(5, 7)*i for i in range(-M, M+1)]
        S = alphabet(A, B, k)
        assert S[-1] == -S[0] == k*L*M*h
        d = h*min(L, M)
        assert max(j-i for i, j in zip(S, S[1:])) == S[-1]-S[-2] == d
        mid = (S[-1]+S[-2])/2
        assert min((mid-z)**2 for z in S) == (d/2)**2
    x, y = (F(1, 2), 1), (1, 1)
    for rule in ("toward", "away"):
        for U, V in ((T, T), ((0,), T), (T, (0,))):
            loss = sum((rounded(T, T, (u*i for i in x), (v*j for j in y), rule, rule)
                        - u*v*dot(x, y))**2 for u, v in product(U, V))
            assert loss == dot(U, U)*dot(V, V)*F(1, 4)
    print("Uniform grids 27 and signed copies 6 passed.")


def ternary_range(a, b):
    outputs = {0}
    assert len(a) == len(b)
    for i, j in zip(a, b):
        # For t>0 ternary rounding changes only at |t*i|=1/2 or |j/t|=1/2.
        edges = sorted({F(1, 2)/abs(i) if i else 0, 2*abs(F(j))} - {0})
        samples = edges + [(s+t)/2 for s, t in zip([0] + edges, edges)]
        samples += [edges[-1]+1 if edges else F(1)]
        P = {q(T, t*i)*q(T, j/t) for t in samples}
        active = (1 if i*j > F(1, 4) else -1 if i*j < F(-1, 4) else 0)
        assert P == {0, active}
        outputs = {old+r for old, r in product(outputs, P)}
    return outputs


def check_diagonal():
    p = (F(-251, 1000), F(-1, 4), F(-249, 1000), 0,
         F(249, 1000), F(1, 4), F(251, 1000), -17, 100)
    assert ternary_range((1,)*len(p), p) == set(range(-2, 3))
    assert ternary_range((0, 0, 1), (2, 0, 0)) == {0}
    epsilons = (0, F(1, 1024), F(1, 4), F(499, 1000))
    for e in epsilons:
        for sign in (-1, 1):
            a = (1,)*9
            b = (1,) + (F(1-e)/4,)*4 + (sign*F(3, 8),) + (-sign*F(1, 8),)*3
            assert dot(a, b) == 2-e
            S = ternary_range(a, b)
            assert S == ({0, 1, 2} if sign > 0 else {-1, 0, 1})
            t = [F(1)]*9
            if sign > 0:
                t[5] = F(3, 5)
            y = [v/u for v, u in zip(b, t)]
            assert dot(t, y) == dot(a, b)
            assert max(map(abs, t)) == max(map(abs, y)) == 1
            loss = sum((rounded(T, T, t, [s*v for v in y]) - s*(2-e))**2 for s in (-1, 1))
            assert loss == 2*min((z-dot(a, b))**2 for z in S)
            assert loss == (2*e**2 if sign > 0 else 2*(1-e)**2)
    print("Ternary boundaries and 8 range-preserving diagonal witnesses passed.")
    for L, e, s in product((1, 2, 7), epsilons, (-1, 1)):
        A = range(-L, L+1)
        u = F(1, 2) + F(1, 10*L)
        a = (L-F(2, 5), L) + (F(1+e)/3,)*3
        b = (s*u, -s*(1-F(2, 5*L))*u) + (L,)*3
        assert dot(a, b) == L*(1+e)
        assert max(map(abs, a)) == max(map(abs, b)) == L
        for rule in rules:
            loss = sum((rounded(A, A, a, [j*v for v in b], rule, rule)
                        - j*dot(a, b))**2 for j in (-1, 1))
            assert loss == 2*L**2*((e if s > 0 else 2+e)**2)
    print("Multilevel supplied-factor checks 96 passed.")


if __name__ == "__main__":
    check_scalar()
    check_corollaries()
    check_diagonal()
