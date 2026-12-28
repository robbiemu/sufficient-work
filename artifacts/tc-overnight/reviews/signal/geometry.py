"""Independent exact tests for the group bound, sharpness and omitted hypotheses."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mean(rows):
    return tuple(F(sum(col), len(rows)) for col in zip(*rows, strict=True))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def sc2(x, y):
    t = dot(x, y)
    return F(abs(t)*t, dot(x, x)*dot(y, y))


def project(x):
    a, b, c = x
    return (F(a+b, 2), F(a+b, 2), c)


def network(x):
    # A rational rotation with first two axes (3,4,0)/5, (0,0,1).
    # Gradient of 1/2 (theta*(X + psi*T) + phi*Y - (X-1))^2 at (1,0,0).
    a, b, c = x
    X, Y, T = F(3*a+4*b, 5), c, F(4*a-3*b, 5)
    error = X - (X-1)
    return (error*X, error*Y, error*T)


def choose(rows, query, k, strict=False):
    scores = [sc2(x, query) for x in rows]
    order = sorted(range(len(rows)), key=lambda i: (-scores[i], i))
    if strict:
        assert scores[order[k-1]] > scores[order[k]]
    return set(order[:k])


def readout(rows, query, k, strict=False):
    return choose([project(x) for x in rows], project(query), k, strict)


def contrast(rows, ids):
    return minus(mean([rows[i] for i in ids]), mean(rows))


def panel(N, m, k, L, r):
    # Nonleading P, opposite ends of P chosen by the two scores.
    P = list(range(N-m, N))
    S, T = set(P[-k:]), set(P[:k])
    h = len(S-T)
    amp = [int(i in S)-int(i in T) for i in range(N)]
    G = [(L if i in P else -F(m*L, N-m), 1+r+r*amp[i], 1) for i in range(N)]
    q = (1, 0, 0)
    active = bool(h and r)
    H = readout(G, q, k, active)
    A = choose(G, q, k, active)
    net = [network(x) for x in G]
    assert choose([x[:2] for x in net], network(q)[:2], k, active) == H
    assert choose(net, network(q), k, active) == A
    assert (H, A) == ((S, T) if active else (T, T))
    pcenter = mean([G[i] for i in P])
    cols = [minus(G[i], pcenter) for i in P]
    # One nonzero coordinate in all centered columns. Its squared norm is sigma^2.
    assert all(x[0] == x[2] == 0 for x in cols)
    sigma2 = sum(x[1]**2 for x in cols)
    assert sigma2 == 2*h*r*r and mean(G)[0] == 0
    X, Y = contrast(G, H), contrast(G, A)
    assert X[0] == Y[0] == L
    B = F(sigma2*h, 2*k*k)
    c = (L*L-B)/(L*L+B)
    assert sc2(X, Y) == c*abs(c)
    return c


cases = ties = negative = equality = 0
for n in range(2, 9):
    for m in range(1, n):
        for k in range(1, m+1):
            h = min(m-k, k)
            for r, scale in product((F(0), F(3, 2)), (F(1, 3), F(1), F(3), F(7))):
                L = (r or 1)*scale*F(h or 1, k)
                c = panel(n, m, k, L, r)
                cases += 1
                ties += c == 1
                negative += c < 0
                equality += c == F(4, 5)
print(f"projected and rotated panels {cases}, degenerate {ties}, negative {negative}, exactly 4/5 {equality}")

# Unequal norms, oblique observations, asymmetric first coordinates, opposite signs.
pairs = unequal = low = 0
grid = list(product(range(1, 5), range(-6, 7)))
for x, y in product(grid, repeat=2):
    a = min(x[0], y[0])**2
    diff = minus(x, y)
    b = F(dot(diff, diff), 4)
    c = (a-b)/(a+b)
    assert sc2(x, y) >= c*abs(c)
    pairs += 1
    unequal += dot(x, x) != dot(y, y)
    low += c < 0
print(f"half-space pairs {pairs}, unequal norms {unequal}, negative lower bounds {low}")

# Neither half of the group-containment hypothesis may be dropped.
for G, q, outside in [([(1, 1, 1)]*2+[(-2, 10, 1)], (1, 0, 0), "head"),
                      ([(1, 1, 1)]*2+[(-2, 1, 1)], (-1, F(11, 10), 0), "full")]:
    S, T = readout(G, q, 1), choose(G, q, 1)
    assert (S, T) == (({2}, {0}) if outside == "head" else ({0}, {2}))
    assert sc2(contrast(G, S), contrast(G, T)) == -1

# A large raw projection can hide zero centered projection, including a tie on one side.
for a in (0, 10):
    G = [(a, b, 1) for b in (1, 3, 2)]
    q = (1, 0, 0)
    S, T = readout(G, q, 1), choose(G, q, 1)
    assert (S, T) == ({1}, {0})
    assert sc2(contrast(G, S), contrast(G, T)) == -1

# Treating unit but parallel deviations as orthogonal gives the wrong prediction.
c = panel(9, 8, 4, F(2), F(1))
wrong = (4-F(1, 8))/(4+F(1, 8))
assert c == F(3, 5) < F(4, 5) < wrong
print(f"containment and centering counterexamples -1, unit row bound predicts {wrong}, actual {c}")
