"""Independent dense forward-mode checks of every trainable entry on small panels."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


class Jet:
    """Scalar with simultaneous first derivatives, stored by parameter coordinate."""
    def __init__(self, value=0, derivatives=None):
        self.val = value
        self.d = {} if derivatives is None else derivatives

    def add(self, scale, other):
        self.val += scale*other.val
        for i, x in other.d.items():
            self.d[i] = self.d.get(i, 0) + scale*x

    def softsign(self):
        s = Q(1, 1+abs(self.val))
        return Jet(s*self.val, {i: x*s*s for i, x in self.d.items()})


def multiply(block, mat, x):
    out = []
    for r, row in enumerate(mat):
        z = Jet()
        for j, (value, y) in enumerate(zip(row, x, strict=True)):
            if value:
                z.add(value, y)
            if y.val:
                key = (block, r, j)
                z.d[key] = z.d.get(key, 0) + y.val
        out.append(z)
    return out


def differential(logits, label):
    # Apply d(logsumexp - correct logit) / log(2) at exact integer base-2 logits.
    assert all(x.val == int(x.val) for x in logits)
    weights = [Q(2)**int(x.val) for x in logits]
    total = sum(weights)
    out = Jet()
    for j, (w, x) in enumerate(zip(weights, logits, strict=True)):
        out.add(w/total - int(j == label), x)
    return {i: x for i, x in out.d.items() if x}


def dot(x, y):
    return sum(z*y.get(i, 0) for i, z in x.items())


def sc2(x, y):
    a = dot(x, y)
    return Q(a*abs(a), dot(x, x)*dot(y, y))


def zeros(m, n):
    return [[0]*n for _ in range(m)]


def check(k, n, mode):
    N = 4*k
    M = N+1
    dim = 5+2*M
    e, b, v, f, z = range(5)
    A, B = M, M+1
    ids = range(M)
    P = range(1, 2*k+1)
    sign = [1 if i <= 2*k else -1 for i in ids]
    eta = [Q(i, 10*M) for i in ids]
    x = [5+2*i for i in ids]
    y = [6+2*i for i in ids]
    beta, c = Q(2*M+2, 2*M+5), Q(2, 2*M+5)
    R = c*c*(M+Q(M*M, 2))
    kap = Q(1, 2)+R/beta**2
    theta = Q(2, 3)
    p = theta**(2*n)
    scale = sum((theta**(2*j) for j in range(n)), Q(0))
    width = p/(1+4*scale)
    a = [1+width*r for r in eta]
    t = [1-r for r in eta]
    hidden = [0]*M
    if mode == "common":
        hidden[1:] = [16*s for s in sign[1:]]
    if mode == "split":
        hidden[1:] = [16*(-1)**((i-1)//k) for i in range(1, M)]
    if mode == "head tie":
        a[1:3] = [1, 1]
        t[1:3] = [1, Q(9, 10)]
    if mode == "full tie":
        a[1:3] = [Q(21, 20), 1]
        d = kap*(a[1]**2-1)/(4*Q(19, 10))
        t[1:3] = [(Q(19, 10)-d)/2, (Q(19, 10)+d)/2]
    assert all(1 <= u <= Q(11, 10) for u in a)
    assert all(Q(9, 10) <= u <= 1 for u in t)

    E, C = zeros(M+2, dim), zeros(dim, dim)
    C[f][e], C[v][b], C[v][f] = 1, -Q(1, 2), Q(1, 2)
    for i, s in enumerate(sign):
        E[i][e], E[i][b], E[i][x[i]], E[i][z] = 1, s, t[i], hidden[i]
        C[y[i]][x[i]] = Q(a[i], t[i])
    E[A] = [Q(sum(E[i][j] for i in ids), M) for j in range(dim)]
    E[B] = E[A].copy()
    E[A][v], E[B][v] = -2, 2
    U = zeros(dim, dim)
    for j in range(dim):
        U[j][j] = 2 if j == f else Q(3, 2) if j == v else 1
    # All matrices are independently trainable except the two uses of E.
    # Distinct integer labels 1..n distinguish equal U checkpoints.
    full, head, energies = [], [], []
    for i, s in enumerate(sign):
        lookup = [Jet(z0, {("E", i, j): 1}) for j, z0 in enumerate(E[i])]
        state = multiply("C", C, lookup)
        for j in range(1, n+1):
            state = multiply(j, U, [u.softsign() for u in state])
        logits = multiply("E", E, state)
        frozen = multiply("E", E, [Jet(u.val) for u in state])
        assert [x0.val for x0 in logits] == [0]*M+[s, -s]
        label = A if s > 0 else B
        G, H = differential(logits, label), differential(frozen, label)
        head.append(H)
        full.append(G)

        # Assemble closed forms independently of forward differentials.
        err = [c]*M+[-M*c/2-s*beta/2, -M*c/2+s*beta/2]
        post = [Q(a[i], 1+j*a[i]) for j in range(n+1)]
        features = {f: 1, v: -Q(s, 2), y[i]: post[n]}
        expected = {("E", l, j): err[l]*val
                    for l in range(M+2) for j, val in features.items()}
        assert H == expected
        look = {("E", i, f): s*beta*theta**n, ("E", i, b): -s*beta*theta**n}
        assert dot(H, look) == s*beta*c*theta**n != 0
        for coord, val in look.items():
            expected[coord] = expected.get(coord, 0)+val
        for j, val in enumerate(E[i]):
            if val:
                expected["C", v, j] = 2*s*beta*theta**n*val
        for j in range(1, n+1):
            for col, val in [(f, Q(1, 2)), (v, -Q(s, 3)), (y[i], post[j])]:
                expected[j, v, col] = 2*s*beta*theta**(n-j)*val
        assert G == expected
        assert {key: u for key, u in G.items() if key[0] == "E"} != H
        rad = kap*post[n]**2 + p*(2+4*t[i]**2)
        rad += 4*sum(theta**(2*(n-j))*post[j]**2 for j in range(1, n+1))
        energies.append(beta**2*rad)

    center = R+beta**2*(Q(1, 8)+4*p+Q(4, 9)*scale)
    axis = R/4+beta**2*(Q(1, 2)+4*p+scale)
    for i, j in product(ids, repeat=2):
        si, sj = sign[i], sign[j]
        ss = si*sj
        fprod = center+ss*axis+(si+sj)*beta*c*theta**n
        fprod += (i == j)*energies[i]+4*ss*beta**2*p*hidden[i]*hidden[j]
        assert dot(full[i], full[j]) == fprod
        hprod = (R+ss*beta**2/2)*(1+Q(ss, 4)+(i == j)*Q(a[i], 1+n*a[i])**2)
        assert dot(head[i], head[j]) == hprod

    scores = [[sc2(g[i], g[0]) for i in range(1, M)] for g in (head, full)]
    assert all(sign[i]*s[i-1] > 0 for s in scores for i in range(1, M))
    winners = [tuple(sorted(P, key=lambda i: (-s[i-1], i))[:k]) for s in scores]
    if mode == "head tie":
        assert scores[0][0] == scores[0][1] and winners == [(1,), (2,)]
    elif mode == "full tie":
        assert scores[1][0] == scores[1][1] and winners == [(2,), (1,)]
    else:
        assert winners == [tuple(range(1, k+1)), tuple(range(2*k, k, -1))]
    coords = M*((M+2)*dim+(1+n)*dim**2)
    return coords, M**2, (head, full[0], scores, [dot(g, g) for g in full])


coords = pairs = panels = 0
for k in (1, 2):
    for n in (0, 1, 3):
        shared = None
        for mode in ["normal", "common", "split"] + (["head tie", "full tie"] if (k, n) == (1, 0) else []):
            count, npairs, obs = check(k, n, mode)
            if mode == "common":
                shared = obs
            if mode == "split":
                assert obs == shared
            panels += 1
            coords += count
            pairs += npairs
print(f"exact forward differentials on {panels} panels, {coords} full coordinates including zeros")
print(f"head and full Gram identities on {pairs} ordered pairs including diagonal")
print("readout-only and true tied E gradients differ, matched common/split observations")
print("one-sided cutoff ties at k=1, (head, full) IDs (1, 2) and (2, 1)")

# In a fixed coordinate nonlinearity, rotating just the private orthonormal pair
# alters one source logit even when U is the identity on their shared plane.
private_x = (Q(4, 5), -Q(3, 5))
private_y = (Q(3, 5), Q(4, 5))
assert sum(x*x for x in private_x) == sum(y*y for y in private_y) == 1
assert sum(x*y for x, y in zip(private_x, private_y)) == 0
new_logit = sum(x*Jet(y).softsign().val for x, y in zip(private_x, private_y))
assert new_logit == Q(1, 30)
print("rotated private orthonormal pair, source logit after one fixed-basis softsign", new_logit)
