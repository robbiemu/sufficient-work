"""Exact independent checks for the proposed finite-source construction."""
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without optimization so that assertions execute")

for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    digest, name = line.split("  ", 1)
    assert sha256(Path(name).read_bytes()).hexdigest() == digest, name


@dataclass(frozen=True, eq=False)
class Field:
    """a + b*r for the positive root of r*r + r = 1, used at the tail."""
    a: Q
    b: Q = Q(0)

    def __add__(self, y):
        y = lift(y)
        return Field(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Field(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = lift(y)
        return Field(self.a*y.a+self.b*y.b, self.a*y.b+self.b*y.a-self.b*y.b)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = lift(y)
        norm = y.a*y.a - y.a*y.b - y.b*y.b
        return self * Field((y.a-y.b)/norm, -y.b/norm)

    def __rtruediv__(self, y):
        return lift(y) / self

    def __eq__(self, y):
        d = self - y
        return d.a == d.b == 0


def lift(x):
    return x if isinstance(x, Field) else Field(Q(x))


def nonnegative(x):
    x = lift(x)
    u, v = 2*x.a-x.b, x.b  # twice x is u + v*sqrt(5)
    if v >= 0:
        return u >= 0 or 5*v*v >= u*u
    return u >= 0 and u*u >= 5*v*v


root = Field(Q(0), Q(1))
assert root*root + root == 1 and nonnegative(root)
zero, one = Q(0), Q(1)
e0, e1, e2 = tuple(tuple(Q(i == j) for j in range(3)) for i in range(3))
g = (one, one, zero)


def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), zero)


def tr(a):
    return tuple(zip(*a, strict=True))


def mul(a, b):
    columns = tr(b)
    return tuple(tuple(dot(row, col) for col in columns) for row in a)


def block(a, b):
    return (tuple(row + (0,)*len(b[0]) for row in a)
            + tuple((0,)*len(a[0]) + row for row in b))


def tag(j, m=1):
    return tuple(tuple(m*s*int(i == k) for k in range(3))
                 for s in (1, j) for i in range(3))


def gram(weighted):
    items = [(mass, mul(x, tr(x))) for mass, x in weighted]
    n = len(items[0][1])
    return tuple(tuple(sum(w*h[i][j] for w, h in items) for j in range(n))
                 for i in range(n))


def loss(a, b):
    return sum((x-y)*(x-y) for r, s in zip(a, b, strict=True)
               for x, y in zip(r, s, strict=True))


def check(triples):
    t = len(triples)
    n = 6*t + 4
    p, q = 1 << (2*t).bit_length(), 1 << (n-1).bit_length()
    m = 16*q*q
    assert p <= q
    for j, k in combinations(range(1, q+1), 2):
        # Determinant squared over Frobenius norm squared beats two close errors.
        assert m*m*(j-k)**2 > 8*q*q*(2+j*j+k*k)
    assert 2*q*q + 2 < 4*q*q
    assert [(a,d,e) for a in range(p,p*q+1) for d in range(q,p*q//a+1)
            for e in range(1,p*q//(a*d)+1)] == [(p,q,1)]

    signals, slots, pairs = [], [], []
    for x, y, z in triples:
        c, s = Q(x,z), Q(y,z)
        assert c*c+s*s == 1 and c > 0 and s > 0
        pairs.append((c,s))
        for sign in (1,-1):
            slots.append(len(signals)+1)
            signals.extend(((zero,c,sign*s), (zero,s,-sign*c), e0))
    signals.extend(((one,-one,zero),e2,e2))
    pad = q-len(signals)
    signals += [e0]*pad
    main = [(1,j,Q(1,2*n*(pad if j >= n else 1)),f,g)
            for j,f in enumerate(signals,1)]
    extra = [(i,slots[(i-2)%len(slots)],Q(1,2*(p-1)),e0,e1) for i in range(2,p+1)]
    assert {j for _,j,*_ in extra} == set(slots)
    A = gram((2*n*w,tr((f,))) for _,_,w,f,_ in main)
    k = 2*t+1
    assert A == ((k+1,-1,0),(-1,k,0),(0,0,k+1))
    assert n*m*m > sum(A[i][i] for i in range(3)) + dot(g,g)

    atoms, codes, spectrum = [], [{},{},{}], []
    for i,j,w,f,h in main + extra:
        X = block(tag(i,m),tr((f,h)))
        Y = block(tr(tag(j)),((1,),(0,)))
        Z = tr(((0,0,0,0,1),))
        for book,key,value in zip(codes,(X,Y,Z),(i,j,1)):
            assert book.setdefault(key,value) == value
        F, G = mul(X,Y), mul(X,Z)
        assert tr(F)[-1] == (0,)*6+f and tr(G)[0] == (0,)*6+h
        atoms.append((i,j,w,F,G))
        scale = m*m*(1+i*i)*(1+j*j)
        top = tuple(row[:6] for row in F[:6])
        assert all(row[:6] == (0,)*6 for row in F[6:])
        H = mul(top,tr(top))
        assert sum(H[a][a] for a in range(6)) == 3*scale
        assert mul(H,H) == tuple(tuple(scale*x for x in row) for row in H)
        spectrum.append((w,scale,dot(f,f),dot(h,h)))
    assert [len(set(book.values())) for book in codes] == [p,q,1]
    assert len(atoms) == p+q-1 and sum(a[2] for a in atoms) == 1
    assert min(a[2] for a in atoms) >= Q(1,2*q*q)
    grams = tuple(gram((row[2],fn(row[i])) for row in atoms)
                  for i in (3,4) for fn in (tr,lambda x:x))

    def replay(basis, normal, mu, budget, optimum, sign=None, delta=zero):
        # Certify the missed eigenvalue with a null vector and principal minors.
        rho = 2*n*optimum + 2*mu*budget
        R = [[A[i][j]+mu*g[i]*g[j]-rho*(i == j) for j in range(3)]
             for i in range(3)]
        assert all(dot(row,normal) == 0 for row in R) and dot(normal,normal) != 0
        assert R[0][2] == R[1][2] == 0 and all(nonnegative(R[i][i]) for i in range(3))
        assert nonnegative(R[0][0]*R[1][1]-R[0][1]*R[1][0])
        assert dot(basis[0],basis[1]) == 0 and all(dot(normal,b) == 0 for b in basis)
        assert dot(g,normal)*dot(g,normal) == 2*budget*dot(normal,normal)
        def coords(f):
            return tuple(dot(f,b)/dot(b,b) for b in basis)

        second = coords(g)
        first = {j:coords(f) for _,j,_,f,_ in main}
        lost = [j for j in slots if first[j] == (0,0)]
        holes = [i for i,(c,s) in enumerate(pairs) if c*c/2 == budget]
        if holes:
            assert lost == [slots[2*holes[0]+int(sign == 1)]] and delta > 0
            first[lost[0]] = (zero,delta)
        else:
            assert not lost and delta == 0

        U = {1:block(tag(1,m),tr(basis))}
        V = {j:block(tr(tag(j)),tr((v,))) for j,v in first.items()}
        W = tr(((0,0,0)+second,))
        for i,j,*_ in extra:
            a,b = first[j]
            c,d = second
            det = a*d-b*c
            assert det != 0
            U[i] = block(tag(i,m),((d/det,-c/det),(-b/det,a/det),(zero,zero)))
        D1 = D2 = zero
        for i,j,w,F,G in atoms:
            l1, l2 = loss(F,mul(U[i],V[j])), loss(G,mul(U[i],W))
            if i != 1:
                assert l1 == l2 == 0
            D1 += w*l1
            D2 += w*l2
        assert D1 == optimum + delta*delta/(2*n) and D2 == budget
        if t == 1 and budget == Q(9,50) and sign == 1 and delta == Q(1,10):
            wrong = 0
            for i,j,w,F,G in atoms:
                for u in U:
                    for v in V:
                        if (u,v) != (i,j):
                            assert loss(F,mul(U[u],V[v])) > 4*q*q
                            wrong += 1
            print(f"wrong triples above close threshold={wrong}")
        return D1

    tests = 0
    for s,c in sorted(set(pairs+[(zero,one),(one,zero),(Q(5,13),Q(12,13))])):
        B = s*s/2
        L = (k+1-2*B)/(2*n)
        for sign in (1,-1):
            for d in ([Q(1,10),Q(1,1000)] if (s,c) in pairs else [zero]):
                got = replay((e0,(zero,c,sign*s)),(zero,-sign*s,c),one,B,L,sign,d)
                if t == 1 and B == Q(9,50) and sign == 1 and d:
                    print(f"missing B={B}  L={L}  delta={d}  D1={got}  D2={B}")
                tests += 1
    for r in (zero,Q(1,3),Q(1,2),Q(3,5),root):
        # Unnormalized (1,-r,0) avoids extracting a second square root.
        B = Q(1,2)+r/(1+r*r)
        mu = 1-r/(1-r*r)
        L = (k+(r*r-2*r)/(1+r*r))/(2*n)
        if r == root:
            assert mu == 0 and B == Q(1,2)+one/(2*root+1) and L == (k-root)/(2*n)
        got = replay(((one,-r,zero),e2),(r,one,zero),mu,B,L)
        if t == 1 and pairs[0][0] == Q(3,5) and r == Q(1,2):
            print(f"curved B={B}  price={mu/n}  D1={got}  D2={B}")
        tests += 1
    print(f"t={t} p={p} q={q} atoms={len(atoms)}  exact codes={tests} including tail")
    return grams,spectrum


assert check([(3,4,5)]) == check([(4,3,5)])
assert check([(3,4,5),(4,3,5)]) == check([(5,12,13),(8,15,17)])
check([(3,4,5),(4,3,5),(5,12,13)])
print("PASS  same-t output Grams and squared singular-value data agree for both comparisons")
