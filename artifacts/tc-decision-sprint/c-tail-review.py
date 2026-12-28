"""Independent tiny determinant replay for exact_tc_c2_tail.py."""
import itertools
from fractions import Fraction as F
from random import Random
from math import prod
import numpy as np
from exact_tc_c2_tail import repair,estimate


def det(H):
    n = len(H)
    def term(p):
        sign = (-1)**sum(a > b for a,b in itertools.combinations(p, 2))
        return sign * prod(H[i][j] for i, j in enumerate(p))
    return sum(term(p) for p in itertools.permutations(range(n)))


def reference(x, W):
    rows = [[F(a) for a in row] for row in x.tolist()]
    d = len(rows[0])
    lam = sum(a*a for r in rows for a in r)/(50*d)
    H = [[sum(r[i]*r[j] for r in rows)+lam*(i==j) for j in range(d)] for i in range(d)]
    # Solve stationarity for d[j:] from scratch by Cramer's rule.
    codes = []
    ties = clipped = 0
    for w in W.tolist():
        peak = max(abs(F(a)) for a in w) or 1
        u = [3*F(a)/peak for a in w]
        q = []
        for j in range(d):
            M = [row[j:] for row in H[j:]]
            rhs = [-sum(row[i]*(q[i]-u[i]) for i in range(j)) for row in H[j:]]
            score = u[j] + F(det([[b]+r[1:] for b,r in zip(rhs,M)]),det(M))
            z = min(range(-3,4), key=lambda k:(abs(score-k),k%2))
            q.append(z)
            ties += score.denominator == 2 and abs(score)<3
            clipped += abs(score)>F(7,2)
        codes.append(q)
    return codes,ties,clipped


def cost(n,d,m,p):
    w = d - p
    cells = [(j,l) for j in range(p,d) for l in range(j+1)]
    changes = sum(i+1 for j in range(p,d) for i in range(p,j))
    total = (n+m)*d + m*p + n*d + (n+1)*len(cells) + 3*changes
    if w:
        total += m*(d+(d-1)+sum(j+3 for j in range(p,d)))
    return total


rng = Random(27211)
def cases():
    for dtype in [np.float16,np.float32,np.float64,np.int16,'>f4','>i8']:
        yield np.asarray([[3,1]],dtype=dtype),np.asarray([[169,180],[-169,-180],[0,0]],dtype=dtype)
        yield np.asarray([[1,2,-1,1]],dtype=dtype),np.asarray([[1,3,5,6],[-1,-3,-5,-6]],dtype=dtype)
    yield np.asarray([[1,2]],dtype='uint64'),np.asarray([[2**64-1,2**63+1]],dtype='uint64')
    for dtype in [np.float16,np.float32,np.float64]:
        a = np.array([[3,1,0]],dtype=dtype)
        up = np.nextafter(dtype(127),dtype(128))
        down = np.nextafter(dtype(127),dtype(126))
        yield a, np.asarray([[z,135,0] for z in [up,dtype(127),down]],dtype=dtype)
    for i in range(32):
        n,d,m = rng.randint(1,4),rng.randint(1,5),rng.randint(1,3)
        def data(k):
            value = lambda: rng.randint(-7,7)*2.0**rng.randint(-5,5)
            return np.asarray([[value() for _ in range(d)] for _ in range(k)],dtype=[np.float16,np.float32,np.float64][i%3])[:,::-1]
        X = data(n)
        if not X.any():
            X[0,0] = 1
        yield X,data(m)


count = calls = recomputed = ties = clipped = 0
for X,W in cases():
    n,d = X.shape
    m = len(W)
    Q,t,c = reference(X,W)
    count += 1
    ties += t
    clipped += c
    for p in range(d+1):
        prefix = np.array(Q,dtype=np.int8)[:,:p]
        pre = prefix.copy()
        cap = cost(n,d,m,p)
        got,stats = repair(X,W,prefix,cap)
        assert got == Q and stats['work'] == cap and np.array_equal(prefix,pre)
        recomputed += m*(d-p)
        calls += 1
assert repair([[3,1]], [[169,180]], [[2]], 100)[0] == [[2,3]]
for w in range(1,5):
    cap = cost(248,896,16,896-w)
    assert estimate(248,896,16,896-w)['work'] == cap
    print('proxy',w,cap)
print(dict(banks=count,calls=calls,recomputed=recomputed,ties=ties,clipped=clipped))
