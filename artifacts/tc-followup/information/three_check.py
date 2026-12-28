"""Explicit 64-row instance for three-queries.md and margin.md. No model data."""
from fractions import Fraction as F
from itertools import combinations

N,K = 64,16
R = N-1
L = 4*(N+1)
RHO = F(4,5)
RAD = F(1,320)


def dot(u,v):
    return sum(x*y for x,y in zip(u,v,strict=True))


def affine():
    # Each line is (intercept,slope), with query extremes 0 and L.
    lines = [(0,0)]
    for j in range(1,K):
        lines.extend(((-2*(2*j-1),2),(2*j,-1)))
    lines.append((-(2*K-1),1))
    for s in range(1,R-2*K+1):
        a,b = lines[-1]
        d = F(1,R-2*K+1)
        lines.append((a-(2*K+s)*d,b+d))
    lines.append((-1024,0))
    assert len(lines)==N
    return lines


def states():
    lines = affine()
    def winners(t):
        values = [a+t*b for a,b in lines]
        order = sorted(range(N),key=lambda i:(-values[i],i))
        return frozenset(order[:K]),values[order[K-1]]>values[order[K]]
    points = {F(),F(N+1),F(L)}
    for (a,b),(c,d) in combinations(lines,2):
        if b!=d and 0<=F(c-a,b-d)<=L:
            points.add(F(c-a,b-d))
    knots = sorted(points)
    grid = sorted(points|{(a+b)/2 for a,b in zip(knots,knots[1:])})
    states,seen = [],[]
    for t in grid:
        mask,strict = winners(t)
        if not seen or mask!=seen[-1]:
            seen.append(mask)
        if strict and 0<t<N+1 and (not states or states[-1][1]!=mask):
            states.append((t,mask))
    assert seen==[s for t,s in states] and len(set(seen))==R
    assert all(N-1 not in s for s in seen)
    print("grid partition points",len(knots),"states",len(states),"endpoint samples",states[0][0],states[-1][0])
    # Public prescribed blocks. A fourth positive square root fills each head to unit norm.
    bound = 0
    for a,b in lines:
        v = [F(a,4096),F(a+L*b,4096),F(a,4096)]
        w = [v[0],v[0],v[1]]
        assert dot(v,v)<1
        d = [u-t for u,t in zip(w,v)]
        bound = max(bound,1+dot(d,d))
        for t,_ in states:
            assert (1-t/L)*v[0]+t/L*v[1]==F(a+b*t,4096)
    assert bound<=2 and 2*(N+1)<L
    print("prescribed squared norm factor at most",2)
    return seen


def left_inverse(sets):
    # D_i = h_i - h_0, written in the coordinates of the winner sums.
    diffs = {0:[0]*R}
    for j,(a,b) in enumerate(zip(sets,sets[1:])):
        [u],[v] = list(a-b),list(b-a)
        assert (u in diffs) != (v in diffs)
        if u in diffs:
            i,t,s = v,u,1
        else:
            i,t,s = u,v,-1
        d = diffs[i] = diffs[t].copy()
        d[j+1] += s
        d[j] -= s
    assert set(diffs)==set(range(R))
    # Scale the desired inverse A by K so every certificate entry is integral.
    base = [int(j==0)-sum(diffs[i][j] for i in sets[0]) for j in range(R)]
    a = [[base[j]+K*diffs[i][j] for j in range(R)] for i in range(R)]
    a.append([-sum(col) for col in zip(*a)])
    assert all(sum(col)==0 for col in zip(*a))
    for i,z in enumerate(sets):
        assert all(sum(a[t][j] for t in z)==K*(j==i) for j in range(R))
    size = F(max(sum(map(abs,row)) for row in a),K)
    print("maximum absolute row sum of inverse",size)
    return size


def certify(size):
    # For every symmetric U within RAD of R in each entry use T = gamma U.
    # In basis [mean, contrasts] subtract the prescribed block Gram.
    contrast = 2*K*(1-F(K,N))
    gap = 1-RHO-R*RAD
    assert gap>0
    for e in range(1,80):
        gamma = F(1,2**e)
        eps = F(1,2**(e+4))
        p = 2*eps*eps
        y = gamma*(1+RAD)*size**2
        mean = 1-y-p
        small = gamma*gap-R*p*contrast**2
        side = contrast*(y/2+p)
        if mean>0 and mean*small>R*side**2:
            print("gamma",gamma,"epsilon",eps,"entry radius",RAD,"gap",gap)
            print("linear",N*(N-1)//2,"bits",R*(R-1)//2)
            return
    raise ArithmeticError("no feasible scale")


def margin():
    def determinant(d):
        return (1-RHO+d)*(1+(R-1)*(RHO-d))-4*RHO*d*(R**2//4)
    lo,hi = F(3226629203,10**12),F(3226629204,10**12)
    assert 0<RAD<lo<hi<1-RHO and determinant(lo)>0>determinant(hi)
    print("shattering margin supremum between",lo,hi)
    assert 246==sum(N-i for i in range(1,5))
    assert 610==sum(i*(N-i) for i in range(1,5))
    assert 277==246+(K*(N-K)-610)//5
    assert 1111==2*278+555


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    certify(left_inverse(states()))
    margin()
