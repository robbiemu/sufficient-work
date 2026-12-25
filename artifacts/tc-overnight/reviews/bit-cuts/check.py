"""Small independent exact checks for bit-cuts.md. Standard library only."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def full_law(means, atoms, costs):
    """Primal simplex on all joint atoms, then verify primal and affine dual."""
    order = sorted(range(len(means)), key=means.__getitem__, reverse=True)

    def column(x):
        y = (1,) + tuple(x[i] for i in order) + (0,)
        return tuple(Q(a-b) for a, b in zip(y, y[1:]))

    # Prefixes in sorted marginal order give an initial identity basis.
    basis = [atoms.index(tuple(int(j in order[:i]) for j in range(len(order))))
             for i in range(len(order)+1)]
    original = list(map(column, atoms))
    rhs = list(column(means))
    rows = list(map(list, zip(*original)))
    # Coefficients in the original row basis are read from identity columns.
    unit = basis.copy()
    corrected = [c-sum(costs[b]*v for b,v in zip(basis, a))
                 for c,a in zip(costs, original)]
    while min(corrected) < 0:
        j = next(j for j,x in enumerate(corrected) if x < 0)
        _, _, i = min((rhs[i]/row[j],basis[i],i)
                      for i,row in enumerate(rows) if row[j] > 0)
        pivot = rows[i][j]
        rows[i] = [a/pivot for a in rows[i]]
        rhs[i] /= pivot
        for k,row in enumerate(rows):
            if k != i and row[j]:
                rhs[k] -= row[j]*rhs[i]
                rows[k] = [a-row[j]*b for a,b in zip(row,rows[i])]
        corrected = [a-corrected[j]*b for a,b in zip(corrected,rows[i])]
        basis[i] = j
    assert min(rhs)>=0 and sum(rhs)==1
    for k,x in enumerate(means):
        assert sum(w*atoms[j][k] for w,j in zip(rhs,basis)) == x
    optimum = sum(w*costs[j] for w,j in zip(rhs,basis))
    dual = [costs[j]-corrected[j] for j in unit]
    def bound(a):
        return sum(u*v for u,v in zip(dual,a))
    assert all(bound(a)<=c for a,c in zip(original,costs))
    assert bound(column(means)) == optimum
    return optimum


def check(name, p, q, r, s, failure=False):
    m,n,J,L = map(len,(p,q,r,s))
    means = p + q + r + s
    c = [1-x for x in r]
    X = lambda i,j: 2*i*j-1
    W = lambda a,l: 1-2*a*l
    Z = lambda l: sum(X(i,l) for i in p)
    assert min(means)>0 and max(means)<1
    assert max(c)<=1-max(p) and min(p)>=max(s)
    assert max(c)+1-min(s)<=min(q) and max(c)<=1-max(q)
    assert min(X(i,j) for i in p+q for j in r)>0
    assert min(X(i,l) for i in p for l in s)>0
    assert min(W(a,l) for a in q for l in s)>0
    assert all(X(i,j)*Z(l)>=sum(X(a,j) for a in q)*X(i,l)
               for i,j,l in product(p,r,s)) != failure
    atoms = list(product((0,1),repeat=len(means)))
    def raw(bits):
        def error(off,cols):
            return sum((bits[i]*bits[off+j]-a*b)**2
                       for i,a in enumerate(p+q) for j,b in enumerate(cols))
        return error(m+n+J,s), error(m+n,r)
    losses = {bits: raw(bits) for bits in atoms}
    def floor(cols):
        return sum((a*b)**2-X(a,b)*(min(a,b) if X(a,b)>0 else a+b-1)
                   for a in p+q for b in cols)
    beta2,beta1 = map(floor,(s,r))
    def support(x,y):
        return full_law(means,atoms,[x*(t-beta2)+y*(u-beta1) for t,u in losses.values()])

    if failure:
        # Sharp at the second floor, including an explicit feasible law.
        law = {(0,1,1,1,0):1, (1,1,1,1,0):3, (1,0,0,0,1):1,
               (1,0,0,1,1):1, (1,1,1,1,1):4}
        assert sum(law.values())==10
        assert all(sum(w*b[i] for b,w in law.items())==10*a for i,a in enumerate(means))
        d2,d1 = [sum(w*losses[b][i] for b,w in law.items())/10 for i in range(2)]
        predicted = sum(X(a,j)*(1-j) for a in q for j in r)
        assert d2==beta2 and d1-beta1==support(8,1)==Q(31,500)<predicted==Q(11,125)
        print(name, "first excess",d1-beta1,"formula outside domain",predicted)
        return

    points = set()
    grid = sorted({0,*c})
    for values in product(grid,repeat=n+L):
        u,z = values[:n],values[n:]
        f = sum(X(a,j)*max(0,1-j-b) for a,b in zip(q,u) for j in r)
        g = sum(Z(l)*d+sum(W(a,l)*max(0,b-d) for a,b in zip(q,u)) for l,d in zip(s,z))
        cuts = sorted({0,1,*c,*u,*z,*(1-i for i in p),
                       *(a+b for a,b in zip(q,u)),*(d+1-l for l,d in zip(s,z))})
        totals = [0]*(len(means)+2)
        for left,right in zip(cuts,cuts[1:]):
            t = (left+right)*Q(1,2)
            bits = (tuple(t>=1-i for i in p)+tuple(b<=t<a+b for a,b in zip(q,u))
                    +tuple(t>=b for b in c)+tuple(not d<=t<d+1-l for l,d in zip(s,z)))
            totals = [x+(right-left)*v for x,v in zip(totals,bits+losses[bits])]
        assert tuple(totals) == means+(beta2+g,beta1+f)
        points.add((g,f))
    # The efficient hull and its supporting prices, without using a flow.
    hull = []
    for g,f in sorted(points):
        if hull and f>=hull[-1][1]:
            continue
        while len(hull)>1:
            (x,y),(a,b) = hull[-2:]
            if (a-x)*(f-b)>(b-y)*(g-a):
                break
            hull.pop()
        hull.append((g,f))
    assert len(hull)<=1+n*(len(grid)-1)
    assert hull[0][0]==support(1,0)==0 and hull[-1][1]==support(0,1)==0
    last_side = {hi:set() for hi in grid[1:]}
    for (x,y),(a,b) in zip(hull,hull[1:]):
        lam = (y-b)/(a-x)
        assert lam*x+y==support(lam,1)
        # Enumerate every cut on each interval, including all tied minimizers.
        val,previous = 0,set(range(n+L))
        for lo,hi in zip(grid,grid[1:]):
            def cut(side):
                return (sum(X(i,j) for k,i in enumerate(q) if k not in side for j in r if 1-j>=hi)
                        +lam*sum(Z(l) if n+h in side else
                                 sum(W(i,l) for k,i in enumerate(q) if k in side)
                                 for h,l in enumerate(s)))
            sides = [set(k for k,b in enumerate(word) if b)
                     for word in product((0,1),repeat=n+L)]
            best = min(map(cut,sides))
            largest = set.union(*(side for side in sides if cut(side)==best))
            assert cut(largest)==best and last_side[hi]<=largest<=previous
            last_side[hi] = largest
            previous = largest
            val += (hi-lo)*best
        assert val==lam*x+y
    print(name, len(atoms),"atoms",len(hull),"vertices"," ".join(f"({x},{y})" for x,y in hull))
    return hull


def pct(*v):
    return tuple(Q(x,100) for x in v)


pmin,pmax,qmin,qmax,rmin,rmax,smin,smax = pct(87,89,60,62,91,94,60,62)
assert 1-rmin<=1-pmax and 1-pmin<=1-smax
assert 2-smin-rmin<=qmin and 1-rmin<=1-qmax
assert 2*qmin*rmin>1 and 2*qmax*smax<1
xmin = 2*pmin*rmin-1
zmin,zmax = 2*pmin*smin-1,2*pmax*smax-1
rhs = (2*qmax*rmax-1)*zmax/zmin
assert 0<rhs<Q(39,100)<xmin and 8*zmin>1-2*qmin*smin
print("bands",xmin,rhs,"8 min Z",8*zmin,"max W",1-2*qmin*smin)

p,q,r,s = pct(90),pct(60),pct(90,95),pct(60)
h = check("five",p,q,r,s)
assert h==[(0,Q(3,200)),(Q(1,250),Q(1,250)),(Q(1,125),0)]
r2 = ((9999*r[0]+200*r[1])/10001,(-200*r[0]+9999*r[1])/10001)
assert sum(v*v for v in r)==sum(v*v for v in r2)
h2 = check("rotated",p,q,r2,s)
assert h2[-1][0]==Q(8119,1250125)<h[-1][0]
check("ties",p,(Q(131,180),)*2,pct(90,90),(Q(3,5),Q(135,212)))
check("mixed",pct(87,89),pct(60,75),pct(91,93),pct(60,65))
check("mass equality",pct(75),pct(60),pct(87,93),pct(75))
assert len(check("sharp",pct(88,88),(Q(705,1000),Q(74,100)),pct(91,93),pct(66)))==5
check("failed precheck",p,pct(80,80),pct(90),s,True)
