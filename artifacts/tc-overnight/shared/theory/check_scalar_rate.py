"""Exact arithmetic checks for scalar-rate.md, no optimizer dependencies."""
from fractions import Fraction as F
from itertools import product


def shape(b):
    h = 1<<(b-1)
    k = h-1
    R = 16*h
    a = [F(4*R**j) for j in range(k)]
    c = a[-1]*R
    return h,k,a,c


def problem(b):
    _,_,a,c = shape(b)
    return [(0,0),(c,0)]+[(v,F(4)) for v in a]


def second(k,t):
    return 16*k*t/(k+t)


def check_bits():
    for b in range(2,11):
        h,k,a,c = shape(b)
        C = F(16*k,h)
        cp = F(16)-F(12,h)
        R = 16*h
        d = 1/(100*c)
        cap = 100*c*h/d
        assert 4-min(a) == 0 and c/a[-1]==R and k==len(a)
        assert F(32*k,k+2)>cp>C>d*d/16
        assert 1/(F(8*h))+C/cp < 1
        assert 32*c*c/cap**2 <= d*d/16
        assert 16*c*c/cap**2 < d*d/(8*h)
        assert 8*d/(4-d)<F(1,h) and (4-F(1,h))**2>cp
        assert 16*F((8*h-1)**2,1+(8*h)**2)>cp
        assert (a[-1]+3)/(4-d)<(c-3)/d
        assert all((x+3)/(4-d)<(y-3)/(4+d) for x,y in zip(a,a[1:]))
        assert d*(c+3)/(4-d)<1
        assert F(8,9)+F(1,16)<1
        assert all((r,s,q)==(2,h,1) for r in (2,3) for s in (h,h+1) for q in (1,2)
                   if r*s*q <= 2*h)
    print("Split, separation and extraction margins passed for 2 through 10 bits")


def recipe(b,A,z,tau):
    h,k,a,c = shape(b)
    s = (1-tau)+(1+tau)*z*z
    y = F(4*k,k+s)
    den = 1-tau+tau*z*z
    m = min(A*A,c*(1-tau+tau*z)/den) if den else F(0)
    v = [a[0]/(1+z*z),*a[1:],m]
    U = [z*A,A]
    V = [x/A for x in v]
    W = [y/A]
    assert all(0<=x<=A for x in U+V+W)
    assert len(U)*len(V)*len(W)==1<<b
    L = 16*z*z/(1+z*z)+tau*(c-z*m)**2+(1-tau)*(c-m)**2
    E = second(k,s)
    # The low draw is the only one whose weight choice may vary.
    def evaluate(i,u,j):
        p,q = problem(b)[i]
        return (U[u]*V[j]-p)**2, (U[u]*W[0]-q)**2
    terms = [(1,evaluate(0,0,0)),(tau,evaluate(1,0,k)),(1-tau,evaluate(1,1,k))]
    terms.extend((1,evaluate(2+j,1,j)) for j in range(k))
    assert [sum(w*t[j] for w,t in terms) for j in range(2)]==[L,E]
    return U,V,W,L,E


def table_opt(b,U,V,W,E):
    """Exhaust all joint deterministic assignments. For mixtures test every edge."""
    actions = list(product(U,V,W))
    costs = []
    for a,d in problem(b):
        costs.append([((u*v-a)**2,(u*w-d)**2) for u,v,w in actions])
    points = {}
    best = None
    for key in product(range(len(actions)),repeat=len(costs)):
        price,loss = map(sum,zip(*(row[i] for row,i in zip(costs,key))))
        points[key] = price,loss
        if loss<=E and (best is None or price<best):
            best = price
    rand = best
    for key,(a,x) in points.items():
        if x>=E:
            continue
        for j in range(len(key)):
            for k in range(len(actions)):
                c,y = points[key[:j]+(k,)+key[j+1:]]
                if y>E:
                    rand = min(rand, a+(c-a)*(E-x)/(y-x))
    return best,rand,len(points)


def tests():
    count = 0
    for b in (2,3,4,5,6):
        h,k,a,c = shape(b)
        A = 10000*c*h
        for z in (F(0),c/A**2,1/A**3,F(1,65),F(1,2)):
            for tau in (F(0),F(1),F(7,11),F(1,8),F(1,2)):
                U,V,W,L,E = recipe(b,A,z,tau)
                alpha = k*E/(16*k-E)
                assert (1+z**2-alpha)/(1-z**2) == tau
                assert z*z<=alpha/2
                count += 1
        # In sum units the cap loss approaches 16c² after scaling by A⁴.
        _,_,_,L,E = recipe(b,A,c/A**2,F(1))
        assert L*A**4/(16*c*c)==A**4/(A**4+c*c)
        assert E*A**4/(32*c*c)==k*A**4/(k*A**4+2*c*c)
        # A switch at the high-budget end can beat the deterministic branch.
        tau = F(1,A**4)
        _,_,_,L,E = recipe(b,A,F(0),tau)
        assert L==c*c*tau and E==second(k,1-tau)<F(16*k,h)
        # At the shrinking second budget leave one unit of first residual.
        _,_,_,L,E = recipe(b,A,(c-1)/A**2,F(1))
        assert 1<L<1+16*c*c/A**4 and E<32*c*c/A**4
    print("Cap recipes",count,"including both endpoint approaches and positive budgets")
    for b in (2,3):
        h,k,a,c = shape(b)
        A = 10000*c*h
        # Three exact budgets, four different book tables.
        for z,t in ((c/A**2,F(1)), (F(0),F(1,A**4)), (F(0),F(0))):
            U,V,W,L,E = recipe(b,A,z,t)
            best,rand,n = table_opt(b,U,V,W,E)
            assert rand==L and (best==L if t in (0,1) else best>L)
        U,V,W = [A],[F(2,A)]+[v/A for v in a[1:]]+[c/A],[0,F(4,A)]
        assert table_opt(b,U,V,W,0)[:2]==(8,8)
        print("Joint assignment and edge checks",b,"bits",n,"per table, 4 tables")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_bits()
    tests()
