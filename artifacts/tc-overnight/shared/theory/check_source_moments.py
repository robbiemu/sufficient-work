"""Exact finite tests for source-moments.md. No solver dependency."""
from fractions import Fraction as Q
from itertools import product


def line(left,right,budget):
    if left[1]>right[1]:
        left,right = right,left
    if left[1]>budget:
        return None
    if right[0]>=left[0]:
        return left[0]
    if right[1]<=budget:
        return right[0]
    return left[0]+Q(budget-left[1],right[1]-left[1])*(right[0]-left[0])


def best(pairs,budget):
    return min((v for a,b in product(pairs,repeat=2) if (v:=line(a,b,budget)) is not None),default=None)


def one_draw():
    # X=(1,1), the two requests are e1 and e2. One index per encoder.
    weights = [(1,0),(0,1)]
    alt = (Q(1,5),)*2
    inputs = [[e,alt] for e in weights]
    def pair(w,ys):
        return tuple((1-sum(u*v for u,v in zip(w,y)))**2 for y in ys)
    modes = [[pair(w,ys) for w in weights] for ys in product(*inputs)]
    all_pairs = sum(modes,[])
    for t in range(-1,53):
        B = Q(t,50)
        private = min((x for a in modes if (x:=best(a,B)) is not None),default=None)
        public = best(all_pairs,B)
        deterministic = min((x for x,y in all_pairs if y<=B),default=None)
        if t<0:
            assert public is private is deterministic is None
            continue
        cap = Q(16,25)
        assert private==(min(cap,1-B) if B<cap else 0)
        assert public==max(0,cap-B)
        assert deterministic==(cap if B<cap else 0)
    print("three bits, 54 budgets, B=1/2 deterministic, private, coordinated",Q(16,25),Q(1,2),Q(7,50))


def hidden():
    # Column laws here are the same two public scalar words 0 and 1.
    # Each tuple in a rule gives the probability of sending one by source ID.
    mass = [Q(2,5),Q(3,5)]
    x = [Q(1,4),Q(5,4),Q(9,10)]
    y = [[Q(-1,2),Q(4,5)],[Q(1,5),Q(3,2)]]
    dx = [[Q(1,2),Q(1,4),Q(1,4)],[Q(1,5),Q(2,5),Q(2,5)]]
    dy = [[[Q(1,4),Q(3,4)],[Q(4,5),Q(1,5)]],
          [[Q(2,3),Q(1,3)],[Q(1,4),Q(3,4)]]]
    Xrules = list(product([0,1],[Q(1,4),Q(3,4)],[0,1]))
    # Request 2 must use the stipulated randomized first entry.
    Yrules = [list(product([0,1],repeat=2)),list(product([Q(1,3)],[0,1]))]
    def loss(t,U,V):
        direct = moment = Q(0)
        for prob,px,py in zip(mass,dx,dy[t]):
            assert sum(px)==sum(py)==1
            for a,pa,u in zip(x,px,U):
                for b,pb,v in zip(y[t],py,V):
                    # Enumerate all word pairs and square the actual residuals.
                    for i,w in enumerate([1-u,u]):
                        for j,r in enumerate([1-v,v]):
                            direct += prob*pa*pb*w*r*(a*b-i*j)**2
            def data(s,p,l):
                return (sum(a*a*b for a,b in zip(s,p)),sum(b*c for b,c in zip(p,l)),
                        sum(a*b*c for a,b,c in zip(s,p,l)))
            A,P,C = data(x,px,U)
            B,R,S = data(y[t],py,V)
            moment += prob*(A*B+P*R-2*C*S)
        assert direct==moment
        return direct
    table = [{(u,v):loss(t,u,v) for u in Xrules for v in Yrules[t]} for t in (0,1)]
    segments = [[(table[0][u,v],table[1][u,w]) for u in Xrules] for v,w in product(*Yrules)]
    # Condition on X without knowing the latent class, even when it is correlated.
    alpha = [1,-2,4,-3]
    def support(u):
        return sum((alpha[2*z]+alpha[2*z+1]*a)*dx[z][i]*u[i]
                   for z in range(2) for i,a in enumerate(x))
    exact = max(map(support,Xrules))
    at_atoms = sum(max(sum((alpha[2*z]+alpha[2*z+1]*a)*dx[z][i]*r
                           for z in range(2)) for r in {u[i] for u in Xrules})
                   for i,a in enumerate(x))
    revealed = sum(max(sum((alpha[2*z]+alpha[2*z+1]*a)*dx[z][i]*u[i]
                           for i,a in enumerate(x)) for u in Xrules) for z in range(2))
    assert revealed>exact==at_atoms
    for v in segments:
        for p,q in [(0,1),(1,0),(1,1),(3,2)]:
            assert min(p*a+q*b for a,b in v)==min(
                p*a+q*b for (a,b),u in zip(v,Xrules) if all(
                    p*a+q*b<=p*c+q*d for (c,d),w in zip(v,Xrules)
                    if sum(t!=s for t,s in zip(u,w))==1))
    print("hidden classes, local-rule loss checks",sum(map(len,table)),
          "support",exact,"class revealed",revealed,"fixed private policies",len(segments))


def posterior():
    # 1 by 2 weight, 2 by 1 inputs. Index-based probabilities are allowed
    # to be fractional. The two sources in each product are independent.
    x = [(3,1),(-1,2),(0,-2)]
    y = [(1,4),(2,-2),(-1,3),(0,0)]
    dot = lambda a,b:sum(i*j for i,j in zip(a,b))
    def words(values,c):
        return [(v,i,Q(w,len(c))) for v,g in zip(values,c)
                for i,w in enumerate((1-g,g)) if w]
    def feature(events):
        data = []
        for i in (0,1):
            block = [(v,w) for v,j,w in events if j==i]
            p = sum(w for v,w in block)
            if p:
                m = tuple(sum(w*v[k] for v,w in block) for k in [0,1])
                data.append((p,m))
        return [[sum(m[a]*m[b]/p for p,m in data) for a in range(2)] for b in range(2)]
    count = 0
    for u in product([Q(0),Q(1,3),Q(1)],repeat=3):
        for v in product([0,1],repeat=4):
            xx,yy = words(x,u),words(y,v)
            A,B = feature(xx),feature(yy)
            gain = sum(A[i][j]*B[j][i] for i in (0,1) for j in (0,1))
            estimate = {}
            for (p,i,a),(q,j,b) in product(xx,yy):
                wt,obs = estimate.get((i,j),(0,0))
                estimate[i,j] = wt+a*b,obs+a*b*dot(p,q)
            assert sum(w for w,s in estimate.values())==1
            assert gain==sum(s*s/w for w,s in estimate.values())
            count += 1
    print("posterior gain comparisons",count)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    one_draw()
    hidden()
    posterior()
