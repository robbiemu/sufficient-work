"""Exact rational stress test of the mixed coefficient and positive-mass gates."""
from fractions import Fraction as Q
from math import isqrt
import json
import random


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def norm_ceil(a):
    z = dot(a,a)
    scale = 10**9
    n = isqrt((z.numerator*scale**2)//z.denominator)
    return Q(n+int(Q(n*n,scale**2)<z),scale)


def gates(a, g, hv, cols, obs, masses, cut):
    # H, T can be arbitrary: e = Hh/n - H T (T' h)/n exactly.
    e = [ai-dot(hi,g) for ai,hi in zip(a,hv)]
    approx = [[dot(col, hj) for hj in zip(*hv)] for col in cols]
    exact = [dot(a,c) for c in cols]
    tail = [j for j in range(len(cols)) if j not in obs]
    groups = [tail[::2],tail[1::2]]
    coarse = norm_ceil(a)*max(norm_ceil(cols[j]) for j in tail)
    lower, upper = [], []
    for group in groups:
        if not group:
            continue
        rr = max(norm_ceil(cols[j]) for j in group)
        spans = [(min(approx[j][d] for j in group),max(approx[j][d] for j in group)) for d in range(len(g))]
        lo = sum(min(gi*x,gi*y) for gi,(x,y) in zip(g,spans))-norm_ceil(e)*rr
        hi = sum(max(gi*x,gi*y) for gi,(x,y) in zip(g,spans))+norm_ceil(e)*rr
        lo,hi=max(-norm_ceil(a)*rr,lo),min(norm_ceil(a)*rr,hi)
        assert all(lo<=exact[j]<=hi for j in group)
        lower.append(lo)
        upper.append(hi)
    observed = [exact[j]-cut for j in obs]
    total = sum(masses[j]*(exact[j]-cut) for j in obs)
    oracle = dot(masses,exact)/sum(masses) - cut
    def outcome(lo,hi,weighted):
        smin = total if weighted else min(observed)
        smax = total if weighted else max(observed)
        yes = lo>cut and smin>0
        no = hi<cut and smax<0
        if yes: assert oracle>0
        if no: assert oracle<0
        return int(yes)-int(no)
    return [outcome(l,h,w) for l,h,w in [
        (-coarse,coarse,False),(-coarse,coarse,True),
        (min(lower),max(upper),False),(min(lower),max(upper),True)]]


def main():
    # A CE head realizes these two validation softmax rows and arbitrary
    # positive candidate masses since the three feature rows are independent.
    val = [[Q(v,100) for v in row] for row in [(-90,60,23,6,1),(60,-90,23,1,6)]]
    cols = list(map(list,zip(*val)))
    # First feature column v1=(8,12), choose the second G-orthogonal
    # to v1 with norm < 1, where G = D D.T. The candidate is (.1,0,1).
    # Both prescribed validation rows and equal candidate logits are then
    # realizable by one linear head. The first right singular vector is e1.
    v1 = [Q(8), Q(12)]
    gram = [[dot(dj,di) for dj in val] for di in val]
    gv1 = [dot(grow,v1) for grow in gram]
    scale = sum(abs(t) for t in gv1)+1
    v2 = [gv1[1]/scale, -gv1[0]/scale]
    assert dot(gv1,v2)==0 and dot(gv1,v1)>dot(v2,[dot(row,v2) for row in gram])
    a,g,hv=[Q(2,5),Q(3,5)],[Q(1,10)],[[Q(4)],[Q(6)]]
    cut = Q(41,1000)
    modes = gates(a,g,hv,cols,[0,1,2],[Q(1)]*5,cut)
    assert modes==[0,0,0,-1]
    # Even the stronger rank-free positive-mass gate or null-axis centered
    # residual gate cannot certify that the unseen classes are below cut.
    assert max(a)*sum(cols[3])>cut and dot(a,cols[3])<cut
    assert max(a)*sum(cols[4])>cut and dot(a,cols[4])<cut
    mean = sum(a)/2
    assert (cut-mean*sum(cols[3]))**2 < dot(cols[3],cols[3])*sum((v-mean)**2 for v in a)
    assert sum(max(cols[3][i],cols[4][i])*val_i for i,val_i in enumerate(a))>cut
    # The same hidden numerator can have a different sign if unseen mass
    # opposes it. Blindly using the observed signed numerator fails.
    assert sum([Q(1)*Q(1), Q(101)*Q(-1)]) < 0
    rng=random.Random(8729)
    cases=ties=0
    certified=[0]*4
    for _ in range(160):
        n,r,c=3,2,7
        def frac(): return Q(rng.randint(-6,6),5)
        a=[frac() for _ in range(n)]
        g=[frac() for _ in range(r)]
        hv=[[frac() for _ in range(r)] for _ in range(n)]
        probs=[[Q(rng.randint(1,10)) for _ in range(c)] for _ in range(n)]
        val=[]
        for p in probs:
            den=sum(p)
            p=[x/den for x in p]
            p[rng.randrange(c)]-=1
            val.append(p)
        cols=list(map(list,zip(*val)))
        obs=sorted(range(c),key=lambda j:dot(cols[j],cols[j]),reverse=True)[:2]
        masses=[Q(rng.choice([1,7,10**10])) for _ in range(c)]
        z=[dot(a,col) for col in cols]
        exact=dot(masses,z)/sum(masses)
        for cut in (min(z)-1,max(z)+1,Q(0),exact,exact-Q(1,10**10),exact+Q(1,10**10)):
            result=gates(a,g,hv,cols,obs,masses,cut)
            if cut==exact:
                assert result==[0]*4
                ties+=1
            certified=[v+int(bool(s)) for v,s in zip(certified,result)]
            cases+=1
    print(json.dumps(dict(ce_rank_one_joint_only=modes,signed_mass_toy_abstains=True,rational_tests=cases,
                          exact_ties=ties,certified=certified,disagreements=0)))

if __name__=="__main__":
    main()
