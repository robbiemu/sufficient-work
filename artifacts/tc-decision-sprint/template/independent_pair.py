from fractions import Fraction as Q
from itertools import product

def exp_bounds(x):
    # Consecutive positive terms after order K+1 have ratio at most |x|/(K+2).
    K, v = 70, abs(x)
    assert v < K+2
    total = term = Q(1)
    for i in range(1, K+1):
        term = term*v/i
        total += term
    upper = total+(term*v/(K+1))/(1-v/(K+2))
    return (1/upper, 1/total) if x < 0 else (total, upper)

def norm(a):
    weights = [exp_bounds(x) for x in a]
    lo, hi = map(sum, zip(*weights))
    return [(l/hi, h/lo) for l,h in weights]

def score(a,b,y):
    # class 0 = t, class 3 = j
    lower = upper = Q(0)
    for i, (p, q) in enumerate(zip(norm(a),norm(b))):
        terms = [(pi - (y==i))*(qi - (i==0)) for pi,qi in product(p,q)]
        lower += min(terms)
        upper += max(terms)
    return lower, upper

weights = [(0,0,0),(-Q(15,4),13,-8),(-28,32,-8),(2,0,0)]
D = sum((a+i*b+i*i*c-4+3*(i%2))**2+(b+2*i*c+Q(3*(i%2),i))**2+(c+8)**2
        for i,(a,b,c) in enumerate(weights[1:3],1))
assert D==Q(1,16)
margins=[]
for s,j,z,flip,peer in product((1,2), (-Q(1,4096), Q(0), Q(1,4096)), (-Q(1,40),Q(1,40)), (False,True), (-3,0,3)):
    u=s+j
    own = (3 if s==1 else -3) if flip else 0
    delta = [0,own,peer,0] if s==1 else [0,peer,own,0]
    a = [x+u*(b+d/u)+(u*u+z)*c for (x,b,c),d in zip(weights,delta)]
    b = [Q(w[0]) for w in weights]
    for y in range(4):
        lo,hi=score(a,b,y)
        accept = (y==0 or (y in (1,2) and (s%2 != flip)))
        gap=lo-Q(1,4) if accept else Q(1,4)-hi
        assert gap>Q(1,96)
        margins.append(gap)
        if j==0 and peer==0 and z==(-Q(1,40) if s==1 else Q(1,40)) and y==s:
            print('s',s,'flip',flip,'own_logit',a[s],'score_micro_bounds',(lo*10**6)//1,-((-hi*10**6)//1))
print('checked',len(margins),'gap_micro_floor',(min(margins)*10**6)//1)
