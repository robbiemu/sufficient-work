"""Independent exact checks for the shared-row result. No imported census or LP."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, permutations, product
from math import floor, ceil
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'coupling' / 'words'))
import words as impl


def dot(row, x):
    return sum(a * b for a, b in zip(row, x, strict=True))


@cache
def contacts(p, d):
    """Laws in units of 1/(2d) sufficient for every linear cost, 2 or 3 bits."""
    a, b = p[:2]
    intercept = (2*(d-a-b), 2*b, 2*a, 0)
    slope = (1, -1, -1, 1)
    lo, hi = 2*max(0, a+b-d), 2*min(a, b)
    knots = {lo, hi}
    if len(p) == 2:
        return tuple(tuple(x + q*y for x, y in zip(intercept, slope)) for q in sorted(knots))
    assert len(p) == 3
    need = 2*p[-1]
    for mask in product((0, 1), repeat=4):
        denom = dot(mask, slope)
        if denom:
            q, remainder = divmod(need - dot(mask, intercept), denom)
            assert not remainder
            if lo <= q <= hi:
                knots.add(q)
    laws = set()
    for q in knots:
        cap = [x + q*y for x, y in zip(intercept, slope)]
        for order in permutations(range(4)):
            left = need
            m = [0]*8
            for i in order:
                m[2*i+1] = min(cap[i], left)
                m[2*i] = cap[i] - m[2*i+1]
                left -= m[2*i+1]
            assert left == 0 and sum(m) == 2*d
            laws.add(tuple(m))
    return tuple(sorted(laws))


@cache
def scores(row, p, d):
    """Second moment minus squared mean in units of 1/(2d^2)."""
    t = dot(row, p)
    sq = [dot(row, w)**2 for w in product((0, 1), repeat=len(p))]
    return tuple(d*dot(m, sq) - 2*t*t for m in contacts(p, d))


def smallest(W):
    k = len(W)
    for i, j in combinations(range(k), 2):
        for a, b in combinations(W, 2):
            if a[i]*b[i]*a[j]*b[j] == -1:
                return ((a[i], a[j]), (b[i], b[j])), (i, j)
    if k == 3:
        a, b, c = W
        pos = sum(a[i]*b[(i+1)%3]*c[(i-1)%3] for i in range(3))
        neg = sum(a[i]*b[(i-1)%3]*c[(i+1)%3] for i in range(3))
        if abs(pos-neg) > 1:
            return W, (0, 1, 2)
    return (), ()


@cache
def tiny(active, B):
    # x = v / 16384, tiny direction displaces the last basis measurement.
    v = next(s for s in product((-1, 1), repeat=len(B))
             if tuple(dot(a, s) for a in B) == (0,)*(len(B)-1)+(2,))
    # Any law at all floors forces every draw to lie on the inverse image
    # of 0 or e_last. Check this support directly.
    candidates = list(product(*[(0, s) for s in v]))
    assert [z for z in candidates if all(dot(a, z)==0 for a in B[:-1])
            and dot(B[-1], z) in (0, 1)] == [(0,)*len(B)]
    # Use two atoms of mass 1/16384 with the rest at zero. Seek each placement.
    possible = set()
    for z in candidates:
        w = tuple(a-b for a, b in zip(v, z))
        possible.add(tuple(dot(a, z)**2+dot(a, w)**2-abs(dot(a, v)) for a in active))
    for row in B:
        copies = {row, tuple(-x for x in row)}
        assert tuple(2*int(a in copies) for a in active) in possible


def census(k):
    orders, regions = Counter(), Counter()
    representatives = set()
    for item in product((-1, 0, 1), repeat=k*k):
        W = tuple(item[i:i+k] for i in range(0, k*k, k))
        B, cols = smallest(W)
        orders[len(B)] += 1
        if B:
            tiny(tuple(tuple(a[i] for i in cols) for a in W), B)
        if len(B) != k:
            continue
        representatives.add(tuple(sorted(min(a,tuple(-u for u in a)) for a in B)))
        for p in product((1, 2, 3), repeat=k):
            F0 = [2*(dot(a,p)%4)*(4-dot(a,p)%4) for a in W]
            L4 = sum(abs(dot(a,p)-2*sum(a)) for a in W)
            excess = 8*max(0,4-L4)
            table = tuple(zip(*(scores(a,p,4) for a in W)))
            assert all(all(u >= f for u,f in zip(cost,F0)) for cost in table)
            total = min(map(sum, table))
            assert total == sum(F0)+excess
            for i in range(k):
                coords = [cost[i] for cost in table if sum(cost)==total]
                assert (min(coords), max(coords)) == (F0[i], F0[i]+excess)
                regions[(L4>4)-(L4<4)] += 1
    assert orders == ({0:73, 2:8} if k==2 else {0:10155, 2:9336, 3:192})
    assert regions == ({-1:144} if k==2 else {-1:10944, 0:3456, 1:1152})
    print('order', k, 'TU / minimum bad order two / three', orders[0], orders[2], orders[3],
          'tiny', orders[2]+orders[3], 'inside / on / outside', *(regions[i] for i in (-1,0,1)))
    for W in sorted(representatives):
        for p in product((1,2,3), repeat=k):
            for i in range(k):
                audit(W,[int(i==j) for j in range(k)],p,4)
    print('API checks up to signed row permutations', len(representatives)*3**k*k)


def validate(W, tags, x, point):
    y, z, law = point
    assert sum(law.values()) == 1 and min(law.values()) > 0
    for i, mean in enumerate(x):
        assert all(w[i] in (floor(mean),ceil(mean)) for w in law)
        assert sum(w[i]*q for w,q in law.items()) == mean
    err = [0,0]
    for row,t in zip(W,tags,strict=True):
        err[t] += sum(q*(dot(row,w)-dot(row,x))**2 for w,q in law.items())
    assert err == [z,y]


def audit(W, tags, p, d, curve=None):
    """Check all supporting directions via each segment and the two axes."""
    x = tuple(F(i,d) for i in p)
    if curve is None:
        curve = impl.curve(W,tags,x)
    table = zip(*(scores(a,tuple(i%d for i in p),d) for a in W))
    poly = {(F(dot(tags,c),2*d*d), F(sum(c)-dot(tags,c),2*d*d)) for c in table}
    assert curve[0][0] == min(a for a,b in poly)
    assert curve[-1][1] == min(b for a,b in poly)
    assert impl.at(curve,curve[0][0]-F(1,100)) is None
    assert impl.at(curve,curve[-1][0]+1) == curve[-1]
    for point in curve:
        validate(W,tags,x,point)
        assert impl.at(curve,point[0])[:2] == point[:2]
    for (s,u,_), (t,v,_) in zip(curve, curve[1:]):
        assert s < t and u > v
        assert min((u-v)*(a-s)+(t-s)*(b-u) for a,b in poly) == 0
        mid = impl.at(curve,F(s+2*t,3))
        assert mid[:2] == (F(s+2*t,3),F(u+2*v,3))
        validate(W,tags,x,mid)
    return curve


def glue():
    # Blocks XY and YZ have opposite preferred prices, and a nonfair shared bit.
    A = [(1,1),(1,1),(1,-1)]
    B = [(1,1),(1,-1),(1,-1)]
    tA, tB = [0,0,1], [0,1,1]
    left = audit(A,tA,(10,12),30)
    right = audit(B,tB,(12,-5),30)
    nodes = []
    for i,j in [(0,0),(1,0),(1,1)]:
        a,b,h = left[i]
        c,e,g = right[j]
        law = {(x,y,z):r*s/F(2 if y else 3,5)
               for (x,y),r in h.items() for (w,z),s in g.items() if w==y}
        nodes.append((a+c,b+e,law))
    W = [(x,y,0) for x,y in A]+[(0,y,z) for y,z in B]
    pts = audit(W,tA+tB,(10,12,-5),30,nodes)
    print('glued shared bit 2/5', [(str(s),str(t)) for s,t,_ in pts])


def interpolate(rows):
    """Affine minorant coefficients through five proposed contacts in four bits."""
    A = [list(map(F,row)) for row in rows]
    for i in range(5):
        k = next((k for k in range(i,5) if A[k][i]),None)
        if k is None:
            return
        A[i],A[k] = A[k],A[i]
        A[i] = [v/A[i][i] for v in A[i]]
        for k in range(5):
            if k != i:
                A[k] = [a-A[k][i]*b for a,b in zip(A[k],A[i])]
    return tuple(row[-1] for row in A)


def dual4(W,tags,x,pt,price):
    """Search directly under a lifted 16-word cost table, without a minor test."""
    y,z,law = pt
    value = price[0]*z+price[1]*y
    target = value + sum(price[t]*dot(a,x)**2 for a,t in zip(W,tags))
    cost = {w:sum(price[t]*dot(a,w)**2 for a,t in zip(W,tags))
            for w in product((0,1),repeat=4)}
    assert 2 <= len(law) <= 5
    for extra in combinations(cost.keys()-law.keys(),5-len(law)):
        plane = interpolate([(1,)+w+(cost[w],) for w in tuple(law)+extra])
        if plane and all(dot(plane,(1,)+w) <= c for w,c in cost.items()):
            assert dot(plane,(1,)+x) == target
            return
    raise AssertionError('missing affine support')


def four():
    B = [(1,1,1,1),(1,1,0,0),(1,0,1,0),(1,0,0,1)]
    W, tags = [(1,1,0,1),(0,0,0,0)], [1,0]
    for row,(u,v) in zip(B,[(0,4),(1,2),(2,1),(5,0)]):
        W.extend([row]*u + [tuple(-x for x in row)]*v)
        tags.extend([0]*u + [1]*v)
    knots = []
    for p in [(8,8,8,8),(11,8,8,8),(12,8,8,8),(13,8,8,8),(14,10,14,10),
              (2,14,14,14),(3,15,4,11),(15,15,15,15)]:
        x = tuple(F(i,16) for i in p)
        curve = impl.curve(W,tags,x)
        knots.append(len(curve))
        for pt in curve:
            validate(W,tags,x,pt)
        dual4(W,tags,x,curve[0],(0,1))
        dual4(W,tags,x,curve[-1],(1,0))
        for a,b in zip(curve,curve[1:]):
            slope = (a[1]-b[1])/(b[0]-a[0])
            assert slope > 0
            dual4(W,tags,x,a,(slope.denominator,slope.numerator))
            validate(W,tags,x,impl.at(curve,(a[0]+b[0])/2))
    assert knots[:4] == [4,4,1,1]
    print('four-bit dense row plus odd triple, affine support on all 16 words, knots',knots)


def examples():
    B = [(1,1,0),(1,0,1),(0,1,1)]
    W = [B[0]]*3 + [B[1]]*2 + [B[2]]*3 + [(1,1,1),(1,0,0)]
    t = [1,1,1,0,1,0,0,0,0,1]
    pts = audit(W,t,(1,1,1),2)
    assert impl.at(pts,F(3,4))[1] == F(9,4)
    for i in (-1,0,1):
        assert len(audit(W,t,(3072+i,3072,2048),4096)) == (3 if i<0 else 1)
    print('repeated triangle',len(pts),'knots, 3/4 gives 9/4, distance-one neighbors 3 1 1')
    rows = [tuple((-1)**i*j for j in v) for i,v in enumerate(W)]
    rows += [(0,0,0), B[2], B[0]]
    for p in product((-7,0,1,4,6,8), repeat=3):
        audit(rows,t+[0,1,0],p,8)
    print('signed copies, odd and zero rows, deterministic shifts, 216 inputs')
    M = [(1,1,0,1),(1,0,1,-1),(0,1,1,0)]
    X = (F(1,2),)*3+(0,)
    assert smallest(tuple((a[0],a[-1]) for a in M[:2]))[0]
    got = impl.curve(M,[0,0,1],X)
    assert [s[:2] for s in got] == [(0,1),(1,0)]
    for point in got:
        validate(M,[0,0,1],X,point)
    print('inactive column masks determinant -2, active split triangle still gives (0,1) (1,0)')
    M = [(1,1,0),(1,-1,0),(1,0,1),(0,1,-1)]
    x = (F(1,2),)*3
    try:
        impl.curve(M,[0,1,0,0],x)
        raise AssertionError('proper obstruction accepted')
    except impl.Outside:
        pass
    # Direct complementary laws, and a global check of both contacts and the segment.
    corners = [(0,2,{(0,0,0):F(1,2),(1,1,1):F(1,2)}),
               (1,0,{(1,0,0):F(1,2),(0,1,1):F(1,2)})]
    audit(M,[0,1,0,0],(1,1,1),2,corners)
    print('overlap refused, global line from (0,2) to (1,0)')
    assert [2*k*(1+n) for k,n in [(2,2),(3,10),(3,4),(4,4)]] == [12,66,30,40]
    for W,t,x in [([],[],[0]), ([()],[0],[]), ([(1,)],[],[0]), ([(1,)],[2],[0]),
                  ([(1,0)],[0],[0]), ([(2,)],[0],[0]), ([(1,)],[0],[0.5]),
                  ([(1,)],[0],[-2]), ([(1+0j,)],[0],[0])]:
        try:
            impl.curve(W,t,x)
        except ValueError:
            continue
        raise AssertionError('invalid input accepted')
    try:
        impl.at(got,0.5)
    except ValueError:
        print('nine invalid calls and a floating budget rejected')
    else:
        raise AssertionError('floating budget accepted')


def float_regression():
    # The initial revision accepted these ternary entries but returned floats.
    old_path = Path(impl.__file__).parents[1] / 'words-first' / 'words.py'
    spec = spec_from_file_location('old', old_path)
    old = module_from_spec(spec)
    spec.loader.exec_module(old)
    x = (F(1,3),)*2
    maps = [(1.,1.),(1.,-1.)]
    before = old.curve(maps,[0,1],x)
    assert before[0][1] != F(8,9)
    try:
        old.at(before,F(1,3))
    except TypeError:
        print('first revision lost exact endpoint and raised TypeError')
    else:
        raise AssertionError('expected the original defect')
    pts = impl.curve(maps,[0,1],x)
    assert pts[0][1] == F(8,9)
    result = impl.at(pts,F(1,3))
    assert result[:2] == (F(1,3),F(5,9))
    validate([(1,1),(1,-1)],[0,1],x,result)
    print('ternary float representations handled exactly')


if __name__ == '__main__':
    assert __debug__
    census(2)
    census(3)
    examples()
    glue()
    four()
    float_regression()
