"""Exact top-k pairs throughout a three-dimensional simplex, including tie faces.

Vertices are unnormalized integer barycentric vectors in the original simplex.
Incidence words record active inequalities, including open cuts in the closure.
"""
from functools import lru_cache, reduce
from math import gcd
from operator import and_


def primitive(w):
    d = gcd(*w)
    assert d > 0 and min(w) >= 0
    return tuple(x//d for x in w)


def simplex(radius):
    den,num = radius.denominator,radius.numerator
    assert 0 < num <= den
    return [(primitive(tuple(den-num+4*num*(i==j) for j in range(4))), 15 ^ (1<<i))
            for i in range(4)]


def center(v):
    return primitive([sum(x) for x in zip(*(p for p,_ in v))])


def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]+p[3]*q[3]


def crossing(v, h):
    # Vertices on opposite ends of each cut edge.
    out = []
    pos = [j for j,x in enumerate(h) if x>0]
    neg = [j for j,x in enumerate(h) if x<0]
    for i in pos:
        a,f = v[i]
        for j in neg:
            b,g = v[j]
            t = f & g
            if any(t & s == t for k,(_,s) in enumerate(v) if k != i and k != j):
                continue
            point = primitive([h[i]*y-h[j]*x for x,y in zip(a,b)])
            out.append((point,t))
    return out


def cut(v, h, edges, reverse, bit, strict):
    # Normal branch h >= 0. Reverse branch -h > 0 uses the same closure.
    if reverse:
        strict |= bit
    z = [(p,s if x else s|bit) for (p,s),x in zip(v,h) if (x <= 0 if reverse else x >= 0)]
    z.extend((point,f|bit) for point,f in edges)
    if z and not (strict & reduce(and_,(s for _,s in z))):
        return z,strict
    return None


def split(v, scores, orders, k, fixed):
    n = len(orders[0])
    # Any strict reversal is a real cut. A priority tie at a boundary may
    # be attainable only on a proper face or excluded by an earlier test.
    face = None
    for m,order in enumerate(orders):
        yes,no = order[:k],order[k:]
        for keys in scores:
            z = keys[m]
            i,j = min(yes,key=z.__getitem__),max(no,key=z.__getitem__)
            if z[i] < z[j]:
                test = (m,min(i,j),max(i,j))
                assert test not in fixed
                return test
            if z[i] == z[j] and face is None:
                boundary = [t for t in no if z[t]==z[i]]
                for a in yes:
                    if z[a] != z[i]:
                        continue
                    for b in boundary:
                        if a > b and (m,b,a) not in fixed:
                            face = (m,b,a)
                            break
                    if face is not None:
                        break
    return face


def walk(tables, r, k, visit, tick, limit=250000):
    """Call visit(masks, point) on attainable centers. A False return suffices to stop."""
    assert len(tables)==2 and len(tables[0])==len(tables[1])>k>0
    n = len(tables[0])

    @lru_cache(maxsize=12000)
    def values(p):
        return tuple(tuple(dot(p,row) for row in table) for table in tables)

    tree = []
    stack = [(simplex(r),0,frozenset())]
    leaves = faces = empties = 0
    height = 0
    status = "complete"
    while stack:
        if len(tree)%128 == 0:
            tick()
        if len(tree)>=limit:
            status = "cap"
            break
        v,strict,fixed = stack.pop()
        depth = len(fixed)
        height = max(height,depth)
        p = center(v)
        orders = [sorted(range(n),key=z.__getitem__,reverse=True) for z in values(p)]
        pair = tuple(sum(1<<j for j in a[:k]) for a in orders)
        if not visit(pair,p):
            status = "witness"
            break
        scores = [values(a) for a,t in v]
        test = split(v,scores,orders,k,fixed)
        if test is None:
            leaves += 1
            tree.append(0)
            continue
        m,i,j = test
        h = [s[m][i]-s[m][j] for s in scores]
        assert min(h) <= 0 <= max(h) and min(h)<max(h)
        bit = 1 << (depth+4)
        edges = crossing(v,h)
        faces += int(not edges)
        tree.append(1+(m*n+i)*n+j)
        decided = fixed|{test}
        for sign in (True,False):
            branch = cut(v,h,edges,sign,bit,strict)
            if branch is not None:
                vv,ss = branch
                assert vv and len(set(x[0] for x in vv))==len(vv)
                stack.append((vv,ss,decided))
            else:
                empties += 1
    if status == "complete":
        assert len(tree)+1+empties==2*leaves+2*empties
    return dict(status=status,nodes=len(tree),leaves=leaves,height=height,
                faces=faces,empty=empties,tree=tree if status=="complete" else None)
