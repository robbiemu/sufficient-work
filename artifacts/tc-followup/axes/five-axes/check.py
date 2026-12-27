"""Exact checks of the six-row deletion and one charged construction."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from math import gcd
from pathlib import Path
from runpy import run_path


def dot(x,y):
    return sum(u*v for u,v in zip(x,y,strict=True))


def norm(x):
    return sum(map(abs,x))


def passes(x):
    return (norm(x)-2*max(map(abs,x)))**2<=dot(x,x)


def dets(d):
    # These vectors span the normal plane, without requiring orthonormality.
    return [tuple(a*y-b*x for x,y in d) for a,b in d]


def signs(d):
    rows=dets(d)
    if not any(any(w) for w in rows):
        return None
    ok=sum(bool(any(w)) and passes(w) for w in rows)
    assert ok>0
    return ok


def census():
    base=[(0,0),(1,0),(0,1),(1,1),(1,-1)]
    signed=[signs(d) for d in combinations_with_replacement(base,6)]
    print("ternary plane types",len(signed),"rank two",len(signed)-signed.count(None))
    directions=[(x,y) for x in range(1,4) for y in range(-3,4) if gcd(x,y)==1]
    directions.sort(key=lambda p:F(p[1],p[0]))
    directions.append((0,1))
    hist=[0]*7
    forced=outside=0
    for d in combinations(directions,6):
        rows=dets(d)
        hist[signs(d)]+=1
        # Under whitening, squared coordinate leverage is proportional to
        # the squared norm of its determinant row, by Cauchy-Binet.
        even=sum(dot(v,v) for v in rows[::2])
        odd=sum(dot(v,v) for v in rows[1::2])
        delta=int(odd<even)
        perm=rows[delta::2]
        def test(i):
            bound=norm(rows[i])-2*abs(rows[i][(i+3)%6])
            return bound<=0 or bound*bound<=dot(rows[i],rows[i])
        assert any(test(i) for i in range(delta,6,2))
        forced+=sum(test(i) for i in range(delta,6,2))==1
        outside+=not test(0)
        alpha=(abs(perm[1][4+delta]),abs(perm[0][4+delta]),abs(perm[0][2+delta]))
        assert all(sum((-1)**i*alpha[i]*v[j] for i,v in enumerate(perm))==0
                   for j in range(6))
    print("distinct primitive lines",len(directions),"six-line cases",sum(hist))
    print("passing perpendicular choices 0 through 6",hist)
    print("unique opposite test in lighter triple",forced,"index zero opposite fails",outside)


def triangle():
    # Normalize by the squared diameter 4R^2=(abc)^2/(4 area^2).
    count=equal=0
    for a,b,c in combinations_with_replacement(range(1,51),3):
        if a+b<=c:
            continue
        area16=(a+b+c)*(a+b-c)*(a+c-b)*(b+c-a)
        lhs=area16*((a*b)**2+(b*c)**2+(c*a)**2)
        rhs=(a+b+c)**2*(a*b*c)**2
        assert lhs<=rhs
        assert (lhs==rhs)==(a==c)
        count+=1
        equal+=lhs==rhs
    print("triangle checks",count,"equality",equal)


def example():
    t=(1,2,3,7)
    dep=[(1,0),(0,1)]+[(v,1) for v in t]
    rows=dets(dep)
    assert not passes(rows[0])
    u=tuple(F(-v,8) for v in rows[1])
    assert dot(u,u)==1 and passes(u) and u[5]==F(7,8)
    cols=[(F(-v,16),F(-1,16))+tuple(F(i==j,16) for j in range(4))
          for i,v in enumerate(t)]
    assert sum(dot(c,c) for c in cols)==F(71,256)
    def move(c):
        assert dot(c,u)==0
        return tuple(a-b*c[5]/(1+u[5]) for a,b in zip(c[:5],u[:5]))
    out=list(map(move,cols))
    assert all(dot(a,b)==dot(move(a),move(b)) for a in cols for b in cols)
    assert all(norm(b)<=norm(a) for a,b in zip(cols,out))
    x=tuple(F(v,40) for v in (7,-33,-26,-19))
    y=[(z[0],)+z[2:] for z in out]
    for c,z in zip(y,out):
        assert dot(x,c)==z[1]
    sampler=run_path(str(Path(__file__).resolve().parents[1]/"hyperplane"/"law.py"))
    atoms=sampler["rounds"](x,y)
    assert sum(p for u,V,p in atoms)==1 and all(p>0 for u,V,p in atoms)
    assert all(sum(p.scale(u[i]) for u,V,p in atoms)==a for i,a in enumerate(x))
    losses=[0,0]
    for i,z in enumerate(out):
        for j,t in enumerate(z):
            pairs=[(((V[i][0],dot(row,V[i]))+V[i][1:])[j],mass)
                   for row,V,mass in atoms]
            assert sum(p.scale(b) for b,p in pairs)==t
            assert all(b==0 or b*t>0 and abs(b)==1 for b,_ in pairs)
            total=sum(p.scale((b-t)**2) for b,p in pairs)
            assert total==abs(t)-t*t
            losses[i//2]+=abs(t)-t*t
    print("pair losses before",list(map(str,[sum(norm(v)-dot(v,v) for v in cols[i:i+2])
                                              for i in (0,2)])))
    print("pair losses after",list(map(str,losses)),"joint atoms",len(atoms),
          "transmitted bits",2*4*(6+4))


if __name__=="__main__":
    assert __debug__
    census()
    triangle()
    example()
