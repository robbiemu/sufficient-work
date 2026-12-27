"""Exact examples and a second fixed-scalar minimization for the completion proof."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import sys


def clip(x, low, high):
    return min(high,max(low,x))


def rational_root(value):
    a, b = isqrt(value.numerator), isqrt(value.denominator)
    assert a*a == value.numerator and b*b == value.denominator
    return F(a,b)


def coefficients(a, b, rho, lam):
    alpha, beta = 1-rho*lam, 1-rho/lam
    A = alpha+beta
    B, C = a*alpha-b*beta, a*beta-b*alpha
    D = a*a+b*b+rho*a*b*(lam+1/lam)
    E, G = -2*a*b-rho*(a*a*lam+b*b/lam), -2*a*b-rho*(b*b*lam+a*a/lam)
    assert D > 0 and max(E,G) < 0 and A*D-B*C == (a+b)**2*(1-rho*rho)
    return A,B,C,D,E,G


def stated(coeff, L, U, V, W):
    A,B,C,D,E,G = coeff
    s = U if A <= 0 else clip(abs(B*V-C*W)/A,L,U)
    t = F(-1)
    if B*C > 0 and V*W > 0:
        t = clip(((s*B*C/D)**2-(B*V)**2-(C*W)**2)/(2*B*C*V*W),-1,1)
    z = rational_root((B*V)**2+(C*W)**2+2*B*C*V*W*t)
    return E*V**2+G*W**2+A*s*s+2*D*V*W*t-2*s*z, s, t


def minimize_length_first(coeff, L, U, V, W):
    A,B,C,D,E,G = coeff

    def length_part(z):
        choices = [L,U]
        if A > 0:
            choices.append(clip(z/A,L,U))
        return min(A*s*s-2*s*z for s in choices)

    offset = E*V**2 + G*W**2
    if B*C*V*W == 0:
        z = abs(B*V)+abs(C*W)
        return offset - 2*D*V*W + length_part(z)

    # Eliminate s first. The remaining function of z is quadratic on
    # each piece, with breaks at A*L, A*U when A>0.
    low, high = abs(abs(B)*V-abs(C)*W), abs(B)*V+abs(C)*W
    points = [low,high,F(0),A*L,A*U,L*B*C/D,U*B*C/D]
    values = []
    for z in points:
        if low <= z <= high:
            angle = D*((z*z - (B*V)**2 - (C*W)**2)/(B*C))
            values.append(offset+angle+length_part(z))
    return min(values)


def scan():
    scalar_inputs = [(F(4,5),l) for l in map(F,["1/4","1/2","2/3","1","3/2","2","4"])]
    scalar_inputs += [(F(8,13),F(3,4)),(F(8,13),F(4,3)),(F(3,5),F(1))]
    regions = Counter()
    count = 0
    for n,k in ((4,1),(4,2),(7,3),(9,5),(9,8)):
        a,b = F(1,k)-F(1,n), F(1,n)
        for rho,lam in scalar_inputs:
            coeff = coefficients(a,b,rho,lam)
            A,B,C = coeff[:3]
            for L,U in ((0,0),(0,1),(0,4),(1,1),(1,4),(4,12),(70,80)):
                for V,W in ((0,0),(0,2),(1,0),(1,1),(1,3),(2,1)):
                    L,U,V,W = map(F,(L,U,V,W))
                    actual,s,t = stated(coeff,L,U,V,W)
                    assert actual == minimize_length_first(coeff,L,U,V,W)
                    if L == 0 and V*W:
                        assert t == -1
                    regions["A zero"] += A == 0
                    regions["B or C zero"] += B*C == 0
                    regions["interior angle"] += -1 < t < 1
                    regions["maximal angle"] += t == 1
                    regions["positive lower length"] += L > 0
                    count += 1
    assert min(regions.values()) > 0
    print(f"{count} rational fixed-scalar cases agree with length-first piecewise minimization")
    print("branch counts",dict(sorted(regions.items())))


def polygon():
    intervals = ((0,0),(0,1),(1,1),(1,2),(2,5),(5,7))
    for seq in product(intervals, repeat=4):
        lo,hi = 0,0
        for left,right in seq:
            lo,hi = max(0,left-hi,lo-right),hi+right
        total = sum(right for _,right in seq)
        explicit = max([0]+[left+right-total for left,right in seq])
        assert (lo,hi) == (explicit,total)
    # With N=3,k=1 and one fixed selected set, these weighted lengths
    # come from residual lengths 3/2,3,3. A triangle closes in a plane.
    assert min(abs(sum(signs)) for signs in product((-1,1),repeat=3)) == 1
    print("1296 polygon intervals; three unit signed terms cannot reach zero on a line")


def examples():
    # N=4, k=1, with a nonzero forced common length.
    coeff = coefficients(F(3,4),F(1,4),F(3,5),F(1))
    value,s,t = stated(coeff,F(1),F(1),F(1),F(1))
    A,B,C,D,E,G = coeff
    antiparallel = E+G+A-2*D-2*abs(B-C)
    assert (s,t,antiparallel-value) == (1,F(-281,289),F(4,85))
    print("forced common length 1, optimal switching cosine -281/289, gain over antiparallel 4/85")

    # Multiply the four-row N=4, k=2 example by four. Its visible
    # squared norms are both 65 and its visible dot is 63.
    rho = F(147,200)
    coeff = coefficients(F(1),F(1),rho,F(1))
    hidden,_,_ = stated(coeff,F(1),F(1),F(2),F(1))
    assert 126-rho*130+hidden == F(-1,4)
    line_cosines = []
    for s1,s2,s3 in product((-1,1),repeat=3):
        delta = 2*s2-s3
        left,right = s1+delta,s1-delta
        x,y,z = 65+left*left,65+right*right,63+left*right
        line_cosines.append(F(z*z,x*y))
    assert min(line_cosines) == F(55**2,5589)
    assert F(11,15)**2 < rho*rho < min(line_cosines)
    print("scalar 1 has both a planar adverse minimizer and a collinear passing minimizer")

    for c in (F(3),F(299,100)):
        coeff = coefficients(F(3,4),F(1,4),F(4,5),F(1))
        hidden,_,_ = stated(coeff,F(0),F(0),F(1),F(1))
        margin = 2*c*c - F(4,5)*(2*c*c) + hidden
        assert (margin == 0) == (c == 3)
        assert (margin < 0) == (c < 3)
    print("boundary at visible magnitude 3, failure at 299/100")


def singular():
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"probes"))
    import screen

    h = [(1,2,0,0),(2,4,0,0),(0,0,0,0),(0,0,0,0)]
    t = [F(1) if i < 16 else F(-1) for i in range(64)]
    dots = [(a,2*a,0,0) for a in t]
    norms = [a*a+1 for a in t]
    g = screen.Gram(dots,norms,h,F(1,1024))
    assert g.ok and g.lo == [1]*64 == g.hi
    assert g.decide(range(16),range(16))["box"] == "guaranteed"
    # A duplicated query allows arbitrary nullspace shifts of the fit.
    alternate = [(5+a,-F(5,2),17,1) for a in t]
    for i in (0,63):
        for j in (0,63):
            assert sum(u*v for u,v in zip(dots[i],alternate[j],strict=True)) == t[i]*t[j]
    bad = dots[:]
    bad[0] = (1,2+F(1,1024),0,0)
    g_bad = screen.Gram(bad,norms,h,F(1,1024))
    assert not g_bad.ok and g_bad.decide(range(16),range(16))["answer"] == "unknown"
    # True duplicated-query moments are still inside the recorded error box.
    assert (bad[0][1]-dots[0][1])**2 <= F(1,1024)**2*norms[0]*h[1][1]
    h_bad = [row[:] for row in h]
    h_bad[2] = (0,0,0,1)
    h_bad[3] = (0,0,1,0)
    assert not screen.Gram(dots,norms,h_bad).ok
    assert not screen.Gram(dots,[F(1,2)]+norms[1:],h).ok
    print("singular bank with duplicate and zero queries, indefinite bank, negative residual and off-image dot checked")
    print("a feasible error box can have an inconsistent center and trigger an abstention")


def affine_fixture():
    import screen
    from random import Random

    rng = Random(22481)
    bank = [(1,-1,0,0),(1,1,1,0),(0,1,-1,1),(2,-1,0,2)]
    gradients, block = [], []
    for _ in range(64):
        gradients.append(tuple(rng.randrange(-5,6) for _ in range(4)) +
                         (rng.randrange(10,21),rng.randrange(-12,13)))
        block.append((rng.randrange(-7,8),rng.randrange(-9,10)))

    def dot(x, y):
        return sum(a*b for a,b in zip(x,y,strict=True))

    def weighted(coeff, rows):
        return tuple(dot(coeff,col) for col in zip(*rows,strict=True))

    def moments(c, d, rows):
        x,y = weighted(c,rows),weighted(d,rows)
        return dot(x,x),dot(y,y),dot(x,y)

    e = F(1,1024)
    h = [[F(dot(vi,vj)) for vj in bank] for vi in bank]
    d = [[F(dot(v[:4],q)) for q in bank] for v in gradients]
    n = [F(dot(v,v)) for v in gradients]
    signed = lambda i: 1 if i%2 else -1
    nr = [v*(1+signed(i)*e/4) for i,v in enumerate(n)]
    hr = [[g+signed(i+j)*e/4 for j,g in enumerate(row)] for i,row in enumerate(h)]
    dr = [[cell+signed(i+j)*e*isqrt(int(nr[i]*hr[j][j]))/3 for j,cell in enumerate(row)]
          for i,row in enumerate(d)]
    assert all(abs(a-b) <= e*b for a,b in zip(n,nr,strict=True))
    assert all((hr[i][j]-h[i][j])**2 <= e**2*hr[i][i]*hr[j][j]
               for i,j in product(range(4),repeat=2))
    assert all((dr[i][j]-d[i][j])**2 <= e**2*nr[i]*hr[j][j]
               for i,j in product(range(64),range(4)))
    obs = screen.Gram(dr,nr,hr,e)
    assert obs.ok
    count = Counter()
    for swap in (0,1,6,16):
        first = range(16)
        second = list(range(16-swap)) + list(range(16,16+swap))
        c,f = screen.weights(first,second)
        extra = moments(c,f,block)
        true = tuple(a+b for a,b in zip(extra,moments(c,f,gradients),strict=True))
        x,y,z = true
        for lam in map(F,("501/1000","3/4","1","4/3","1999/1000")):
            A = 2-F(4,5)*(lam+1/lam)
            support = obs.support(c,f,lam,extra)
            assert support <= A*(2*z-F(4,5)*(lam*x+y/lam))
            count["positive" if support > 0 else "nonpositive"] += 1
    assert min(count.values()) and len(count) == 2
    print("20 affine supports below true linearized margins on perturbed rational observations",
          dict(sorted(count.items())))


if __name__ == "__main__":
    assert __debug__
    scan()
    polygon()
    examples()
    singular()
    affine_fixture()
