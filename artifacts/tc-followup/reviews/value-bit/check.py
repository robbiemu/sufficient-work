"""Audit the value-only count with exact arithmetic. Run with python3.11 -B."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "interfaces"), str(ROOT / "interfaces" / "value-bit"),
                str(ROOT / "reviews" / "price-challenge")]
import capacity as bank
import sample
import values

G, R = 76, 52 * 76
S = 2 * 52 * 512 * 2**83
D = S >> 16
rows = bank.rows(0)[11:13]
weights = [sum(m * F(w[584+j], bank.UNIT) for m,w,_,_ in rows) for j in range(4)]
assert weights == [90, 90, 76, 91]
A = []
for s,codes in bank.bank(0)[13:]:
    diffs = {F(s*(u*bank.dot(x,codes)-v*bank.dot(y,codes)), 512*2**44)
             for _,_,(u,x),(v,y) in rows}
    assert len(diffs) == 1
    A.append(diffs.pop())
assert A == [F(1,4096), F(1,128), 1] + [F(63,64)]*4 + [F(127,64)]*12
B = [0]*3 + [36 * F(13,128) * F(127,8)]*16
P = 512*F(15,256) + 36*F(13,128*16) + F(7,64)
U = [P,P,P-F(1,128)] + [15+F(7,64)]*4 + [F(7,64)]*12


def integer(x):
    assert x == int(x)
    return int(x)


fields = [(j, w/832, integer(a*w*2**81)) for j,a in enumerate(A) for w in weights]
free = [f for i,f in enumerate(fields) if i not in (3,7)]
M = 2**77 + 512*sum(step for _,_,step in fields)
L = M-1-2*D
C = 512*sum(step for _,_,step in free)


def admissible():
    count = 2**77
    for i in (3,7):
        step = fields[i][2]
        assert step <= count
        count += 512 * step
    assert count == M-C > max(t for _,_,t in free)
    assert 0 < 2*D < C < L and 2600*(L-C+2*D) < L
    assert 150*F(7,4*4096) < 1 and 150*sum(f for _,f,_ in free) < 1300
    # Alphabet and public codes, including both endpoints of the even cells.
    bf = {0,*bank.BF}
    def check(code, x):
        raw = integer(x*bank.UNIT)
        assert abs(raw) in bf and bank.code_at(raw,bank.UNIT//8,127) == code
    for k in range(-256,257):
        check(0,F(k,4096))
    for code in (0,4,64,63):
        for sign in (-1,1):
            check(code, F(code,8)+F(sign,32 if code == 63 else 16))
    # Sumset covers both extrema. Every copy of the old interval overlaps the next.
    for j in (0,2,3,7):
        increments = [(F(7,16384),256)]
        if j < 3:
            increments = [(F(13,524288),36*256), *increments, (F(15,256),512)]
        elif j == 3:
            increments.append((F(15,512),512))
        radius = 0
        for step, limit in increments:
            assert not radius or step <= 2*radius
            radius += step*limit
        assert radius == (P if j == 2 else U[j])
        assert increments[0][0]/2 < (F(D,S) if j == 2 else F(1,4096))
    assert (sum(A)-1)/4096 + F(D,S) < P-U[2]
    assert 2*sum(U)/512 + 2*(F(1,128)+F(18,4096)) < 1
    special = bank.rows(0)[-1][1]
    prefix = [sum(special[j] for j in range(28,28+k)) for k in range(513)]
    assert max(map(abs,prefix)) == prefix[511] == 3*bank.UNIT
    other = 12*F(7,4096)**2 + F(7,32)**2
    other += (F(11*32*G,16) + 38*(64*F(3,10)+F(3,10)**2))/R
    assert other*10**6 < 656445
    print("Other entries, normalized bound in millionths up", -(-other*10**6//1))


def early_sites():
    # Rebuild the four-square root alphabet and the nine-column extension.
    root = 1 + 127*sum(2**j for j in (0,7,14,19,19))
    steps = [0] + [257*(128+d)*2**12 for d in range(128)]
    assert max(b-a for a,b in zip(steps,steps[1:])) <= root
    assert root + 256*steps[-1] >= 2**36
    sites = 2**72
    for j in range(4,13):
        scale = bank.bank(0)[j][0]
        peak = F(255,2**21) if j < 7 else F(scale,2*bank.UNIT)
        levels = [0]+[x for x in bank.BF if x <= peak*bank.UNIT]
        assert levels[-1] == peak*bank.UNIT and bank.code_at(levels[-1],scale,127) == 0
        gap = F(max(b-a for a,b in zip(levels,levels[1:])),bank.UNIT)
        initial = F(7,2)*F(255,2**(21 if j < 7 else 19 if j < 12 else 12))
        n = 32 if j == 4 else 512
        shared = peak * (n*F(15,16)+(36*F(13,128) if j >= 7 else 0))
        bound = R*F(15,16)*(initial+shared) + n*peak*F(129,128)**2
        assert 2*gap*bound*2**80 <= sites
        sites += integer(R*shared**2 * 2**80)
    print("Early sites",sites)
    assert sites > 1199*R*2**80


# Parameterize each column by its ramp start and stop in shift ticks.
extent = integer(2*S*sum(A[j]*U[j] for j in range(2,19)))
offset = integer(S*P*(A[0]+A[1]))


def ramps(sign):
    start = sign*offset
    order = ([(j,) for j in range(3,7)] + [range(7,19),(2,)] if sign
             else [(2,),range(7,19),range(3,7)])
    result = {}
    for group in order:
        end = start + integer(2*S*sum(A[j]*U[j] for j in group))
        for j in group:
            result[j] = (start,end)
        start = end
    assert start == extent+sign*offset
    return result


paths = {sign:ramps(sign) for sign in (-1,0,1)}


def position(sign,k):
    displacements = [sign*P]*2
    for j in range(2,19):
        left,right = paths[sign][j]
        rise = max(0,min(1,F(k-left,right-left)))
        displacements.append(U[j]*(2*rise-1))
    assert S*sum(a*t for a,t in zip(A,displacements)) == k-extent//2
    return displacements


def signed_mean(t,top):
    # Integrate each of the 74 free ramps by trapezoids, tracking its sign.
    c = [2*(x+b) for x,b in zip(t,B)]
    full = sum(c[j]*f for j,f,_ in free)
    height = -full
    area = 0
    for j,f,step in sorted(free,key=lambda x:c[x[0]]/A[x[0]],reverse=top):
        area += 512*step*(height+c[j]*f)
        height += 2*c[j]*f
    assert height == full
    J = sum(f*h*abs(c[j]*A[k]-c[k]*A[j])
            for (j,f,_),(k,h,_) in combinations(free,2)) / sum(A[j]*f for j,f,_ in free)
    assert area/C == (J if top else -J)
    return ((G-1)*area/C+full)/G


def piece(sign,left,right):
    # A quadratic's discrete average is a weighted midpoint and endpoint average.
    n = right-left
    first = position(sign,left)
    last = position(sign,right-1)
    mid = position(sign,F(left+right-1,2))
    assert mid == [(x+y)/2 for x,y in zip(first,last)]
    def square(t):
        return sum((x+b)**2 for x,b in zip(t,B))
    common = ((n+1)*(square(first)+square(last)) + 4*(n-2)*square(mid))/(6*(n-1))
    return common,signed_mean(mid,bool(sign))


def lower():
    cuts = {0,extent,extent-offset}
    for path in paths.values():
        cuts.update(k for pair in path.values() for k in pair if 0 < k < extent)
    bounds = sorted(cuts)
    common = private = 0
    for left,right in zip(bounds,bounds[1:]):
        sign = 1 if left >= extent-offset else -1
        high,h = piece(sign,left,right)
        low,l = piece(0,left,right)
        common += (right-left)*(high-low)/extent
        private += (right-left)*(h-l)/extent
    print("Pieces, means in millionths down",len(cuts)-1,common*10**6//1,private*10**6//1)
    assert common*10**6 > 7057383733 and private*10**6 > 251730424
    width = (1199+common+private-27)//1
    assert width == 8481
    count = (extent*G*L**(G-1)*width*R*2**80)**2
    divisor = factorial(G)*2**15558
    assert count*10**9 > 1005351509*divisor and count > 2**15927
    print("Squared count over 76! times 2^15558, billionths down", count*10**9//divisor)


def path_check():
    first,last = (position(sign,extent//2) for sign in (0,-1))
    previous = None
    for k in range(513):
        t = [a+(b-a)*F(k,512) for a,b in zip(first,last)]
        shared,e = sample.common(0,t)
        z = []
        for j,(prefix,anchor,bias) in enumerate(shared):
            assert abs(prefix) <= (512 if j < 7 else 0)
            assert abs(anchor) <= 256 and abs(bias) <= (36*256 if j < 3 else 0)
            delta = F(prefix,16 if j < 3 else 32)
            z.append(F(15,16)*delta + F(7*anchor,4*4096) + F(13*bias,128*4096))
        assert S*sum(a*v for a,v in zip(A,z)) == e and abs(e) < D
        if previous:
            assert sum(abs(a-b) for a,b in zip(previous,z)) < 1
        previous = z
        for word in (D,M//2,M-2-D,M-1-D):
            raw,low = sample.private(word-e,t,k == 512)
            increments = [field+256 for column in raw for field in column]
            assert min(increments) >= 0 and max(increments) <= 512 and 0 <= low < 2**77
            added = sum(u*f[2] for u,f in zip(increments,fields,strict=True))
            assert added+low+e == word
    print("Zero-shift path, rounded points and recovered private words",513,4*513)


def losses(raw,task):
    # Price the sample directly using the separate quantizer from the price audit.
    gains = [0]*3
    loss8 = early = 0
    for j,x in enumerate(raw):
        s,codes = bank.encode(x,127)
        assert (s,codes) == bank.bank(task)[j]
        for tile in range(3):
            for m,w,(u,p),(v,q) in bank.rows(tile):
                y = bank.dot(w,x)
                a,b = s*u*bank.dot(p,codes),s*v*bank.dot(q,codes)
                gains[tile] += m*((y-b)**2-(y-a)**2)
                loss8 += m*(y-b)**2
                if j < 13 and m in (48,4):
                    assert a == b == 0
                    early += m*y*y
    assert early % 256 == 0
    return gains,loss8,early//256


def regression():
    words = [D,M//2,M-1-D]
    for task in (0,1):
        intercepts = set()
        for k in (0,extent//2,extent-offset-1,extent-offset,extent-1):
            shift = k-extent//2
            sign = 1 if k >= extent-offset else -1
            early = []
            residues = set()
            for branch in (0,sign):
                t = position(branch,k)
                raw = sample.source(task,F(shift,S),words,t,bool(branch))
                gains,loss8,part = losses(raw,task)
                intercepts.update(g-32*(1-2*task)*(shift+w) for g,w in zip(gains,words))
                residues.add(loss8%256)
                early.append(part)
            assert len(residues) == 1
            if shift == 0:
                assert early == [3609348539672506121846784,2839071306151130195558400]
                assert 0 < abs(early[0]-early[1]) < 3*52*2**80*(12*F(7,4096)**2+F(7,32)**2)
                print("Task and early regular losses at zero shift in 2^-80 units", task+1,*early)
        assert len(intercepts) == 1


def sorted_radix(model):
    # Take all sorted words and subtract those missing the maximum at later shifts.
    def moments(n):
        size = comb(n+G-1,G)
        return size,size*G*(n-1)//2,comb(n+G-1,G+1)
    full = moments(model.n)
    face = [x-y for x,y in zip(full,moments(model.n-1))]
    mass = 0
    for law in model.laws:
        size,total,smallest = face if law.start else full
        length = law.end-law.start+1
        shift_sum = length*(law.start+law.end)//2
        mass += length*(law.base*size+law.digits*total+law.smallest*smallest)
        mass += law.shift*shift_sum*size
    return mass//values.c.UNIT


def upper():
    for task in (0,1):
        _,z0,z1,h0,h1,k,_ = bank.public_geometry(task)
        least = k+z0+h0 if task == 0 else -(k+z1+h1)
        assert least > 80192465*2**88 and h1-h0 < 1277318*2**88
        assert G*(h1-h0) < 2*least
    first,second = [values.c.model(task) for task in (0,1)]
    sorted_size = sorted_radix(second)
    assert sorted_size == values.second().radix
    classes = first.radix*sorted_size
    assert 2**15558 < classes and classes*10**6 < 610393*2**15559
    assert first.radix*second.radix <= 2**15928
    print("Sorted code over 2^15559, millionths up", -(-classes*10**6//2**15559))


if __name__ == "__main__":
    admissible()
    early_sites()
    lower()
    path_check()
    regression()
    upper()
