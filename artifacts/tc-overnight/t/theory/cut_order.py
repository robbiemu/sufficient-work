"""Finite packets for strict affine cutoffs. All data are int or Fraction.

For query execution only the callback may read a source row. A row is (a,b)
and its answer at t is a+b*t>0. No thresholds appear in the ordinary packet.
"""
from fractions import Fraction as F
from math import factorial, prod


def decision(row, t):
    a,b = row
    return a + b*t > 0


def key(row):
    a,b = row
    assert type(a) in (int,F) and type(b) in (int,F)
    if not b:
        return (-1 if a>0 else 1, F(0), 0)
    return (0, -F(a)/b, int(b>0))


def build(rows):
    order = tuple(sorted(range(len(rows)),key=lambda i:key(rows[i])))
    return order, tuple(rows[i][1]<0 for i in order)


def verify(rows, packet):
    """Linear permutation, sign and root-order check without sorting."""
    p,flip = packet
    if len(p)!=len(rows) or len(p)!=len(flip):
        return False
    seen = [False]*len(p)
    previous = None
    for i,c in zip(p,flip,strict=True):
        if type(i) is not int or not 0<=i<len(p) or seen[i] or type(c) is not bool:
            return False
        now = key(rows[i])
        if (previous is not None and previous>now) or c!=(rows[i][1]<0):
            return False
        seen[i] = True
        previous = now
    return True


def rounds(n, r):
    """Smallest cap and one balanced schedule for r nonempty or empty rounds."""
    assert n>0 and r>0
    def schedule(k):
        q,j = divmod(k,r)
        return (q+1,)*j+(q,)*(r-j)
    lo,hi = 0,n
    while lo<hi:
        k=(lo+hi)//2
        if prod(v+1 for v in schedule(k))>=n+1:
            hi=k
        else:
            lo=k+1
    return schedule(lo)


def unflip(p, flip, h):
    return sum(1<<i for j,i in enumerate(p) if (j<h)^flip[j])


def search(packet, read, batches=None):
    """Read a batch of IDs, returning only the strict decisions on those IDs."""
    p,flip = packet
    lo,hi = 0,len(p)
    if batches is None:
        batches=(1,)*len(p).bit_length()
    trace = []
    for m in batches:
        if lo==hi:
            break
        assert type(m) is int and m>=0
        if not m:
            continue
        bins = min(m+1,hi-lo+1)
        pivots = [lo+(j*(hi-lo+1))//bins-1 for j in range(1,bins)]
        assert lo<=pivots[0] and pivots[-1]<hi
        ids = tuple(p[i] for i in pivots)
        trace.append(ids)
        answers = read(ids)
        bits = [ans^flip[j] for ans,j in zip(answers,pivots,strict=True)]
        split = sum(bits)
        assert bits==[True]*split+[False]*(len(bits)-split)
        if split:
            lo=pivots[split-1]+1
        if split<len(bits):
            hi=pivots[split]
    if lo!=hi:
        raise ValueError("insufficient round schedule")
    return unflip(p,flip,lo),trace


def encode_permutation(p):
    rank=0
    remaining=list(range(len(p)))
    for i in p:
        rank=rank*len(remaining)+remaining.index(i)
        remaining.remove(i)
    return rank


def decode_permutation(n, rank):
    assert type(rank) is int and 0<=rank<factorial(n)
    remaining=list(range(n))
    p=[]
    while remaining:
        k,rank=divmod(rank,factorial(len(remaining)-1))
        p.append(remaining.pop(k))
    return tuple(p)


def levels(n):
    """Rank positions within each depth of a perfect binary tree."""
    d=n.bit_length()
    assert n>0 and n+1==1<<d
    for v in range(d-1,-1,-1):
        yield range((1<<v)-1,n,2<<v)


def compress(packet):
    p,flip=packet
    code=encode_permutation(p)
    for group in levels(len(p)):
        for i in group[1:]:
            code=2*code+int(flip[i]^flip[group[0]])
    return code


def decode(n,code):
    rel=[False]*n
    for group in reversed(list(levels(n))):
        for i in reversed(group[1:]):
            code,c=divmod(code,2)
            rel[i]=bool(c)
    return decode_permutation(n,code),tuple(rel)


def perfect_search(n,code,read):
    """A probe returns the current decision and the slope's negativity."""
    p,rel=decode(n,code)
    lo,hi=0,n
    flip=[None]*n
    trace=[]
    for group in levels(n):
        j=(lo+hi)//2
        assert j in group
        trace.append(p[j])
        bit,c=read(p[j])
        for k in group:
            flip[k]=c^rel[j]^rel[k]
        if bit^c:
            lo=j+1
        else:
            hi=j
    assert lo==hi and all(v is not None for v in flip)
    return unflip(p,flip,lo),trace
