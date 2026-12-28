"""Independent exact checks of direction bounds and the tied-parameter hazard."""
from fractions import Fraction as Q
from itertools import product, combinations


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def ss(x):
    return dot(x,x)


# Shared scalar embeddings W=(1,2) also used as the readout. Supervise class
# 1. Divide out each positive example-specific wrong-class softmax probability.
def gradient(lookup):
    w = (1,2)
    readout = (w[lookup], -w[lookup])
    body = tuple((w[0]-w[1])*int(lookup==i) for i in range(2))
    return readout, body, tuple(a+b for a,b in zip(readout,body))


read, embed, cand = gradient(0)
query_read, _, query = gradient(1)
assert ss(read)+ss(embed) == 3 and ss(cand) == 1
assert dot(cand,query) == 3 == read[1]*query[1] != read[1]*query_read[1] == 2
print('tied embedding scaled candidate squared norm', ss(cand), 'vs separate blocks', ss(read)+ss(embed),
      'actual and copied query projected dots', read[1]*query[1], read[1]*query_read[1])

# Test genuinely two-dimensional support. The signed threshold is
# compared before squaring. Verify using an expanded polynomial identity.
total = feasible = 0
for v in ((0,0),(1,0),(1,-1),(2,1)):
    for a,h2,t in product(range(1,5), range(1,4), range(1,4)):
        delta = t*t-ss(v)
        if delta <= 0:
            continue
        rhs = t*t*(a*a-delta*h2)
        for body in product(range(-4,5),repeat=2):
            numerator = a + dot(v,body)
            true = numerator >= 0 and numerator**2 >= t*t*(h2+ss(body))
            shifted = tuple(delta*b - a*u for b,u in zip(body,v))
            ellipsoid = t*t*ss(shifted)-dot(shifted,v)**2 <= delta*rhs
            assert true == ellipsoid
            assert not true or ss(shifted) <= rhs
            feasible += true
            total += 1
print('two-dimensional ellipsoid cases', total, 'eligible', feasible)

# Beta = t > 0 with a=0 and H>0 cannot attain t at any finite b.
# If H=0, b>0 can attain t and ID matters. If a>0 and beta=t an
# unbounded family of entrants beats the pilot even for H>0.
for b in (1,10,1000,10**6):
    assert b*b < b*b + 1
    assert b*b == 0 + b*b
    assert (1+b)**2 > b*b+1
# A finite attainable tied maximum with T=1,m=(1,0), h=1, b=0
# beats pilot ID 1 only for ID 0, never for ID 2.
assert (1, 0) > (1, -1) > (1, -2)

# The score supremum formula for a<0 requires nonzero support. With
# B={0}, h=-1 and m_h=1, the actual score is -1, not the envelope zero.
# Such rows must be known. Forcing t>0 is also important. At t=-1 with
# positive h=1 and m_b=0, every finite body beats the pilot.

# N=64 by k=16 direction family. Multiply each full gradient by 128 to
# make exact integer features. Use integer comparisons of signed scores.
N,k = 64,16
L = 2*N*N
S = list(range(k))


def sum_rows(rows, ids, centered):
    return tuple(N*sum(rows[i][a] for i in ids) - k*centered*sum(row[a] for row in rows)
                 for a in range(3))


def key(row):
    num = row[0]+row[2]
    return Q(num*abs(num),ss(row))


worst = 0
for j in range(N):
    rows = [(N-1-2*i, 2*N, (2*N)*L*(1-2*(j<k))*(i==j)) for i in range(N)]
    order = sorted(range(N), key=lambda i:key(rows[i]), reverse=True)
    winners = order[:k]
    assert len(set(S)&set(winners)) == 15
    worst = max(worst,sum(a>b for a,b in combinations(order,2)))
    x,y = [sum_rows(rows, ids, True) for ids in (S,winners)]
    assert dot(x,y) < 0
    x,y = [sum_rows(rows, ids, False) for ids in (S,winners)]
    assert 25*dot(x,y)**2 < 16*ss(x)*ss(y)
assert worst == 63
print('64 alternatives, recall 15/16, minimum tau',1-Q(2*worst,2016),
      'all centered dot <0, raw cosine magnitude <4/5')

# A perfect set can have undefined centered direction.
identical = [(1,1,0)]*64
assert ss(sum_rows(identical, S, True)) == 0
print('identical gradients have perfect recall but undefined centered cosine')
