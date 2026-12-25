"""Independent all-label and jittered feature controls for the template certificate."""
from itertools import product
from review import F, GRID, TAU, GAP, ZS, heads, logits, dot, masses, exp_minus


def audit_all(w,s,u,z,flag):
    a,b = logits(w,u,z), logits(w,0,0)
    p,P = masses(a)
    q,Q = masses(b)
    l, L, r, R = sum(p), sum(P), sum(q), sum(Q)
    lo,hi = F(dot(p,q),L*R)-F(P[0],l), F(dot(P,Q),l*r)-F(p[0],L)
    gap = F(1)
    for y in range(len(a)):
        lower, upper = lo - F(Q[y],r) + (y==0), hi - F(q[y],R) + (y==0)
        accept = y == 0 or (y != len(a)-1 and flag)
        margin = lower-TAU if accept else TAU-upper
        assert margin > GAP, (w,s,u,z,flag,y,lower,upper)
        gap = min(gap,margin)
    return len(a), gap


def suite(jitter):
    cases = outputs = 0
    gap = F(1)
    for n in (1,2,3,5,8):
        for w in heads(n):
            for s, z in product(range(1,n+1), ZS):
                u = s+jitter
                alt = [(x,y+F(3 if i != s or s%2 else -3, u),v)
                       for i,(x,y,v) in enumerate(w,1)]
                for rows, flag in ((w,s%2),(alt,1-s%2)):
                    a = logits(rows,u,z)
                    assert all(a[i]<=-F(1,32)-7*(abs(i-s)-1)
                               for i in range(1,n+1) if i != s)
                    assert a[s] < F(3,2) if flag else a[s]>F(7,2)
                    length, margin = audit_all(rows,s,u,z,flag)
                    cases += 1
                    outputs += length
                    gap = min(gap,margin)
    print('jitter',jitter,'cases',cases,'all_label_outputs',outputs,
          'gap_floor_1e-6', (gap*10**6)//1)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    for offset in (F(0), -F(1,4096), F(1,4096)):
        suite(offset)
