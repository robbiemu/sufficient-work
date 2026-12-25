"""Run from the repository root. Requires neighboring review.py."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

from review import F, GAP, TAU, ZS, dot, heads, masses

sys.path.insert(0, str(Path.cwd()))
from scripts.exact_tc_t2_template import TemplateScreen


ETA, EPS = F(1,4096), F(1,2**120)
T, J = (0,0,0), (2,0,0)
counts = Counter()


def direct(a,b,h,y):
    p,P = masses(a)
    q,Q = masses(b)
    l,L,r,R = sum(p),sum(P),sum(q),sum(Q)
    lo = F(dot(p,q),L*R)-F(P[0],l)-F(Q[y],r)+(y==0)
    hi = F(dot(P,Q),l*r)-F(p[0],L)-F(q[y],R)+(y==0)
    assert lo <= hi
    return sorted((h*lo,h*hi))


def run_batch(screen, cases):
    """Expected outcomes are independently checked against candidate logits."""
    work = Counter(screen.work)
    c = len(screen.head)
    val = None
    counts['batches'] += 1
    result = screen.select((x,y) for x,y,_ in cases)
    for (x,y,inside),(answer,score) in zip(cases,result,strict=True):
        work['guards'] += 1
        a = tuple(sum(row[i]*x[i] for i in range(3)) for row in screen.head)
        b = tuple(row[0] for row in screen.head)
        lo,hi = direct(a,b,x[0],y)
        assert (lo>TAU if answer else hi<TAU), (a,b,x,y,answer,lo,hi)
        if inside:
            assert score is None
            assert (lo>TAU+GAP if answer else hi<TAU-GAP)
            work['early_yes' if answer else 'early_no'] += 1
            counts['screened'] += 1
        else:
            assert score == (a,b,y,0,x[0])
            if val is None:
                val = score.b
                work['validation_rows'] += c
                counts['validation_batches'] += 1
            assert score.b is val
            work['exact_scores'] += 1
            work['candidate_products'] += c
            counts['returned_scores'] += 1
    assert screen.work == work


def banks(n):
    rows = list(heads(n))
    for bank in (rows[0],rows[-1]):
        yield (T,*bank,J),True,True
    # Exact max boundary in every A component and B_1. Exceeds the sum budget.
    mixed = [(a+F(1,4),b,c) for a,b,c in rows[0]]
    a,b,c = mixed[0]
    mixed[0] = a-F(1,4),b+F(1,4),c
    yield (T,*mixed,J),False,True
    bad = list(rows[0])
    a,b,c = bad[-1]
    bad[-1] = a-F(1,4)-EPS,b,c
    yield (T,*bad,J),False,False
    yield ((0,EPS,0),*rows[0],J),False,False
    yield (T,*rows[0],(2,0,-EPS)),False,False


def panel(n):
    inside = []
    for s,delta,z,y in product(range(1,n+1),(-ETA,0,ETA),ZS,range(n+2)):
        u = s+delta
        inside.append(((1,u,u*u+z),y,True))
    outside = []
    for sign in (-1,1):
        u = n+sign*(ETA+EPS)
        outside.extend([((1,u,u*u),1,False),
                        ((1,1,1+sign*(F(1,40)+EPS)),1,False),
                        ((1+sign*EPS,n,n*n),n,False)])
    outside.extend([((1,0,0),0,False), ((1,n+1,(n+1)**2),n+1,False),
                    ((-1,1,0),n,False),((0,1,0),1,False),
                    ((1,F(3,2),F(9,4)),n,False)])
    for head,passes_sum,passes_max in banks(n):
        for mode,valid in [('sum',passes_sum),('max',passes_max)]:
            screen = TemplateScreen(head,mode)
            assert screen.valid is valid
            assert screen.work == Counter(setup_entries=3*(n+2))
            eligible = inside if valid else [(x,y,False) for x,y,_ in inside[:6]]
            run_batch(screen,[])
            run_batch(screen,eligible)
            run_batch(screen,eligible[:1]+outside+eligible[-1:])
            run_batch(screen,outside[::-1])


def ties():
    # Uniform distributions, both label cases, including negative H.
    for c in (3,4,9):
        reader = TemplateScreen((T,)*c)
        for y in (0,1,c-1):
            value = F(y==0)-F(1,c)
            for offset in (-EPS,0,EPS):
                h = (TAU+offset)/value
                flag,score = next(reader.select([((h,0,0),y)]))
                assert flag == (offset>0)
                assert score.bounds(32) == (TAU+offset,)*2
                counts['uniform_ties_and_neighbors'] += 1
    # For a=(0,0,r,r), b=(-r,0,0,-r) and y=1,t=0 the score is -H/4.
    for r,offset in product((F(1,7),F(-3,2)),(-EPS,0,EPS)):
        h = -4*(TAU+offset)
        a,b = (0,0,r,r),(-r,0,0,-r)
        head = tuple((v,u-h*v,0) for u,v in zip(a,b,strict=True))
        flag,score = next(TemplateScreen(head).select([((h,1,0),1)]))
        assert flag == (offset>0)
        assert score == (a,b,1,0,h)
        lo,hi = score.bounds(160)
        assert lo <= TAU+offset <= hi
        counts['nonuniform_ties_and_neighbors'] += 1


def malformed():
    valid = (T,(-4,13,-8),J)
    for head in ((T,J),list(valid),(T,[0,0,0],J),(T,(0,0),J),
                 (T,(0,0,0.),J),(T,(0,0,False),J)):
        try:
            TemplateScreen(head)
        except (ValueError,TypeError):
            counts['invalid_input_rejections'] += 1
        else:
            raise AssertionError(head)
    for x,y in [((1,1),1),((True,1,1),1),((1,1,1),True),((1,1,1),3)]:
        try:
            next(TemplateScreen(valid).select([(x,y)]))
        except (ValueError,TypeError):
            counts['invalid_input_rejections'] += 1
        else:
            raise AssertionError((x,y))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    for n in (1,2,3,5,8):
        panel(n)
    ties()
    malformed()
    print(dict(counts))
