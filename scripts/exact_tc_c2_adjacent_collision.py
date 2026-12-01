#!/usr/bin/env python3
"""Additional exact Cayley witnesses with identical entire adjacent summary."""
import argparse
from fractions import Fraction as F
from itertools import product
import json

from exact_tc_c2_schur import cayley, dot, eye, mm, ref_keys, ref_path, transpose


def fd_equal_energy_rows(columns, width):
    # Exact specialization of replay_tc_transfer_c.py::build/shrink. When the
    # entire buffer Gram is diagonal, its known spectrum determines whether
    # the discarded eigenvalue kills every retained direction.
    rows = transpose(columns)
    buffer = []
    budget = F(0)
    shrinks = 0
    for p in range(0,len(rows),width):
        buffer.extend(rows[p:p+width])
        if len(buffer) > width:
            gram = mm(buffer,transpose(buffer))
            assert all(gram[i][j]==0 for i in range(len(gram)) for j in range(i))
            eig = sorted((gram[i][i] for i in range(len(gram))),reverse=True)
            shift = eig[width-1]
            assert eig[0]==shift==2
            buffer = [[F(0)]*len(columns) for _ in range(width-1)]
            budget += shift
            shrinks += 1
    assert all(all(z==0 for z in row) for row in buffer)
    return (len(buffer), budget, shrinks)


def check(n, live_bridge):
    l=n*(n-1)//2
    k=n+int(live_bridge)
    patterns=set()
    common=None
    widths=[w for w in range(2,k//2+1) if k%w==0]
    for signs in product((-1,1),repeat=l):
        q=cayley(n,signs)
        if live_bridge:
            qcols=[v+[F(0)] for v in transpose(q)]
            units=[v+[F(0)] for v in eye(n)]
            bridge=[[F(0)]*n+[F(1)]]*2
            bw=[F(3),F(0)]
        else:
            qcols,units=transpose(q),eye(n)
            bridge=[[F(0)]*n]
            bw=[F(3)]
        columns=qcols+bridge+units
        # These are the complete inputs to all five adjacent tables including
        # every suffix trace. Compute them over the rational input exactly.
        squares=tuple(dot(u,u) for u in columns)
        previous=(F(0),)+tuple(dot(u,v) for u,v in zip(columns[:-1],columns[1:],strict=True))
        fd=tuple(fd_equal_energy_rows(columns,w) for w in widths)
        side=(squares,previous,fd)
        if common is None:
            common=side
        assert side==common
        assert mm(transpose(columns),columns)==eye(k,F(2))
        if live_bridge:
            assert all(v==1 for v in squares)
        lam=F(1,50)*sum(squares)/len(columns)
        eta=min(F(1,4),lam/4)
        keys=ref_keys(columns,lam)
        bits=[]
        for i in range(n):
            weights=[eta if h==i else F(0) for h in range(n)]+bw+[F(1,2)]*n
            codes,values=ref_path(keys,weights)
            assert codes[:n]==[0]*n
            assert codes[n:n+len(bridge)]==list(map(int,bw))
            tail=codes[n+len(bridge):]
            assert tail==[int(q[j][i]>0) for j in range(n)]
            bits.extend(1 if tail[j] else -1 for j in range(i+1,n))
        assert bits==[-s for s in signs]
        patterns.add(tuple(bits))
    assert len(patterns)==2**l
    return dict(signed_axes=n,sample_dimension=k,features=2*n+len(bridge),
                live_bridge=live_bridge,common_adjacent_tables=True,common_flat_sample_gram=True,
                common_exact_FD={str(w):dict(retained_rows=v[0],shrink_budget=str(v[1]),shrinks=v[2])
                                 for w,v in zip(widths,common[2],strict=True)},
                independent_bits=l,distinct_code_tables=len(patterns))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimension",type=int,choices=(2,3,4,5),default=4)
    args=parser.parse_args()
    print(json.dumps([check(args.dimension,False),check(args.dimension,True)],indent=2))
