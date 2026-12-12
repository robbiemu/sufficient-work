"""Enumerate a small sharp example and stress the native block inequality at boundaries."""
from itertools import product
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from moment import LEAF, DIM, Tickets, block_summary, group_bounds, integers, native_grid, ticket_bounds, wire
from progressive import DESC, Reader, seal
from geometry import aligned
from run import digest


def bf(x):
    val=np.asarray(x,dtype="f4").view("u4")
    assert np.all((val & 65535)==0)
    return (val >> 16).astype("<u2")


def four():
    rows=[]
    for budget in (0,1,4):
        feasible=[r for r in product((-1,0,1),repeat=4) if sum(x*x for x in r)<=budget]
        for weights in ((1,1,1,1),(1,3,5,7)):
            best=max(sum(w*2**(1+x) for w,x in zip(weights,r)) for r in feasible)
            coarse=4*sum(weights)
            coupled=2*sum(weights)+2*sum(sorted(weights,reverse=True)[:min(4,budget)])
            assert best==coupled<=coarse
            rows.append({"budget":budget,"multipliers":weights,"completions":len(feasible),
                         "attained_maximum":best,"aggregate_upper":coupled,"independent_caps":coarse})
    return rows


def native():
    i,j=np.indices((128,128))
    cases={"constant":np.full((128,128),3),
           "endpoints_and_zero_spans":np.where(j%7==0,2,((i+5*j)%17)-8),
           "correlated":np.where(i<64,-1,1)*np.where(j%2,-1,1),
           "different_column_ranges":(((3*i*i+7*j+11*i*j)%31)-15)*(j%5+1)}
    q=bf(np.array([np.where(np.arange(128)%3==0,-1,1),np.zeros(128)])/8)
    qg=native_grid(q)
    qi=integers(q,qg)
    out=[]
    for name,k in cases.items():
        words=bf(k/16)
        blk,grid=seal(words)
        kint=integers(words,grid)
        dot=kint @ qi.T
        maximum=dot.max(axis=0)
        source=SimpleNamespace(header=aligned(DESC.pack(b"LP01",LEAF,grid)),blocks=[blk])
        num=Tickets(grid+qg)
        _,truth=ticket_bounds(num,dot,maximum)
        for cells in (4,16):
            summary=wire(cells,[block_summary(words,blk,cells)])
            reader=Reader(source,qi,grid,cells==16)
            if cells==4:
                for line in range(0,LEAF//4,3):
                    reader.refine(line)
            gs=group_bounds(summary,reader,maximum,qg)
            tight=[]
            for h,groups in enumerate(gs):
                g=groups[0]
                attained=sum((g.scale*int(x)-p)**2 for x,p in zip(dot[:,h],g.raw_proxy))
                assert 0<=attained<=g.energy
                for seen in (np.zeros(LEAF,dtype=bool),np.arange(LEAF)%3==1,np.ones(LEAF,dtype=bool)):
                    norm=1+np.arange(LEAF)%7
                    naive,aggregate=g.unknown(seen,dot[:,h],norm,True)
                    for power in (0,1,2):
                        true=sum(int(x)*int(v)**power for x,v in zip(truth[~seen,h],norm[~seen]))
                        assert true<=aggregate[power]<=naive[power]
                tight.append({"actual_squared_residual":attained,"certified_squared_budget":g.energy})
            out.append({"case":name,"cells":cells,"radius":int(summary.decode()[2][0]),"heads":tight})
    return out


if __name__=="__main__":
    print(json.dumps({"four_rows":four(),"native_boundaries":native(),
                      "source_sha256":digest(Path(__file__).read_bytes())},indent=2,sort_keys=True))
