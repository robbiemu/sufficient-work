"""Finite native-word paid one-coordinate example, all 161 replay thresholds."""
from pathlib import Path
import json
import math
import sys

import numpy as np

import screen as sc

D,N,H,B=128,4096,4,128
T=256


def example():
    k=np.zeros((N,D),dtype=np.int16)
    hot=np.array([7,37,215,3233,4049])
    k[:,0]=-128
    k[hot,0]=0
    k[:,1]=np.where(np.arange(N)%2,1,-1)
    k[:,2]=np.where(np.arange(N)%3,1,-1)
    q=np.zeros((H,D),dtype=np.int16)
    q[:,0]=[8,8,8,8]; q[:,1]=[-1,0,1,2];q[:,2]=[1,1,0,-1]
    # Two-byte finite BF16 raw words and signed direction-independent
    # post streams (4 B per sorted value and in-run uint16 row ID).
    K=sc.ref.as_bf16(k); Q=sc.ref.as_bf16(q)
    assert np.all(sc.ref.decode(K)==k) and np.all(sc.ref.decode(Q)==q)
    rms=math.sqrt(D)
    ex=sc.ref.as_bf16(np.stack((k.min(0),k.max(0))))
    E=sc.ref.decode(ex)
    order=np.argsort(k,axis=0,kind='stable').astype('<u2')
    post=np.empty((D,N),dtype=[('value','<u2'),('id','<u2')])
    post['value']=np.take_along_axis(K,order,axis=0).T
    post['id']=order.T
    assert post.nbytes == D*N*4
    residual=[]; cursor=[]
    for h in range(H):
        width=(E[1]-E[0])*np.abs(q[h])
        d=width.argmax()
        assert d==0
        residual.append(np.delete(np.maximum(q[h]*E[1],q[h]*E[0]),d).sum())
        cursor.append(int(d))
    # Integer numerator; best-first paid pivot search. Keep direct raw keys.
    raw={}; lines={}
    window=np.zeros(D,dtype=np.int16)
    pivot=(q.astype(np.int64)@window).astype(np.int64)
    def grab(i):
        i=int(i)
        if i not in raw:
            raw[i]=q.astype(np.int64)@sc.ref.decode(K[i]).astype(np.int64)
        return raw[i]
    def nextpost(h,rank):
        d=cursor[h]
        physical=N-1-rank if q[h,d]>=0 else rank
        addr=(d,physical//32)
        if addr not in lines:
            lines[addr]=post[d,addr[1]*32:(addr[1]+1)*32].copy()
        p=lines[addr][physical%32]
        val=int(sc.ref.decode(p['value'].reshape(1))[0])
        return int(p['id']),int(q[h,d]*val+residual[h])
    for h in range(H):
        for rank in range(N):
            idx,u=nextpost(h,rank)
            if u < pivot[h]:
                break
            pivot=np.maximum(pivot,grab(idx))
    truth=q.astype(np.int64)@k.astype(np.int64).T
    assert np.array_equal(pivot,np.maximum(truth.max(1),q@window))
    tape=sc.ref.ClockForest(sc.ref.dyadic_roots(N),[20261208,237]).complete(N)
    # Semantic paid low marks only, obtained from the same addressed tree
    # as the dense verifier. Count clock states and child splits.
    clock=sc.ref.ClockForest(sc.ref.dyadic_roots(N),[20261208,237])
    clock_exposed=set(); hits=set()
    def visit(z):
        ids=[]
        todo=list(clock.partition)
        while todo:
            node=todo.pop()
            if -math.expm1(-clock.clock[node])>z:
                continue
            if node[1]==1:
                ids.append(node[0]);clock_exposed.add(node[0])
            else:
                todo.extend(clock.children(node))
        return ids
    def point(i):
        node=clock.partition[0]
        while node[1]>1:
            left,right=clock.children(node)
            node=left if i<right[0] else right
        clock_exposed.add(i)
        u=-math.expm1(-clock.clock[node])
        assert u==tape[i]
        return u
    max_rank=0
    for tau in sc.ref.GRID:
        kd=[];tops=[]
        for h in range(H):
            top=[]
            for r in range(1,N+1):
                idx,u=nextpost(h,r-1)
                # The fixture certifies the branch before using binary64.
                # Every hot envelope is a weight >= exp(-6/sqrt(128)) > 1/2,
                # while every cold envelope at the last tau is < 1/4096.
                # Exact checks below use the weaker elementary exp(1)>2,
                # 8*128/sqrt(128)>90, residual span<1: cold < 2^(-49).
                if u-pivot[h]<-89*rms:
                    assert r==len(hot)+1 and tau>=2**-40
                    break
                assert u-pivot[h]>-rms/2 and r<=len(hot)
                top.append(idx)
            kd.append(r);tops.append(top)
        max_rank=max(max_rank,*kd)
        lows=visit(max(kd)/N)
        for ids,h in zip(tops,range(H)):
            realized=[]
            for i in sorted(set(ids)|set(lows)):
                got=grab(i)[h]
                if point(i)<=min(1.,math.exp((int(got)-pivot[h])/rms)/tau):
                    realized.append(i);hits.add(i)
            actual=np.flatnonzero(tape<=np.exp((truth[h]-pivot[h])/rms)/tau)
            assert np.array_equal(realized,actual)
    return dict(rows=N,hot=hot.tolist(),score_coordinate=cursor,
                certified_width=(np.abs(q[:,1:])*np.ptp(k.astype(np.int64),axis=0)[1:]).sum(axis=1).tolist(),
                width_divisor='sqrt(128)',full_levels=len(sc.ref.GRID),
                all_heads_level_checks=H*len(sc.ref.GRID),max_crossing_rank=max_rank,
                exact_union=sorted(hits),raw=sorted(raw),raw_count=len(raw),
                prefix_streams_used=len(set(d for d,_ in lines)),posting_line_B=128*len(lines),
                extrema_B=512,tail_B=T,raw_B=256*len(raw),root_descriptor_B=128,
                query_K_B=512+T+128+128*len(lines)+256*len(raw),
                active_post_resident_B=post.nbytes,
                clock_states=len(clock.clock),leaf_marks_exposed=len(clock_exposed),
                binary64_tape='same addressed finite tape for verifier and retrieval')


if __name__=='__main__':
    r=example()
    Path(sys.argv[1]).write_text(json.dumps(r,indent=2)+'\n')
    print(r)
