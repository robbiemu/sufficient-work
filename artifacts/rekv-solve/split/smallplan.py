"""Bounded late planning and fractional one-head relaxation."""
import numpy as np
from choose_lp import plan
def pressure_mask(pr,margin):
    d=pr-(.05-margin)
    if d.max()<=0:d=pr-pr.max()+.0001
    return d,d>0
def actions(k,c,now,bids,joint=False):
    ok=np.stack((now&1==0,now&2==0,now==0))
    if joint:ok[:2]=False
    # Columns in cost order 8+4, including an exact-opposite reread on second visit.
    cost=np.where(now[None,:]==0,bids[:3,None],16384)
    gain=np.stack([k,c,k+c])
    return ok,cost,gain
def pool(k,c,now,bids,uncommitted,virtual,nalt,want):
    # Computed on initial data only, including the projected state after first
    # committed actions. Include uncommitted and N new pages per near-active head.
    ok,cost,gain=actions(k,c,now,bids,want=='j')
    h=virtual>=min(.045,virtual.max())
    arg=np.max(np.where(ok[:,None,:],gain[:,h]/cost[:,None,:],-np.inf),0)
    old=uncommitted[:,0].astype(int)
    arg[:,old]=-np.inf
    ids=np.argsort(-arg,axis=-1,kind="stable")[:,:nalt]
    new=ids[np.isfinite(np.take_along_axis(arg,ids,axis=-1))]
    return np.unique(np.r_[old,new])
def single(g,cost,ok,need):
    # Work only on available actions. Build per-page concave upper hull
    # in (cost, gain) for LP over available actions plus doing nothing.
    # Equal cost actions arise only on already-open pages with one allowed action.
    assert np.all(np.diff(cost,axis=0)>=0)
    P=len(ok[0])
    left=np.zeros((3,P))
    right=np.zeros((3,P))
    inc=np.zeros((3,P))
    for a in range(3):
        left[a]=g[a]/cost[a]
        for b in range(a):
            valid=ok[b]&(cost[b]<cost[a])
            s=(g[a]-g[b])/np.maximum(1,cost[a]-cost[b])
            left[a]=np.where(valid,np.minimum(left[a],s),left[a])
        for b in range(a+1,3):
            valid=ok[b]&(cost[b]>cost[a])
            s=(g[b]-g[a])/np.maximum(1,cost[b]-cost[a])
            right[a]=np.where(valid,np.maximum(right[a],s),right[a])
        keep=ok[a]&(left[a]>right[a])
        inc[a]=np.where(keep,g[a]-inc[:a].sum(0),0)
    ai,pi=np.nonzero(inc>0)
    if not len(ai):
        ai,pi=np.nonzero(ok)
        return np.array([[pi[0],ai[0]+1]])
    so=np.argsort(-left[ai,pi],kind='stable')
    ai,pi=ai[so],pi[so]
    cut=min(len(ai)-1,np.searchsorted(np.cumsum(inc[ai,pi]),need))
    # Remove fractional page, retain one action per integral page.
    chosen=np.zeros(P,int)
    np.maximum.at(chosen,pi[:cut],1+ai[:cut])
    chosen[pi[cut]]=0
    ix=np.flatnonzero(chosen)
    rate=g[chosen[ix]-1,ix]/cost[chosen[ix]-1,ix]
    perm=np.lexsort((ix,chosen[ix],-rate))
    ids=ix[perm];act=chosen[ids]
    res=need-g[act-1,ids].sum()
    aa,pp=np.nonzero(ok & (chosen[None,:]==0))
    i=np.lexsort((-g[aa,pp],cost[aa,pp],g[aa,pp]<res-1e-13))[0]
    if g[aa[i],pp[i]]<res-1e-13:i=np.argmax(g[aa,pp])
    return np.column_stack((np.r_[ids,pp[i]],np.r_[act,aa[i]+1]))
def limited(k,c,pr,bids,now,want,margin,ids,fast=True):
    d,h=pressure_mask(pr,margin)
    k=k[:,ids];c=c[:,ids]
    ok,cost,gain=actions(k[h],c[h],now[ids],bids,want=='j')
    upper=np.where(ok[:,None,:],gain,0).max(0).sum(1)
    if not ok.any() or (upper<d[h]).any():return None,'miss'
    if h.sum()==1 and fast:
        ord=single(gain[:,0],cost,ok,d[h][0])
        kind='hull'
    else:
        ord=plan(k,c,pr,bids,now[ids],want,margin,True)
        kind='highs'
    ord[:,0]=ids[ord[:,0]]
    return ord,kind
