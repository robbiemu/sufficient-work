from scipy.optimize import linprog
from scipy.sparse import csr_matrix,vstack
import numpy as np
def plan(kk,cc,pr,bids,now,want,margin=0,tail=False):
    # LP forecasts no change in y,z, and no difference in proxy/exact Av.
    D=pr-(.05-margin)
    if not (D>0).any():
        # Entirely initial-only continuation; issue() remains the actual stop.
        D=pr-pr.max()+.0001
    H=D>0
    h=H.sum();d=D[H]
    k,c=kk[H],cc[H]
    P=len(now)
    ok=np.stack((now&1==0,now&2==0,now==0))
    if want=='j':ok[:2]=False
    a,i=np.nonzero(ok)
    gain=np.stack((k,c,k+c)).transpose(0,2,1)[a,i].T
    cost=bids[np.where(now[i]==0,a,2+now[i])]/16384
    ix=np.flatnonzero((gain>1.e-11).any(0))
    if not len(ix):
        j=np.argmax(gain.sum(0)/cost)
        return np.array([[i[j],a[j]+1]])
    gain=gain[:,ix]
    cost=cost[ix];a=a[ix];i=i[ix]
    candidates=np.column_stack((i,a+1))
    if tail and (gain>=d[:,None]).all(0).any():
        covered=(gain>=d[:,None]).all(0)
        j=np.lexsort((-gain.sum(0)/cost,cost,~covered))[0]
        return candidates[[j]]
    # Analytic hull in 1D, exact fractional knapsack along concave envelopes.
    # Use scipy's highs simplex for all head counts in this prototype.
    uniq=csr_matrix((np.ones(len(i)),(i,np.arange(len(i)))),shape=(P,len(i)))
    r=linprog(cost,vstack((-1000*gain,uniq)),np.r_[-1000*d,np.ones(P)],method='highs-ds',options={'presolve':True})
    if not r.success:
        # Forecast can fail to identify a valid LP. It never issues a certificate.
        j=np.argmax(gain.sum(0)/cost)
        return candidates[[j]]
    sc=-1000*(r.ineqlin.marginals[:h]@gain)/cost
    ix=np.flatnonzero(r.x>1.e-7)
    # One fractional PP→EP/PE + PP→EE split per head at most.
    isfrac=r.x[ix]<1.-1.e-7
    ints=ix[~isfrac]
    ints=ints[np.argsort(-sc[ints],kind='stable')]
    frac=ix[isfrac]
    rest=d-gain[:,ints].sum(1)
    live=np.ones(len(i),bool)
    live[np.isin(i,i[ints])]=False
    order=ints.tolist()
    # Round up fractional pages in the cheapest forecast-feasible way.
    for _ in range(len(frac)+1):
        hh=rest>1e-12
        if not hh.any() and order:break
        if not live.any():break
        if not hh.any():hh=H[H]
        use=np.flatnonzero(live)
        g=gain[hh]
        need=rest[hh,None]
        cover=(g[:,use]>=need).all(0)
        if np.any(cover):
            j=use[np.lexsort((-g[:,use].sum(0),cost[use],~cover))[0]]
        else:
            j=use[np.argmax(np.minimum(g[:,use],need).sum(0)/cost[use])]
        live[i==i[j]]=False
        rest-=gain[:,j]
        order.append(j)
    assert len(order)
    return candidates[order]
