"""Verify byte floors for fractional midpoint assignments by integer weak duality."""
from keys import *

def limits(d,keys):
    from scipy.optimize import linprog
    from scipy.sparse import hstack,vstack,eye
    unit=centered.UNIT
    _,u=midpoint.pressure(d)
    z,k,a=map(centered.fixed,(d.mass[0],d.kmass[0],d.assoc))
    L=d.suffix[0]+z.sum(1)
    v=unit*(200*a+9*(z-k))//(9*L[:,None])
    F=d.kbytes+d.vbytes+41
    K=d.kbytes+41+24+60+568
    C=np.full(d.p,544)
    saving=[F-C,F-K] if keys else [F-C]
    weights=[u,v] if keys else [u]
    W=np.asarray(np.hstack(weights)/unit,float)
    b=np.ones(6)
    if keys:
        W=vstack([W,hstack([eye(d.p),eye(d.p)])])
        b=np.ones(6+d.p)
    cost=np.hstack(saving)
    min_gap=None
    for method in ('highs-ds','highs-ipm'):
        result=linprog(-cost/8192,W,b,bounds=(0,1),method=method)
        if not result.success:continue
        price=np.asarray([max(0,int(-x*8192*unit)) for x in result.ineqlin.marginals[:6]],dtype=object)
        local=[s.astype(object)*unit**2-price@w for s,w in zip(saving,weights)]
        saving_ub=int(sum(price)*unit+np.maximum(0,np.maximum.reduce(local)).sum())
        # Feasible primal point for the same downward-rounded LP. Scale all
        # coefficients by one exact common rational if any budget is exceeded.
        x=(np.clip(result.x,0,1)*unit).astype('int64').astype(object)
        den=max(unit*unit,max(np.hstack(weights)@x),unit*max(x.reshape(-1,d.p).sum(0)))
        saving_lb=int((x@cost)*unit**3//den)
        gap=(saving_ub-saving_lb)/unit**2
        assert gap>=0
        common=d.scan+54*d.p+int(F.sum())
        floor=common-(saving_ub//unit**2)
        if min_gap is None or gap<min_gap:
            min_gap=gap
            trial=dict(floor=int(floor),gap=gap,prices=price.tolist())
        if gap<.01:break
    assert min_gap is not None
    return trial

if __name__=='__main__':
    for ident,d in inputs(args()):
        setup(d)
        a=limits(d,False);b=limits(d,True)
        gap=100*(a['floor']-b['floor'])/d.densebytes
        rel=np.abs((d.fore_a-d.assoc)/d.assoc)
        hi=np.abs((d.high_a-d.assoc)/d.assoc)
        print(json.dumps(dict(**ident,dense=d.densebytes,full=a,keys=b,gap=gap,
            pred=np.quantile(rel,[.5,.95]).tolist(),high=np.quantile(hi,[.5,.95]).tolist())),flush=True)
