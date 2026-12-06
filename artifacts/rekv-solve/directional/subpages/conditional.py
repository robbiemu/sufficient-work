"""A signed sibling correction after one half of a shared 32-row seal is exact."""
import numpy as np

import reader as base
from kv_cert_intervals import sum_bounds


def midpoint(low, high):
    center = low/2 + high/2
    error = np.maximum(base.up(center-low),base.up(high-center))
    return center,error


def coefficients(q,k,v,header,u,weight_error,A,B,t,anchor,U,compact):
    """Create an offline table; each entry is private until its sibling opens."""
    K,V,*_=header
    k_proxy,steps,_,krow,kop,srow,sop=K
    v_proxy,c,vmu,vr,vop,vrow_center,vop_center=V
    groups,r,dim=k.shape
    assert r==16 and dim==128 and groups%2==0
    mate=np.arange(groups)^1
    up,down,add,mul=base.up,base.down,base.add,base.mul
    qn=mul(base.norm(q),base._inverse_sqrt_bounds(dim)[1])[:,None]
    dn=mul(base.norm(mul(abs(q[:,None,:]),steps)),base._inverse_sqrt_bounds(dim)[1])
    d=np.maximum(1.e-5,np.minimum(mul(qn,krow),mul(dn,srow)))
    D=np.minimum(mul(qn,kop),mul(dn,sop))
    assert d.max()<250.
    secant=up(up(base.exp_bounds(d,d)[1]-1)/d)
    remainder=up(up(secant-1)/d)

    measured=base.J.scores(q,k.reshape(-1,dim))
    predicted=base.J.scores(q,k_proxy.reshape(-1,dim))
    observed_low=down(measured[0]-predicted[1]).reshape(6,groups,r)
    observed_high=up(measured[1]-predicted[0]).reshape(6,groups,r)
    seen_score,seen_score_error=midpoint(sum_bounds(observed_low)[0][:,mate],
                                       sum_bounds(observed_high)[1][:,mate])
    vdiff=v-v_proxy
    seen_value,seen_value_error=midpoint(sum_bounds(down(vdiff),axis=1)[0][mate],
                                       sum_bounds(up(vdiff),axis=1)[1][mate])
    if compact:
        serialized_score=seen_score.astype("<f4").astype(float)
        serialized_value=base.J.round_bf16(seen_value)
        score_cast=up(np.maximum(up(serialized_score-seen_score),up(seen_score-serialized_score)))
        value_cast=up(np.maximum(up(serialized_value-seen_value),up(seen_value-serialized_value)))
        seen_score_error=add(seen_score_error,np.maximum(0.,score_cast))
        seen_value_error=add(seen_value_error,np.maximum(0.,value_cast))
        seen_score,seen_value=serialized_score,serialized_value
    # Seal one upper norm of each full-parent residual sum. The subtraction
    # and 32-term mean allowance is the one used in the directional seal.
    def parent_sum_cap(error):
        mean=error.reshape(groups//2,2*r,dim).mean(axis=1)
        norm_cap=mul(2*r,add(base.norm(mean),2.**-27))
        return base.prefixes(np.repeat(norm_cap,2),32)
    key_total=parent_sum_cap(k-k_proxy)
    value_total=parent_sum_cap(vdiff)

    mass=base.usum(u)
    l2=base.norm(u)
    peak=u.max(axis=-1)
    mean=u.mean(axis=-1)
    spread=base.distance_upper(u,mean[:,:,None])
    scale_error=add(mul(qn,key_total),seen_score_error)
    delta=-(mean*seen_score)
    delta_round=up(np.maximum(up(delta)-delta,delta-down(delta)))
    linear=add(add(mul(mean,scale_error),delta_round),mul(D,add(spread,weight_error)))
    quadratic=mul(np.minimum(mul(mass,mul(d,d)),mul(peak,mul(D,D))),remainder)
    loss=add(linear,weight_error)
    absolute=np.maximum(loss,add(linear,quadratic))
    j=np.minimum(mul(d,mass),mul(D,l2))
    key=add(np.minimum(mul(vrow_center,mul(secant,j)),
                       mul(mul(vop_center,secant),np.minimum(mul(l2,d),mul(peak,D)))),
            mul(vrow_center,weight_error))
    val=add(mul(vop,spread),mul(mean,add(value_total,base.norm(seen_value_error))))
    old_spread=base.distance_upper(u,(mass/r)[:,:,None])
    old_value=np.minimum(np.minimum(mul(mass,vr),mul(l2,vop)),
                         add(mul(old_spread,vop),mul(mass,vmu)))
    key_part=add(key,add(mul(absolute,base.distance_upper(c,anchor)),mul(t,loss)))
    k_only=base.prefixes(add(key_part,old_value),32)
    v_only=base.prefixes(add(up(A-old_value),val),32)
    combined=base.prefixes(add(key_part,val),32)
    new_b=base.prefixes(absolute,32)

    # Pick a proxy per head. Only the recorded caps and the paid sibling
    # determine the alternatives. Screen with a fixed distance scale.
    cap_a=np.stack((A,k_only,v_only,combined),axis=-1)
    cap_b=np.stack((B,new_b,B,new_b),axis=-1)
    choice=(cap_a+U*cap_b).argmin(axis=-1)
    key_shift=np.isin(choice,(1,3))
    value_shift=np.isin(choice,(2,3))
    delta=np.where(key_shift,delta,0.)
    left=delta[:,:,None]*c
    right=np.where(value_shift[:,:,None],mean[:,:,None]*seen_value,0.)
    nshift=left-right
    floor=down(down(left)-up(right))
    roof=up(up(left)-down(right))
    nerror=base.norm(np.maximum(up(nshift-floor),up(roof-nshift)))
    e=np.where(choice>0,up(nerror/U),0.)
    ac=np.take_along_axis(cap_a,choice[:,:,None],axis=-1)[...,0]
    bc=np.take_along_axis(cap_b,choice[:,:,None],axis=-1)[...,0]
    return ac,bc,delta,nshift,e,choice>0



def updater(q,k,v,header,u,weight_error,A,B,t,anchor,U,mtp,ntp,mexact,nexact,exact_error,weight_exact,compact):
    cond_a,cond_b,mass_shift,value_shift,shift_error,used=coefficients(
        q,k,v,header,u,weight_error,A,B,t,anchor,U,compact)
    mate=np.arange(len(k))^1
    up,add,mul=base.up,base.add,base.mul

    def update(st,ix,seen):
        assert len(ix)>0 and len(np.unique(ix))==len(ix) and not seen[ix].any()
        z,n,au,bu,e,du=st
        new_seen=seen.copy()
        new_seen[ix]=True
        remaining=mate[ix]
        first=remaining[~new_seen[remaining]]
        last=ix[seen[mate[ix]]]
        # Only these two paths access the conditional table. In each
        # case the other child has already been read by the receiver.
        def swap(old,a,b):
            old_terms=np.concatenate([a[:,ix][:,~seen[mate[ix]]],
                                      b[:,last],a[:,first]],axis=1)
            return up(up(old-base.positive_sum_bounds(old_terms)[0])+base.usum(b[:,first]))
        au=swap(au,A,cond_a)
        bu=swap(bu,B,cond_b)
        z=z+(mexact[:,ix]-mtp[:,ix]).sum(axis=1)
        n=n+(nexact[:,ix]-ntp[:,ix]).sum(axis=1)
        z=z+mass_shift[:,first].sum(axis=1)-mass_shift[:,last].sum(axis=1)
        n=n+value_shift[:,first].sum(axis=1)-value_shift[:,last].sum(axis=1)
        activity=np.r_[first,last]
        e=add(e,add(base.usum(exact_error[:,ix]),base.usum(shift_error[:,activity])))
        if len(activity):
            work=np.maximum(abs(mass_shift[:,activity]),up(base.norm(value_shift[:,activity])/U))
            du=add(du,base.usum(work))
        du=add(du,base.usum(weight_exact[:,ix]))
        z,n,e,wide=base.compact_checkpoint(z,n,e,U)
        rebuild=0
        if (z>0).all() and ((au/z>1.e4).any() or (bu/z>1.e4).any()):
            active=~new_seen
            seen_sibling=new_seen[mate[active]]
            au=base.usum(np.where(seen_sibling,cond_a[:,active],A[:,active]))
            bu=base.usum(np.where(seen_sibling,cond_b[:,active],B[:,active]))
            rebuild=1
        return (z,n,au,bu,e,du),wide,rebuild

    update.coefficients=(cond_a,cond_b,used)
    return update
