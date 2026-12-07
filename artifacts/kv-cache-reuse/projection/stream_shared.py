"""Tile-at-a-time cold, warm and scratch accesses for the deterministic shared feature."""
import argparse,gzip,hashlib,json
from pathlib import Path
import numpy as np
import cert_projection as c
import compact_projection as cp
from shared_projection import reduce_features
from cert_projection import B,D,H,BINS,ci,add,prod,ps,nrm,decode

def score_block(q,k,shift):
    lo,hi=ci.scores(q,k)
    return ci.exp_bounds(ci.down(lo-shift),ci.up(hi-shift))

def allocate_snapshot(p,q):
    # Every slice below belongs directly to the final archived payload.
    return dict(q_words=c.words(q),mask=np.zeros((p,B//8),dtype='u1'),
                point=np.empty((1,p,4,32),dtype='i1'),gamma=np.empty((1,p),dtype='<f4'),
                exp=np.empty((1,p,4),dtype='<i2'))

def profile(q,k):
    return reduce_features(cp.feature(q,cp.integer_tiles(k[None],(1,2))),1)[0,0]

def run_one(q,k,v,pool,st,vcap,snap,publish):
    n=len(k);p=pool//B;tk=k[pool:];tv=v[pool:]
    if st is None or not p:raise ArithmeticError('no usable tiles')
    centers,gammas,sigmas,energies=st
    low,hi=ci.norm_bounds(tv);vmax=max(vcap,float(hi.max()))
    sl,sh=ci.scores(q,tk);shift=sh.max(1)[:,None]
    w,wh=ci.exp_bounds(ci.down(sl-shift),ci.up(sh-shift))
    num=w@tv;z=w.sum(1)
    zl=ci.positive_sum_bounds(w)[0];zh=ps(wh)
    qlo=ci.positive_sum_bounds(np.maximum(0.,ci.down(w*np.maximum(0.,ci.down(low*low))[None])))[0]
    we=ps(np.maximum(0.,ci.up(wh-w)))
    mag=prod(zh,vmax);peak=max(1.,vmax)
    base=np.zeros(H)
    # These are the only full-pool query-residual payloads written in stage 1.
    spool=np.empty((p,H,B),dtype='<i2');exps=np.empty((p,H),dtype='<i2')
    saved_feature=np.empty((p,B),dtype='u1') if publish else None
    old_q=decode(snap['q_words']) if snap is not None else None
    for tile in range(p):
        # One load of the exact key tile feeds both current and older q dots.
        block=k[tile*B:(tile+1)*B]
        w,wh=score_block(q,block,shift)
        if not np.all(np.isfinite(wh)):raise ArithmeticError('nonfinite score envelope')
        if snap is None:
            f=np.zeros((1,B)); delta=np.zeros(D);gerr=0.
            if publish:saved_feature[tile]=profile(q,block)
        else:
            oldmask=np.unpackbits(snap['mask'][tile],bitorder='little')
            f=(profile(old_q,block)*oldmask).astype(float)[None]
            point=snap['point'][0,tile].astype(float)
            delta=np.ldexp(point,snap['exp'][0,tile,:,None]).reshape(D)
            gerr=float(snap['gamma'][0,tile])
        sig=float(sigmas[tile]);ge=float(gammas[tile]);center=decode(centers[tile]);ce=float(nrm(center));de=float(nrm(delta))
        l,h=ci.positive_sum_bounds(w)[0],ps(wh);zp=w.sum(1)
        z+=zp;zl=np.maximum(0.,ci.down(zl+l));zh=add(zh,h)
        qlo=np.maximum(0.,ci.down(qlo+ci.positive_sum_bounds(np.maximum(0.,ci.down(w*energies[tile].astype(float)[None])))[0]))
        we=add(we,ps(np.maximum(0.,ci.up(wh-w))))
        S=int(f.sum());fc=f-S/B
        denom=float(np.sum(fc*fc))
        coef=np.sum((w-zp[:,None]/B)*fc,axis=1)/(denom if denom else 1.)
        a=(zp-coef*S)/B;unrounded=w-a[:,None]-coef[:,None]*f
        rlo=ci.down(ci.down(w-a[:,None])-ci.up(coef[:,None]*f));rhi=ci.up(ci.up(w-a[:,None])-ci.down(coef[:,None]*f))
        exp=np.maximum(-1074,np.frexp(np.abs(unrounded).max(1))[1]-15).astype('<i2')
        unit=np.ldexp(np.ones(H),exp)
        rc=np.clip(np.rint(unrounded/unit[:,None]),-32767,32767).astype('<i2');dec=rc.astype(float)*unit[:,None]
        exps[tile]=exp;spool[tile]=rc
        eq=nrm(np.maximum(ci.up(rhi-dec),ci.up(dec-rlo)))
        base=add(base,add(add(prod(prod(B,np.abs(a)),ge),prod(prod(np.abs(coef),S),gerr)),prod(sig,eq)))
        num+=zp[:,None]*center[None]+(coef*S)[:,None]*delta[None]
        peak=max(peak,ce,de)
        mag=add(mag,add(prod(add(h,ps(np.abs(dec))),add(vmax,ce)),prod(prod(np.abs(coef),S),de)))
    scale=np.maximum(0.,ci.down(c.rootlo(zl)*c.rootlo(qlo)))
    if np.any(scale<=0):raise ArithmeticError('zero weighted scale')
    rnd=add(prod(ci._slack(4*n+4*D+2048),mag),prod(2.**-620,peak))
    fixed=add(add(base,prod(we,vmax)),rnd)
    curve=np.zeros((H,BINS))
    for tile in range(p):
        unit=np.ldexp(np.ones(H),exps[tile])
        sig=float(sigmas[tile]);rc=spool[tile]
        buck=c.bins(rc[:,None],unit[:,None],np.asarray([sig]),scale)[0]
        for head in range(H):
            power=np.bincount(buck,weights=rc[head].astype(float)**2,minlength=BINS)
            curve[head]+=np.sqrt(np.cumsum(power))*unit[head]*sig
    acceptable=np.flatnonzero(np.all(curve+fixed[:,None]<=.049*scale[:,None],axis=0))
    cut=int(acceptable[-1]+1) if len(acceptable) else 0
    unpaid=np.zeros(H); opened=0;md=hashlib.sha256();owner=[]
    next_snapshot=allocate_snapshot(p,q) if publish else None
    for tile in range(p):
        unit=np.ldexp(np.ones(H),exps[tile]);sig=float(sigmas[tile]);rc=spool[tile]
        buck=c.bins(rc[:,None],unit[:,None],np.asarray([sig]),scale)[0]
        mask=buck>=cut;packed=np.packbits(mask,bitorder='little');md.update(packed.tobytes())
        ii=np.flatnonzero(mask);opened+=len(ii)
        # One paid V tile subset feeds both the correction and snapshot.
        paid=v[tile*B+ii];center=decode(centers[tile]);dec=unit[:,None]*rc[:,ii].astype(float)
        num+=dec@(paid-center)
        unpaid=add(unpaid,prod(prod(nrm(np.where(mask[None],0,rc).astype(float)),unit),sig))
        if next_snapshot is not None:
            part=cp.capture(saved_feature[tile][None,None],q,mask[None],paid,center[None],None)
            if part is None:
                next_snapshot=None
            else:
                next_snapshot['mask'][tile]=part['mask']
                for field in ('point','gamma','exp'):
                    next_snapshot[field][:,tile]=part[field][:,0]
        owner.append(packed) # audit-only. Neither read decisions nor the estimate depend on this list.
    out=num/z[:,None];ze=np.maximum(ci.up(z-zl),ci.up(zh-z))
    pressure=ci.up(add(add(fixed,unpaid),add(c.rounded_residual(num,z,out),prod(ze,nrm(out))))/scale)
    if not np.all(np.isfinite(pressure)&(pressure<=ci.down(.05))):
        raise ArithmeticError('outward output bound failed')
    # Independent nominal full-input replay after completing the streaming decision.
    true=q@k.T/np.sqrt(D); true=np.exp(true-true.max(1)[:,None]);ztrue=true.sum(1)
    full=true@v/ztrue[:,None]; rms=np.sqrt((true@np.einsum('nd,nd->n',v,v))/ztrue)
    obs=np.linalg.norm(out-full,axis=1)/rms
    assert np.all(obs<=pressure+1.e-10)
    mask=np.unpackbits(np.concatenate(owner),bitorder='little').astype(bool)
    mass=true[:,:pool][:,~mask].sum(1)/ztrue
    return dict(kept=opened,mask_sha=md.hexdigest(),cut=cut,bound=pressure.tolist(),observed=obs.tolist(),
                output_sha=c.hashes(out.astype('<f8')),unread_probability=mass.tolist(),fallback=False),next_snapshot

def run(args):
    man=json.loads(args.manifest.read_bytes())
    with gzip.open(args.paid,'rt') as f:ref=json.load(f)
    match={(r['id'],r['layer'],r['group'],r['offset']):r for r in ref['rows']}
    rows=[]
    for pr in man['prompts']:
        if args.prompt and pr['id'] not in args.prompt:continue
        for fn,digest in pr['layer_file_sha256'].items():
            layer=int(fn[6:8])
            if args.layers and layer not in args.layers:continue
            path=args.capture/pr['id']/fn;assert c.sha(path)==digest
            with np.load(path) as f:kk,vv,qq=f['k'],f['v'],f['q']
            for group in args.groups:
                k=c.decode(kk[:,group]);v=c.decode(vv[:,group]);qs=c.decode(qq[:,group*H:group*H+H])
                pos=pr['query_positions'];pool=max(0,(pos[0]+1-64)//B)*B;st,cap=c.seal(v[:pool]);snapshot=None
                offsets=[j for j in man['primary_offsets'] if j<len(pos)]
                if args.offsets:offsets=[j for j in offsets if j in args.offsets]
                for t,j in enumerate(offsets):
                    n=pos[j]+1; q=qs[j]; publish=args.mode=='shared1' and t==0 and len(offsets)>1
                    with np.errstate(all='ignore'):
                        try:
                            r,new=run_one(q,k[:n],v[:n],pool,st,cap,snapshot,publish)
                        except (ValueError,ArithmeticError):
                            r,new=c.execute(q,k[:n],v[:n],pool,None,cap,[],False)
                    if new is not None:snapshot=new
                    base=match[pr['id'],layer,group,j]
                    assert (r['kept'],r['mask_sha'],r['cut'],r['fallback'])==(base['kept'],base['mask_sha'],base['cut'],base['fallback'])
                    r.update(id=pr['id'],workload=pr['workload'],layer=layer,group=group,offset=j,n=n,pool=pool,
                             worst_bound_delta=float(np.max(np.abs(np.asarray(r['bound'])-base['bound'])),)
                             if r['observed'] is not None else 0.)
                    rows.append(r)
                print(pr['id'],layer,group,flush=True)
        rec=dict(source=c.sha(__file__),main=c.sha(c.__file__),compact=c.sha(cp.__file__),baseline=c.sha(args.paid),
                 manifest=c.sha(args.manifest),rows=rows,mode=args.mode)
        args.out.write_bytes(gzip.compress((json.dumps(rec,separators=(',',':'))+'\n').encode(),mtime=0))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('capture','manifest','paid','out'):ap.add_argument(name,type=Path)
    ap.add_argument('--prompt',nargs='*');ap.add_argument('--layers',nargs='+',type=int)
    ap.add_argument('--groups',nargs='+',type=int,default=[0,1]);ap.add_argument('--offsets',nargs='+',type=int)
    ap.add_argument('--mode',choices=['shared1','static'],default='shared1');run(ap.parse_args())
