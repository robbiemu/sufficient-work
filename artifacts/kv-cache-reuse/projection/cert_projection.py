"""Paid previous-query value features with a deterministic weighted-RMS output certificate.

Only the integer feature on values opened by a prior query is published. Its
zero on all other rows is part of the definition. Global thresholds read a
signed 16-bit per-head residual spool twice after its first write. The dense
audit is separate from the single-pass live score/weight calculation.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import kv_cert_intervals as ci
from kv_region_tree import round_bf16
from replay_kv_joint_summary import spectral_upper
from replay_kv_decoder_certificates import rounded_residual

B,D,H=128,128,6
BINS=257
TARGET=.05
TINY=np.nextafter(0.,1.)

def sha(file):
    with open(file,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def hashes(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()

def decode(x):
    return (x.astype('u4')<<16).view('f4').astype('f8')

def align(x):
    return 128*((int(x)+127)//128)

def words(x):
    return (x.astype('<f4').view('<u4')>>16).astype('<u2')

def f32(x,upper):
    approx=np.asarray(x,dtype='<f4')
    rounded=approx.astype(float)
    wrong=(rounded<x) if upper else (rounded>x)
    return np.where(wrong,np.nextafter(approx,np.float32(np.inf if upper else -np.inf)),approx).astype('<f4')

def rootlo(x):
    candidate=np.maximum(0.,ci.down(ci.down(np.sqrt(x))))
    return np.where(ci.up(candidate*candidate)<=x,candidate,0.)

def add(a,b):
    return ci.up(a+b)

def prod(a,b):
    return ci.up(a*b)

def ps(x,axis=-1):
    return ci.positive_sum_bounds(x,axis)[1]

def nrm(x):
    return ci.norm_bounds(x)[1]

def field_weights(codes,v):
    return np.matmul(codes.transpose(1,0,2),v).transpose(1,0,2)

def _seal_nonempty(v):
    """Finite independent append summaries. All reductions are tile local."""
    values=v.reshape(-1,B,D); p=len(values)
    lo,hi=ci.sum_bounds(values,axis=1)
    lo,hi=lo/B,hi/B
    center=round_bf16(.5*lo+.5*hi)
    gamma=f32(nrm(np.maximum(ci.up(center-lo),ci.up(hi-center))),True)
    f=values-center[:,None,:]; gram=f.transpose(0,2,1)@f
    pk=np.abs(f).max(axis=(1,2))
    ge=add(prod(ci._slack(B+2),prod(B,prod(pk,pk))),2.**-640)
    fe=np.maximum(np.abs(ci.up(f)-f),np.abs(f-ci.down(f))).max(axis=(1,2))
    sig=f32(add(np.array([spectral_upper(g,e) for g,e in zip(gram,ge)]),prod(B,ci.up(fe))),True)
    low,high=ci.norm_bounds(values)
    en=f32(np.maximum(0.,ci.down(low*low)),False)
    if not all(np.all(np.isfinite(x)) for x in (en,sig,gamma,center)):
        raise ArithmeticError("unrepresentable sealed summary")
    stream=(words(center),gamma,sig,en)
    return stream,float(np.max(high))

def seal(v):
    if len(v)==0:
        return None,0.
    with np.errstate(all='ignore'):
        try:
            return _seal_nonempty(v)
        except (ArithmeticError, np.linalg.LinAlgError):
            return None,float(nrm(v).max())

def harvest(q,feature,keep,paid,center):
    """Quantized weight on opened rows only; the feature source can be arbitrary."""
    code=(feature*keep[None]).astype('u1')
    mask=keep.ravel()
    temp=np.zeros((len(mask),D)); temp[mask]=paid
    vs=temp.reshape(-1,B,D)
    tot=code.astype('i8').sum(2); den=np.maximum(1,tot)
    est=field_weights(code.astype(float),vs)
    # Exact products of uint8 and BF16. A bound on norms rather than any unopened data.
    pk=np.abs(vs).max(axis=(1,2))
    radius=add(prod(ci._slack(B+2),prod(tot,pk[None])),2.**-640)
    lo=ci.down(ci.down(ci.down(est-radius[:,:,None])/den[:,:,None])-center[None])
    hi=ci.up(ci.up(ci.up(est+radius[:,:,None])/den[:,:,None])-center[None])
    point=round_bf16(.5*lo+.5*hi)
    gamma=f32(nrm(np.maximum(ci.up(point-lo),ci.up(hi-point))),True)
    point[tot==0]=0.;gamma[tot==0]=0.
    if not np.all(np.isfinite(point)) or not np.all(np.isfinite(gamma)):
        return None
    return dict(q=q.copy(),code=code,point=words(point),gamma=gamma)

def select(bank,q):
    elig=np.stack([a['q'] for a in bank])
    idx=np.linalg.norm(elig-q[None],axis=2).argmin(0)
    return {key:np.array([bank[j][key][h] for h,j in enumerate(idx)]) for key in ['code','point','gamma']},idx

def bins(codes,units,sig,scale):
    priority=np.max(np.abs(codes.astype(float))*units[:,:,None]*sig[None,:,None]/scale[:,None,None],axis=0)
    # Sorting heuristic only. The independently enclosed final mask decides acceptance.
    with np.errstate(divide='ignore'):
        positive=np.maximum(priority,np.finfo(float).tiny)
        return np.clip(np.floor(8*np.log2(positive))+240,0,BINS-1).astype('i2')

def choose(code,units,sig,scale,fixed,frac):
    h,p,b=code.shape
    bucket=bins(code,units,sig,scale)
    offsets=(np.arange(p)*BINS)[:,None]
    assigns=(bucket+offsets).ravel()
    curve=np.zeros((h,BINS))
    for j in range(h):
        power=code[j].astype(float)**2
        sums=np.bincount(assigns,weights=power.ravel(),minlength=p*BINS).reshape(p,BINS)
        # Each integral row-sum of squares is < 2^48, exactly represented.
        curve[j]=(np.sqrt(np.cumsum(sums,axis=1))*units[j,:,None]*sig[:,None]).sum(0)
    idx=np.where(np.all(curve+fixed[:,None] <= frac*scale[:,None],axis=0))[0]
    cut=(int(idx[-1])+1) if len(idx) else 0
    return bucket>=cut,cut

def rounding_magnitude(zhi,coef,stotal,point,decoded,vcap,center):
    # Gamma for point products, raw-minus-center subtraction, either reduction ordering,
    # and final additions. Norm-l1 majorants avoid any coordinate cancellation.
    cmax=float(np.max(nrm(center)))
    dmax=float(np.max(nrm(point)))
    tmass=ps(np.abs(decoded).reshape(H,-1))
    bmass=ps(prod(np.abs(coef),stotal))
    mag=add(prod(add(zhi,tmass),add(vcap,cmax)),prod(bmass,dmax))
    return mag, max(1.,cmax,dmax,vcap)

def _execute_stream(q,k,v,pool,static,cap_global,bank,need_write,capture_hook=None):
    """V[:pool] may be inspected only after choosing the audited row mask."""
    p=pool//B;n=len(k);center_words,cerr,sc,energy=static
    center=decode(center_words);sig=sc.astype(float);gamma0=cerr.astype(float)
    tk,tv=k[pool:],v[pool:]
    vl,vh=ci.norm_bounds(tv); vmax=max(cap_global,float(np.max(vh)))
    slo,shi=ci.scores(q,k); shift=np.max(shi[:,pool:],axis=1)[:,None]
    w,wh=ci.exp_bounds(ci.down(slo-shift),ci.up(shi-shift));wp=w[:,:pool].reshape(H,p,B)
    if not np.all(np.isfinite(wh)):raise ArithmeticError('exponential range: dense fallback required')
    z=w.sum(1);zl=ci.positive_sum_bounds(w)[0];zh=ps(wh)
    qlo=np.maximum(0.,ci.down(w*np.r_[energy.ravel().astype(float),np.maximum(0.,ci.down(vl*vl))][None]))
    qlo=ci.positive_sum_bounds(qlo)[0]
    scale=np.maximum(0.,ci.down(rootlo(zl)*rootlo(qlo)))
    if np.any(scale<=0):raise ArithmeticError('zero RMS lower endpoint: dense fallback required')
    eweight=prod(ps(np.maximum(0.,ci.up(wh-w))),vmax)
    zpage=wp.sum(2)
    if bank:
        old,index=select(bank,q); f=old['code'].astype(float);vold=decode(old['point']);gerr=old['gamma'].astype(float)
        fsum=f.sum(2); fc=f-fsum[:,:,None]/B;wc=wp-zpage[:,:,None]/B
        den=np.sum(fc*fc,axis=2);coef=np.sum(wc*fc,axis=2)/np.where(den>0,den,1.)
    else:
        f=np.zeros_like(wp);vold=np.zeros((H,p,D));gerr=np.zeros((H,p));fsum=np.zeros((H,p));coef=np.zeros((H,p));index=np.full(H,-1)
    alpha=(zpage-coef*fsum)/B
    r=wp-alpha[:,:,None]-coef[:,:,None]*f
    rlo=ci.down(ci.down(wp-alpha[:,:,None])-ci.up(coef[:,:,None]*f))
    rhi=ci.up(ci.up(wp-alpha[:,:,None])-ci.down(coef[:,:,None]*f))
    rmax=np.max(np.abs(r),axis=2)
    power=np.frexp(rmax)[1];ex=np.maximum(-1074,power-15).astype('<i2')
    unit=np.ldexp(np.ones((H,p)),ex)
    code=np.clip(np.rint(r/unit[:,:,None]),-32767,32767).astype('<i2')
    decoded=code.astype(float)*unit[:,:,None]
    delta=np.maximum(ci.up(rhi-decoded),ci.up(decoded-rlo)); eq=nrm(delta)
    base=add(add(prod(prod(B,np.abs(alpha)),gamma0[None]),prod(prod(np.abs(coef),fsum),gerr)),prod(sig[None],eq))
    num0=(zpage[:,:,None]*center[None]+(coef*fsum)[:,:,None]*vold).sum(1)+w[:,pool:]@tv
    abs_mag, peak=rounding_magnitude(zh,coef,fsum,vold,decoded,vmax,center)
    rnd=add(prod(ci._slack(4*n+4*D+2048),abs_mag),prod(2.**-620,peak))
    zerr=np.maximum(ci.up(z-zl),ci.up(zh-z))
    fixed=add(add(ps(base),eweight),rnd)
    current_feature=None
    if need_write and capture_hook is None:
        peakw=wp.max(2,keepdims=True)
        current_feature=np.clip(np.rint(255*(wp/np.where(peakw>0,peakw,1.))),0,255).astype('u1')
    mask,cut=choose(code,unit,sig,scale,fixed,.049)
    def emit(mask):
        keep=mask.ravel()
        paid=v[:pool][keep]
        delta_v=paid-center[np.flatnonzero(keep)//B]
        num=num0+decoded.reshape(H,-1)[:,keep]@delta_v
        x=num/z[:,None]
        # Verify final masks using the directed integer-code norm; permit any order and cut.
        unpaid=np.where(mask[None],0,code)
        e=ps(prod(prod(nrm(unpaid.astype(float)),unit),sig[None]))
        error=add(add(fixed,e),add(rounded_residual(num,z,x),prod(zerr,nrm(x))))
        pressure=ci.up(error/scale)
        return x,pressure,paid
    x,bound,paid=emit(mask)
    fallback=not np.all(np.isfinite(bound)&(bound<=ci.down(TARGET)))
    if fallback:
        raise ArithmeticError("chosen mask failed its interval test")
    newer=(capture_hook or harvest)(q,current_feature,mask,paid,center) if need_write else None
    # Independent nominal dense audit uses all V only after the paid mask, output and snapshot are fixed.
    true=q@k.T/np.sqrt(D); rw=np.exp(true-true.max(1)[:,None]); zz=rw.sum(1); yy=(rw@v)/zz[:,None]
    true_scale=np.sqrt((rw@np.einsum('ij,ij->i',v,v))/zz)
    obs=np.linalg.norm(x-yy,axis=1)/true_scale
    assert np.all(obs<=bound+1.e-11)
    mass=rw[:,:pool].reshape(H,p,B)
    unread=(mass*(~mask)[None]).sum((1,2))/zz
    row=dict(kept=int(mask.sum()),bound=bound.tolist(),observed=obs.tolist(),unread_probability=unread.tolist(),
        cut=cut,fallback=fallback,bank_idx=index.tolist(),mask_sha=hashes(np.packbits(mask.ravel(),bitorder='little')),
        output_sha=hashes(x.astype('<f8')))
    return row,newer

def execute(q,k,v,pool,static,cap_global,bank,need_write,capture_hook=None):
    """If an interval or stored number is unusable, reread all BF16 pairs."""
    reason="dense-only sealed header" if static is None else None
    if reason is None:
        with np.errstate(all="ignore"):
            try:
                return _execute_stream(q,k,v,pool,static,cap_global,bank,need_write,capture_hook)
            except (ArithmeticError,ValueError) as ex:
                reason=str(ex)
    from retained_rms import retained_value
    lo,hi=ci.norm_bounds(v)
    x,bound=retained_value(q,k,v,lo,float(hi.max()),np.zeros(len(q)))
    if not np.all(np.isfinite(bound)&(bound<=ci.down(TARGET))):
        raise ArithmeticError("finite dense interval did not resolve the requested tolerance")
    true_mask=np.ones(pool,dtype=bool)
    row=dict(kept=pool,bound=bound.tolist(),observed=None,unread_probability=[0.]*H,
             cut=0,fallback=True,fallback_reason=reason,bank_idx=[-1]*H,
             mask_sha=hashes(np.packbits(true_mask,bitorder="little")),output_sha=hashes(x.astype("<f8")))
    return row,None

def fallback_ledger(ledger,row):
    # Cold upper allowance for the failed attempt, full norm and dense evaluations,
    # including the possible integer-score retry. Zero on every measured trace.
    extra=8*ledger["raw_key"] if row["fallback"] else 0
    ledger["fallback_extra_upper"]=extra
    for key in ("raw_kv_total","packed_kv_total"):
        if key in ledger:
            ledger[key]+=extra
    return ledger

def ledger(n,pool,kept,has_old,write,bank_size,packed):
    p=pool//B
    # Each homogeneous array and bank slot/head begins on its own 128-byte boundary.
    stat=align(p*D*2)+2*align(4*p)+align(4*pool)+128
    archive=H*(align(pool)+align(p*D*2)+align(p*4)+align(2*D))
    ex=align(2*H*p)
    spool=align(2*H*pool)
    # Second/third steps fetch each residual+scale; the spectral field twice, the center once.
    stage=3*(spool+ex)+2*align(4*p)+align(p*D*2)
    # If harvesting, current compact features pass through scratch before the selected V rows are known.
    pending=2*H*align(pool) if write else 0
    # Every snapshot candidate direction is read for bank selection, selected feature columns are read once.
    old=archive-H*align(2*D)+bank_size*H*align(2*D) if has_old else 0
    pub=archive if write else 0
    values=256*((n-pool)+kept)
    other=stat+stage+pending+old+pub+values
    result=dict(static_read=stat,spool_read_write=stage,pending_feature_read_write=pending,old_read=old,
                snapshot_write=pub,value_read=values,raw_key=256*n,raw_kv_total=256*n+other,
                snapshot_bytes=archive,static_bytes=stat,residual_spool_bytes=spool+ex)
    if packed is not None:result.update(packed_key=packed,packed_kv_total=packed+other)
    return result

def run(capture,manifest,out,formats,opts):
    m=json.loads(manifest.read_bytes()); docs=[];pm={}
    if formats:
        with gzip.open(formats,'rt') as f: fmt=json.load(f)
        for r in fmt['layouts']:
            pm[r['prompt'],r['layer'],r['group'],r['pool']]=r['layouts']['deflate']['packed']
    for pr in m['prompts']:
        if opts.prompt and pr['id'] not in opts.prompt:continue
        for fn,digest in pr['layer_file_sha256'].items():
            file=capture/pr['id']/fn; assert sha(file)==digest
            with np.load(file,allow_pickle=False) as z:
                assert z['query_positions'].tolist()==pr['query_positions']
                qq,kk,vv=z['q'],z['k'],z['v']
            layer=int(fn[6:8]);pos=pr['query_positions']
            for g in range(2):
                q=decode(qq[:,g*H:g*H+H]);k=decode(kk[:,g]);v=decode(vv[:,g])
                assert np.all(np.isfinite(q)) and np.all(np.isfinite(k)) and np.all(np.isfinite(v))
                pool=(pos[0]+1-64)//B*B
                st,cap=seal(v[:pool]); group=[]
                for mode in opts.modes:
                    banks=[];offsets=[j for j in m['primary_offsets'] if j<len(pos)]
                    for t,j in enumerate(offsets):
                        n=pos[j]+1
                        want=(mode=='bank' and t%2==0 and t<len(offsets)-1) or (mode=='one' and t==0 and len(offsets)>1)
                        row,new=execute(q[j],k[:n],v[:n],pool,st,cap,banks,want)
                        pk=pm[pr['id'],layer,g,pool]+256*(n-pool) if pm else None
                        row.update(fallback_ledger(ledger(n,pool,row['kept'],bool(banks),want,len(banks),pk),row))
                        if new is not None:banks.append(new)
                        row.update(id=pr['id'],workload=pr['workload'],layer=layer,group=g,offset=j,
                            position=pos[j],n=n,pool=pool,mode=mode,bank_after=len(banks))
                        group.append(row)
                docs.extend(group)
            print(pr['id'],fn,flush=True)
        receipt=dict(source=sha(__file__),manifest=sha(manifest),formats=sha(formats) if formats else None,
            numpy=np.__version__,helpers={a:sha(Path(a)) for a in (ci.__file__,spectral_upper.__code__.co_filename,
            round_bf16.__code__.co_filename,rounded_residual.__code__.co_filename)},rows=docs)
        if out.suffix=='.gz':
            out.write_bytes(gzip.compress((json.dumps(receipt,separators=(',',':'))+'\n').encode(),mtime=0))
        else:out.write_text(json.dumps(receipt,separators=(',',':'))+'\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('capture',type=Path);ap.add_argument('manifest',type=Path)
    ap.add_argument('output',type=Path);ap.add_argument('--formats',type=Path);ap.add_argument('--modes',nargs='+',choices=['static','one','bank'],default=['static','one','bank'])
    ap.add_argument('--prompt',nargs='*');args=ap.parse_args()
    run(args.capture,args.manifest,args.output,args.formats,args)
