"""Independent query decisions and high-precision truth at fourth-panel p95 boundary."""
from decimal import Decimal, localcontext
import gzip
import hashlib
import json
import math
import sys

import numpy as np

from audit_wire import candidate, independent_decode
from settings import WORK, FOURTH_CAPS, FOURTH_STORES, FIFTH_CAPS, FIFTH_STORES

ci=candidate.ci
ID="ruler-niah_multikey_1-seed-25-32768"
OFF=36
ALPHA=.005
G=1


def decode(x):
    return (x.astype("<u4") << 16).view("<f4")


def rn32_bf16(x):
    b=np.asarray(x,dtype="<f4").view("<u4")
    t,l=b>>16,b&65535
    return (t+((l>32768)|((l==32768)&((t&1)!=0)))).astype("<u2")


def rotation(pair0,pair1,c,s):
    r=lambda v:decode(rn32_bf16(v))
    return np.column_stack((r(r(pair0*c)+r(-pair1*s)),r(r(pair1*c)+r(pair0*s))))


def grouped(lo,hi,ids):
    order=np.argsort(ids,kind="stable")
    ordered=ids[order]
    starts=np.r_[0,np.flatnonzero(ordered[1:]!=ordered[:-1])+1]
    gap=ci._slack(len(ids))
    return (np.maximum(0,ci.down(np.add.reduceat(lo[:,order],starts,axis=1)*(1-gap))),
            ci.up(np.add.reduceat(hi[:,order],starts,axis=1)*(1+gap)))


def pbelow(x):return ci.positive_sum_bounds(x)[0]
def pabove(x):return ci.positive_sum_bounds(x)[1]
def mup(a,b):return ci.up(a*b)
def mlo(a,b):return np.maximum(0.,ci.down(a*b))
def ws(q,k,shift):
    a,b=ci.scores(q,k)
    return ci.exp_bounds(ci.down(a-shift[:,None]),ci.up(b-shift[:,None]))


def denom(z,e):
    def sl(x):
        v=np.maximum(0.,ci.down(np.sqrt(x)))
        return np.where(ci.up(v*v) <= x,v,0.)
    return mlo(sl(z),sl(e))


def risk(lo,hi,coef,energy,z0,e0):
    z=np.maximum(0.,ci.down(z0+pbelow(lo)))
    e=np.maximum(0.,ci.down(e0+pbelow(mlo(lo,energy))))
    numerator=pabove(mup(mup(ci.up(hi-lo),.5),coef))
    return ci.up(numerator/denom(z,e))


def paid_mass(raw_boxes,exact,ids,q,shift,tw,norms,tn):
    low_scores,high_scores=ci.box_scores(q,*raw_boxes)
    wlo,whi=ci.exp_bounds(ci.down(low_scores[0]-shift[:,None]),ci.up(high_scores[1]-shift[:,None]))
    lo,hi=grouped(wlo,whi,ids)
    flo,fhi=ws(q,exact,shift)
    z0=pbelow(tw[0]);te=mlo(tn[0],tn[0]);e0=pbelow(mlo(tw[0],te))
    energy=mlo(norms[0],norms[0]);cap=max(tn[1].max(),norms[1].max())
    coef=ci.up(norms[1]+cap)
    c=lo.shape[1];pages=(c+2)//3
    widths=mup(ci.up(hi-lo),coef)
    by_page=np.pad(widths,((0,0),(0,3*pages-c))).reshape(6,pages,3).sum(2)
    score=(by_page/z0[:,None]).max(0)
    order=np.lexsort((np.arange(len(score)),-score))
    pressure=risk(lo,hi,coef,energy,z0,e0);start=pressure.copy()
    opened=[]
    for j in range(0,pages,8):
        if pressure.max()<=ALPHA:break
        last=pressure.copy()
        batch=sorted(order[j:j+8]);classes=np.concatenate([np.arange(3*i,min(c,3*i+3)) for i in batch])
        rows=np.flatnonzero(np.isin(ids,classes))
        idx=ids[rows];ll,hh=grouped(flo[:,rows],fhi[:,rows],idx)
        lo[:,classes],hi[:,classes]=ll,hh
        opened.extend(batch);pressure=risk(lo,hi,coef,energy,z0,e0)
    return lo,hi,start,pressure,last,opened


def choose_values(lo,hi,tw,tv,norms,v,stored):
    sl,su=tw
    tvn=ci.norm_bounds(tv)
    Z=np.maximum(0.,ci.down(pbelow(lo)+pbelow(sl)))
    E=np.maximum(0.,ci.down(pbelow(mlo(lo,mlo(norms[0],norms[0])))+
                             pbelow(mlo(sl,mlo(tvn[0],tvn[0])))))
    scale=denom(Z,E)
    upper_z=ci.up(pabove(hi)+pabove(su))
    maxnorm=max(norms[1].max(),tvn[1].max())
    mid=lo*.5+hi*.5
    denom_hat=sl.sum(1)+mid.sum(1)
    zradius=np.maximum(ci.up(denom_hat-Z),ci.up(upper_z-denom_hat))
    rad=np.maximum(ci.up(hi-mid),ci.up(mid-lo))
    numradius=ci.up(pabove(mup(rad,norms[1]))+mup(pabove(ci.up(su-sl)),maxnorm))
    rounding=ci.up(mup(ci._slack(len(v)+len(tv)+16),mup(upper_z,maxnorm))+2.**-600)
    budget=ci.down(.048*scale-ci.up(ci.up(numradius+rounding)+mup(zradius,maxnorm)))
    loss=mup(mid,norms[1])
    rating=(loss/scale[:,None]).max(0)
    order=np.lexsort((np.arange(len(v)),-rating))
    remaining=ci.up(np.cumsum(loss[:,order[::-1]],axis=1)[:,::-1]*(1.+ci._slack(len(order))))
    cuts=np.flatnonzero((remaining<=budget[:,None]).all(0))
    cut=cuts[0] if len(cuts) else len(order)
    used=order[:cut]
    mask=np.zeros(len(order),dtype=bool);mask[used]=True
    assert np.packbits(mask,bitorder="little").tobytes().hex()==stored["value_mask"]
    num=sl@tv + mid[:,used]@v[used]
    shown=num/denom_hat[:,None]
    rem=pabove(loss[:,order[cut:]])
    sumerr=ci.up(numradius+ci.up(rounding+rem))
    prod=denom_hat[:,None]*shown
    delta=np.maximum(np.abs(ci.down(num-ci.up(prod))),np.abs(ci.up(num-ci.down(prod))))
    resid=ci.up(sumerr+ci.up(mup(zradius,ci.norm_bounds(shown)[1])+ci.norm_bounds(delta)[1]))
    bound=ci.up(resid/scale)
    assert np.array_equal(bound,np.array(stored["bound"]))
    assert hashlib.sha256(shown.astype("<f8").tobytes()).hexdigest()==stored["output_sha256"]
    return shown, bound, Z, E


def int_repr(w):
    # Each entry is a signed integer times a single power of two for the entire tensor.
    table={}
    keys=np.unique(w)
    terms=[]
    for code in map(int,keys):
        sign=-1 if code&32768 else 1
        exp=(code>>7)&255;frac=code&127
        assert exp!=255
        coeff=sign*(128+frac if exp else frac); offset=exp-134 if exp else -133
        table[code]=(coeff,offset)
        if coeff:terms.append(offset)
    power=min(terms)
    lut=np.zeros(65536,dtype=object)
    for code,(coeff,offset) in table.items():
        lut[code]=coeff<<(offset-power) if coeff else 0
    return lut[w],power


def decimal_truth(qword,kword,vbank,vtail,ids,shift,lo,hi,x,zmin,emin,bound):
    qi,qa=int_repr(qword)
    ki,ka=int_repr(kword)
    vi,va=int_repr(np.concatenate((vbank,vtail)))
    c=len(vbank); eunit=np.sum(vi*vi,axis=1)
    dots=qi@ki.T
    outcomes=[]
    with localcontext() as ctx:
        ctx.prec=64
        dscale=Decimal(2)**int(qa+ka) / Decimal(128).sqrt()
        vscale=Decimal(2)**int(va)
        for h in range(6):
            logshift=Decimal.from_float(float(shift[h]))
            weights=[(Decimal(d)*dscale-logshift).exp() for d in dots[h]]
            by=[Decimal(0) for _ in range(c)]
            for cls,w in zip(ids,weights):by[cls]+=w
            assert all(Decimal.from_float(float(l))<=a<=Decimal.from_float(float(u)) for l,a,u in zip(lo[h],by,hi[h]))
            rich=by+weights[len(ids):]
            Z=sum(rich);E=sum(z*n for z,n in zip(rich,eunit))*vscale**2
            assert Decimal.from_float(float(zmin[h]))<=Z and Decimal.from_float(float(emin[h]))<=E
            target=[sum(w*int(n) for w,n in zip(rich,vi[:,lane]))*vscale/Z for lane in range(128)]
            error=(sum((Decimal.from_float(float(xx))-yy)**2 for xx,yy in zip(x[h],target))/(E/Z)).sqrt()
            assert error<=Decimal.from_float(float(bound[h]))
            outcomes.append(float(error))
    return outcomes


def main():
    panel,ident,off="fourth",ID,OFF
    if len(sys.argv)==4:
        panel,ident,off=sys.argv[1],sys.argv[2],int(sys.argv[3])
    assert panel in ("fourth","fifth")
    records=json.loads(gzip.decompress((WORK/(panel+".json.gz")).read_bytes()))
    h=next(h for h in records["histories"] if h["id"]==ident)
    record=next(c for c in h["calls"] if c["offset"]==off)
    expected=record["staged"]["groups"][G]
    prefix=h["pool"]; n=record["n"]
    folder=(FOURTH_STORES if panel=="fourth" else FIFTH_STORES)/ident
    src=(FOURTH_CAPS if panel=="fourth" else FIFTH_CAPS)/ident/"layer_00.npz"
    ids=np.fromfile(folder/"indices.bin","<u2",count=prefix)
    bank=np.fromfile(folder/"prototypes.bin","<u2").reshape(-1,2,2,128)
    tail=np.fromfile(folder/"tail.bin","<u2").reshape(-1,2,2,128)[:n-prefix]
    words=bank[:,0,G];vwords=bank[:,1,G]
    with np.load(src) as cap:
        qword=cap["q"][off,6:12];kword=cap["k"][:n,G];vword=cap["v"][:n,G]
    assert np.array_equal(np.concatenate((vwords[ids],tail[:,1,G])),vword)
    assert np.array_equal(tail[:,0,G],kword[prefix:])
    pre=decode(words).astype("f8")
    order=np.argsort(-np.hypot(pre[:,:64],pre[:,64:]).max(axis=0),kind="stable")
    stage=candidate.SplitKeys(words,4,order,24)
    kept,coarse,reconstructed,_=independent_decode(stage)
    assert h["key_and_value_formats"][G]["stage"]["coarse_sha256"]==stage.coarse_digest
    freq=(np.float32(1.)/np.power(np.float32(1_000_000),np.arange(64,dtype="<f4")/np.float32(64)))
    phase=np.arange(prefix,dtype="<f4")[:,None]*freq[None,:]
    co=decode(rn32_bf16(np.cos(phase))); si=decode(rn32_bf16(np.sin(phase)))
    x,y=np.split(decode(reconstructed[ids]),2,axis=1)
    exact=rotation(x,y,co,si)
    assert np.array_equal(exact,decode(kword[:prefix]))
    mask=np.where(kept,0,15).astype("<u2")
    a=decode(coarse[ids]);b=decode(coarse[ids]|mask)
    ls=np.split(np.minimum(a,b),2,axis=1);us=np.split(np.maximum(a,b),2,axis=1)
    l=np.full(a.shape,np.inf,dtype="<f4");u=-l
    for left in [ls[0],us[0]]:
        for right in [ls[1],us[1]]:
            rot=rotation(left,right,co,si);l=np.minimum(l,rot);u=np.maximum(u,rot)
    assert np.all(l<=exact) and np.all(exact<=u)
    q=decode(qword).astype("f8")
    tk=decode(tail[:,0,G]).astype("f8");tv=decode(tail[:,1,G]).astype("f8")
    v=decode(vwords).astype("f8")
    shift=ci.scores(q,tk)[1].max(1);tw=ws(q,tk,shift)
    norms=ci.norm_bounds(v);tn=ci.norm_bounds(tv)
    lo,hi,initial,final,previous,opened=paid_mass((l.astype("f8"),u.astype("f8")),exact,ids,q,shift,tw,norms,tn)
    mask=np.zeros(expected["all_pages"],dtype=bool);mask[opened]=True
    assert np.packbits(mask,bitorder="little").tobytes().hex()==expected["initial_page_mask"]
    assert np.array_equal(final,np.array(expected["final_key_pressure"]))
    assert all((f is None and not math.isfinite(x)) or f==x for f,x in zip(expected["initial_key_pressure"],initial))
    print("actual group",ident,off,"native prefix words",exact.size,"pages",int(mask.sum()),"of",len(mask),
          "previous and final maximum pressure",max(previous),max(final),flush=True)
    shown,bound,zmin,emin=choose_values(lo,hi,tw,tv,norms,v,expected)
    print("exact output and bound replays",expected["output_sha256"],bound.tolist(),flush=True)
    if panel=="fifth":
        # Compare the independent paid page-by-page routed interval to the centered reader's actual input.
        with np.load(WORK/(panel+"-masses")/(ident+f"-g{G}.npz")) as masses:
            for a,key in ((lo,"lower"),(hi,"upper")):
                assert np.array_equal(a,masses[f"drop4-keep24-budget0.005/{off}/{key}"])
        centered=json.loads(gzip.decompress((WORK/"planes-centered-fifth.json.gz").read_bytes()))
        h2=next(t for t in centered["histories"] if t["id"]==ident)
        c2=next(t for t in h2["calls"] if t["offset"]==off)
        expected=c2["methods"]["staged"]["groups"][G]
        paid=np.unpackbits(np.frombuffer(bytes.fromhex(expected["value_mask"]),dtype="u1"),bitorder="little")[:len(v)].astype(bool)
        assert expected["components"]["values"]==paid.sum()*256
        mid=lambda a,b:np.clip(.5*a+.5*b,a,b)
        weights=np.concatenate((mid(*tw),mid(lo[:,paid],hi[:,paid])),axis=1)
        physical_values=np.concatenate((tv,v[paid]))
        den=np.concatenate((weights,hi[:,~paid]),axis=1).sum(1)
        shown=(weights@physical_values)/den[:,None]
        assert hashlib.sha256(shown.astype("<f8").tobytes()).hexdigest()==expected["output_sha256"]
        bound=expected["bound"]
        print("independent centered output",int(paid.sum()),"raw values",expected["output_sha256"],flush=True)
    obs=decimal_truth(qword,kword,vwords,tail[:,1,G],ids,shift,lo,hi,shown,zmin,emin,bound)
    assert np.allclose(np.array(obs),expected["observed"],rtol=0,atol=2e-13)
    print("64-digit real attention errors",obs,flush=True)


if __name__=="__main__":main()
