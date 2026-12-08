"""Physical paid changed-grid retrieval with a fresh audit of weighted omitted value distance."""
import argparse
import bisect
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import random
import struct
import sys

import numpy as np

from screen import native,rotate,sha

Q=40
BERN=1<<40
CP=1<<20


class Unavailable(Exception):
    pass


def units(x):
    if not np.isfinite(x).all() or x.max(initial=0)>2**12:
        raise Unavailable("proposal weight outside packed integer lattice")
    return np.ceil(np.ldexp(x,Q)).astype('i8')


class Bin:
    def __init__(self,a,n,exclude,uniform):
        i,j=np.searchsorted(exclude,[a,a+n])
        self.a=a
        self.h=(exclude[i:j]-a).tolist()
        self.rank=[v-k for k,v in enumerate(self.h)]
        self.n=n-len(self.h)
        self.uniform=int(uniform)
        self.mass=self.n*self.uniform
        self.tail=None

    def fine(self,w):
        assert len(w)==self.n+len(self.h)
        w=w.copy()
        w[self.h]=0
        assert len(w)*int(w.max(initial=0))<2**63
        self.tail=np.cumsum(w)
        self.mass=int(self.tail[-1])

    def pick(self,x):
        if self.tail is not None:
            return self.a+int(self.tail.searchsorted(x,side='right'))
        rank=x//self.uniform
        return self.a+rank+bisect.bisect_right(self.rank,rank)

    def cap(self,i):
        j=i-self.a
        if self.tail is None:return self.uniform
        return int(self.tail[j]-(self.tail[j-1] if j else 0))


def cp_test(k,t,p,den=CP):
    # Strict enough to upper-bound a per-head 1/80 event. 0**0=1.
    if not 0<p<=den or k*den>t*p:
        return False
    return (80*pow(t*p,k)*pow(t*(den-p),t-k)
            <=pow(den,t)*pow(k,k)*pow(t-k,t-k))


def cp_upper(k,t):
    lo,hi=0,CP
    if k==t:return F(1)
    while hi-lo>1:
        mid=(lo+hi)//2
        if cp_test(k,t,mid):
            hi=mid
        else:
            lo=mid
    assert cp_test(k,t,hi)
    return F(hi,CP)


def rnd_up(x):
    value=float(x)
    return math.nextafter(value,math.inf) if F(value)<x else value


def floor_root(d,e):
    f=F(float(d))*F(float(e))
    if f<=0:raise Unavailable("positive original retained energy missing")
    x=math.sqrt(float(f))
    while F(x)**2>f:
        x=math.nextafter(x,0.)
    return x


def ranked(keys,m,templates):
    # Independent phase ranking snapshots. Same full native-key read can
    # feed the two matmuls. No live target q or evaluation V enters here.
    ncore=min(m,max(4096,32*(1<<((m.bit_length()-1)//2))))
    decoded=native(keys[:m])
    records=[]
    for prior in templates:
        s=prior@decoded.T
        u=np.exp(s-s.max(1,keepdims=True))
        r=(u/u.sum(1,keepdims=True)).max(0)
        ix=np.argsort(-r,kind='stable')[:ncore]
        records.append(np.sort(ix).astype('<u4').tobytes())
    return records


def gate_data(h,vl,wl,wu,y):
    norm=h.iv.norm_bounds(vl)[0]
    floor=[];err=[]
    for v,l,u in zip(y.astype('f8'),wl,wu,strict=True):
        d=h.gate.pslo(l);e=h.gate.pslo(h.gate.positive_lo(l*h.gate.positive_lo(norm**2)))
        de=floor_root(d,e)
        ll,uu=h.gate.vector_sum(l,u,h.iv.down(vl-v),h.iv.up(vl-v))
        rr=float(h.iv.up(h.gate.box_norm(ll,uu)/de))
        floor.append(de);err.append(rr)
    return np.asarray(floor),np.asarray(err)


def solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials):
    from hull_hybrid import HullAccess,exact_pivot
    access=HullAccess(h,store,q,phase)
    keys=h.walker.KeyReads(q,k,m,n)
    vals=h.issuer.ValueStore(v[:n],m)
    vmax=struct.unpack('<d',store.norm)[0]
    cap_B=len(book)
    diagnostics={}
    try:
        if access.reason:raise Unavailable(access.reason)
        if len(book)%4 or m<128 or n<=m:raise Unavailable("invalid sealed core or suffix")
        core=np.frombuffer(book,dtype='<u4').astype('i8')
        if not len(core) or core[0]<0 or core[-1]>=m or not np.all(np.diff(core)>0):
            raise Unavailable("invalid external ranked core")
        keys.read(core)
        vc=vals.rows(core)
        piv,dots,pl,shift=exact_pivot(h.walker,access,keys)
        if not np.isfinite(vmax) or vmax<=0:raise Unavailable("no positive finite pool norm")
        retained=np.r_[core,np.arange(m,n)]
        wl,wu=h.walker.exact_weights(keys,retained,dots)
        vst=np.r_[vc,vals.tail]
        nom=np.exp(np.asarray([keys.nominal[i] for i in retained]).T-shift[:,None])
        base=nom@vst;den=nom.sum(1)
        core_word=(base/den[:,None]).astype('<f4')
        rg=random.Random(seed)
        level=(m.bit_length()-1)//2
        tau=1<<level
        # tau>=1, hence a true mark above 1/tau can never enter.
        low,gaps,gap_bits=xg.sparse_rows(m,level,rg)
        keys.read(low)
        hits=[[] for _ in q]
        bits=0
        for row in low:
            u=xg.Bits(rg)
            hit=xg.hit_mask(keys.dots[row],dots,0,u)
            bits+=u.size
            for hd in np.flatnonzero(hit):hits[hd].append(row)
        tmp=core_word.copy()
        switch=[]
        cs=set(core.tolist())
        for hd,ids0 in enumerate(hits):
            ids=[i for i in ids0 if i not in cs]
            if ids:
                tmp[hd]=((base[hd]+tau*vals.rows(ids).sum(0))/(den[hd]+tau*len(ids))).astype('<f4')
            # A fixed pre-audit rule protects the word against a single very
            # high-HT-multiplier outlier. Both words remain eligible for audit.
            if np.linalg.norm(tmp[hd]-core_word[hd])>.0025*math.sqrt(nom[hd]@(vst*vst).sum(1)/den[hd]):
                tmp[hd]=core_word[hd]
                switch.append(hd)
        y=tmp
        de,rr=gate_data(h,vst,wl,wu,y)
        if np.any(rr>=.05):raise Unavailable("retained word residual already exhausts tolerance")
        mult=h.iv.up(h.iv.up(vmax+h.iv.norm_bounds(y.astype('f8'))[1])/de)
        def code(scores):
            ww=h.p.wire.upper_weights(scores,pl)
            return units(h.iv.up(ww*mult[:,None]).max(0))
        rec=[]
        for start,width in access.roots:
            u=code(access.top((start,width))[:,None])[0]
            rec.append(Bin(start,width,core,u))
        total=sum(z.mass for z in rec)
        priority=sorted(zip(access.roots,rec,strict=True),key=lambda z:-z[1].mass)
        refined=0
        for (start,width),part in priority:
            if total<=target*(1<<Q):break
            caps=[]
            residual=access.top((start,width))
            for row in range(start,start+width,16):
                access.get((row,1))
                fg=np.minimum(access.blocks[row//16],access.top((row//128*128,128))[:,None])
                caps.append(np.minimum(fg,residual[:,None]))
            old=part.mass
            part.fine(code(np.concatenate(caps,axis=1)))
            assert part.mass<=old
            total+=part.mass-old
            refined+=1
        cumulative=[]
        for part in rec:cumulative.append((cumulative[-1] if cumulative else 0)+part.mass)
        assert total==cumulative[-1]
        draws=[]
        # Fresh independent randomness. The row law and the emitted word are
        # fully determined before these draws. The geometric bits are separate.
        audit=random.Random(seed+982451653)
        for _ in range(trials):
            if total==0:break
            d=audit.randrange(total)
            idx=bisect.bisect_right(cumulative,d)
            part=rec[idx]
            row=part.pick(d-(cumulative[idx-1] if idx else 0))
            assert row not in cs and part.cap(row)>0
            draws.append((row,part.cap(row)))
        counts=[0]*len(q)
        if draws:
            unique=np.unique([i for i,c in draws])
            keys.read(unique)
            _,uw=h.walker.exact_weights(keys,unique,dots)
            vv=vals.rows(unique)
            weights=[]
            for hd in range(len(q)):
                nrm=h.iv.distance_upper(vv,y[hd].astype('f8'))
                normalized=h.iv.up(h.iv.up(uw[hd]*nrm)/de[hd])
                weights.append(normalized)
            weights=np.stack(weights)
            by={int(i):weights[:,j] for j,i in enumerate(unique)}
            for i,lim in draws:
                u=audit.getrandbits(40)
                for hd,x in enumerate(by[i]):
                    # cond. chance >= w_i*distance / (floorZE * lim/2^Q).
                    threshold=min(BERN,math.ceil(F(float(x))*(1<<Q)*BERN/lim))
                    counts[hd]+=u<threshold
        ub=[F(float(r))+(F(total,1<<Q)*cp_upper(c,trials) if total else 0) for r,c in zip(rr,counts,strict=True)]
        diagnostics=dict(pivot=piv,tau=tau,bernoulli_proposals=len(low),geometric_calls=gaps,
                         gap_bits=gap_bits,conditional_mark_bits=bits,actual_hit_counts=[len(z) for z in hits],
                         hit_sha256=[hashlib.sha256(np.array(z,dtype='<u8').tobytes()).hexdigest() for z in hits],
                         switch_to_core=switch,trials=trials,audit_unique=len(set(i for i,c in draws)),
                         audit_row_sha256=hashlib.sha256(np.array([i for i,c in draws],dtype='<u8').tobytes()).hexdigest(),
                         counts=counts,retained_word_bound=rr.tolist(),
                         audit_bound=[rnd_up(t) for t in ub],cap_total=float(F(total,1<<Q)),
                         refined_for_audit=refined,frontier=len(rec),unopened_frontiers=access.unseen_frontier(),
                         fine_rows=16*len(access.blocks),core=len(core))
        if max(ub)>F(1,20):raise Unavailable("fresh residual audit insufficient")
        ratio=diagnostics['audit_bound'];reason=None
    except (Unavailable,h.ph.ReaderDomainError) as err:
        y,ratio=h.completion.dense_words(q,native(k[:n]),native(v[:n]),h.iv,h.gate)
        reason=str(err)
    k_before=sum(access.price().values())+cap_B+len(keys.dots)*256
    v_before=(len(vals.stored)+n-m)*256
    extra=n*256 if reason else 0
    return y,dict(**diagnostics,paid_K_B=k_before+extra,paid_V_B=v_before+extra,norm_B=128,
                  sparse_K_B=k_before,sparse_V_B=v_before,raw_K_rows=len(keys.dots),
                  raw_V_rows=len(vals.stored)+n-m,paid_metadata=access.price(),rank_list_B=cap_B,
                  fallback=reason,fallback_K_B=extra,fallback_V_B=extra,
                  actual_word_sha256=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest(),
                  output_bound=[float(a) for a in ratio])


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for z in ('repo','raw','cfg','hull','growth','out'):ap.add_argument(z,type=Path)
    ap.add_argument('--lengths',nargs='+',type=int,default=[16384,32768,65536])
    ap.add_argument('--target',type=float,default=2.)
    ap.add_argument('--trials-multiple',type=int,default=32)
    a=ap.parse_args()
    assert __debug__
    sys.path[:0]=[str(a.hull),str(a.growth)]
    import paired_hull as h,exact_growth as xg
    pack=h.configure(a.repo,a.cfg)
    h.cells.CAL=h.ph.CAL=tuple(t for t in h.ph.CAL if t.startswith('ruler-'))
    ledger=json.loads((pack/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    cfg=json.loads(a.cfg.read_text())
    freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    train=[]
    for name in h.ph.CAL:
        with np.load(a.raw/name/'layer_17.npz',allow_pickle=False) as f:train.append((native(f['q'][:,:4]),f['query_positions']))
    results=[]
    for case in ledger['cases']:
        nominal=case['nominal']
        if nominal not in a.lengths:continue
        path=a.raw/f'pg19-{nominal}'/'layer_17.npz'
        assert sha(path)==case['archive_sha256'] and sha(a.cfg)==json.loads(path.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
        phases=(nominal-448,nominal-65)
        h.cells.PHASES['target']=phases
        geom=h.learn(a.raw,phases,h.ph.CAL)
        fb,fw=h.ph.train(a.raw,'external-target',256)
        writer=h.Writer(geom,h.ph.Records(fb,fw),phases)
        templates=[np.concatenate([rotate(t,(ph-p)[:,None,None],freq) for t,p in train]).mean(0)/math.sqrt(128) for ph in phases]
        with np.load(path,allow_pickle=False) as f:
            k=f['k'][:,0];v=f['v'][:,0];q=native(f['q'][[0,383],:4]);pos=f['query_positions'][[0,383]]
        run=dict(nominal=nominal,archive_sha256=sha(path),rows=[],publication=[])
        results.append(run)
        for ix,r in enumerate(case['rows']):
            m,n,off=r['pool'],r['visible'],r['offset']
            assert int(pos[ix])+1==n
            for seal in (z['pool'] for z in case['publication']):
                if writer.raw_m<seal<=m:
                    writer.write(k,seal,v)
                    lists=ranked(k,seal,templates)
                    run['publication'].append(dict(pool=seal,rank_if_unfused_K_B=seal*256,rank_list_write_B=sum(map(len,lists)),
                                                   rank_template_B=2*4*128*8,rank_float_working_bytes_per_phase=4*seal*8,
                                                   geometry=writer.history[-1]))
            tt= a.trials_multiple*(1<<((m.bit_length()-1)//2))
            y,receipt=solve(h,xg,writer,lists[ix],ix,q[ix],k,v,m,n,3245863+nominal+off,a.target,tt)
            # A separate, uncharged dense observer measures actual emitted FP32 words.
            actual=q[ix]@native(k[:n]).T/math.sqrt(128)
            truth=np.exp(actual-actual.max(1,keepdims=True));vn=native(v[:n]);z=truth.sum(1)
            mu=truth@vn/z[:,None];R=np.sqrt(truth@(vn*vn).sum(1)/z)
            obs=np.linalg.norm(y-mu,axis=1)/R
            run['rows'].append(dict(offset=off,pool=m,visible=n,actual_RMS=obs.tolist(),
                                    matched_split_K_B=r['split']['query_K_B'],matched_split_V_B=r['common']['V_B'],**receipt))
            print(nominal,off,receipt['fallback'],receipt.get('cap_total'),receipt.get('counts'),receipt.get('audit_bound'),
                  receipt.get('unopened_frontiers'),receipt.get('fine_rows'),receipt['paid_K_B'],receipt['paid_V_B'],flush=True)
            a.out.write_text(json.dumps(dict(results=results,target=a.target,trials_multiple=a.trials_multiple,
                                            source_sha256=sha(Path(__file__)),config_sha256=sha(a.cfg)),allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
