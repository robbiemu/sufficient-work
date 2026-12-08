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

BERN=1<<40
CP=1<<20


class Unavailable(Exception):
    pass


def units(x,scale):
    if not np.isfinite(x).all():
        raise Unavailable("proposal weight outside packed integer lattice")
    if scale<=50 and x.max(initial=0)*2**scale<2**62:
        return np.ceil(np.ldexp(x,scale)).astype('i8')
    return np.asarray([math.ceil(F(float(v))*(1<<scale)) for v in x],dtype=object)


class CountedBits(random.Random):
    def __init__(self,seed):
        super().__init__(seed)
        self.bits=self.calls=0

    def getrandbits(self,k):
        self.bits+=k
        self.calls+=1
        return super().getrandbits(k)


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
        wide=w.dtype==object or len(w)*int(w.max(initial=0))>=2**63
        self.tail=np.cumsum(w,dtype=object if wide else 'i8')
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


def bet_reject(observed,code):
    # Directed lower product. Its exponent is an integer and each nonzero
    # mantissa keeps at most 70 bits (round down), including after losses.
    step=code*(BERN//CP)
    mantissa,exponent=1,0
    for x in observed:
        mantissa*=BERN+step-x
        if mantissa==0:return False
        exponent-=40
        shift=max(0,mantissa.bit_length()-70)
        mantissa>>=shift
        exponent+=shift
        if exponent>=0 or -exponent<=mantissa.bit_length():
            if exponent>=0 and (mantissa<<exponent)>=80:return True
            if exponent<0 and mantissa>=80<<(-exponent):return True
    return False


def upper_confidence(observed):
    lo,hi=0,CP
    if not bet_reject(observed,hi):return F(1)
    while hi-lo>1:
        mid=(lo+hi)//2
        if bet_reject(observed,mid):
            hi=mid
        else:
            lo=mid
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


def gate_data(h,vl,wl,wu,y,lower_d,lower_e):
    norm=h.iv.norm_bounds(vl)[0]
    floor=[];err=[]
    for v,l,u,d0,e0 in zip(y.astype('f8'),wl,wu,lower_d,lower_e,strict=True):
        d=max(d0,h.gate.pslo(l));e=max(e0,h.gate.pslo(h.gate.positive_lo(l*h.gate.positive_lo(norm**2))))
        de=floor_root(d,e)
        ll,uu=h.gate.vector_sum(l,u,h.iv.down(vl-v),h.iv.up(vl-v))
        rr=float(h.iv.up(h.gate.box_norm(ll,uu)/de))
        floor.append(de);err.append(rr)
    return np.asarray(floor),np.asarray(err)


def update_floor(h,old,k,v,previous,m):
    old_k,old_v=struct.unpack_from('<dd',old) if old else (0.,float('inf'))
    kn=float(h.iv.norm_bounds(native(k[previous:m]))[1].max())
    vn=float(h.iv.norm_bounds(native(v[previous:m]))[0].min())
    return struct.pack('<dd',max(kn,old_k),min(vn,old_v)).ljust(128,b'\0')


def global_floors(h,q,dots,floor_record,m):
    kmax,vmin=struct.unpack_from('<dd',floor_record)
    if not (0<=kmax<math.inf and 0<=vmin<math.inf):raise Unavailable("invalid positive-energy header")
    qmax=h.iv.norm_bounds(q)[1]
    slo,shi=h.iv._inverse_sqrt_bounds(q.shape[1])
    pp=h.iv.up(np.ldexp(h.iv.up(np.asarray(dots,dtype='f8')),-266))
    ptop=h.iv.up(pp*np.where(pp>=0,shi,slo))
    width=h.iv.up(h.iv.up(qmax*kmax)*shi)
    arg=h.iv.down(-width-ptop)
    ell=h.iv.exp_bounds(arg,arg)[0]
    # A correctly rounded n-to-float conversion can fall on either side.
    d=h.gate.positive_lo(ell*h.gate.positive_lo(float(m)))
    e=h.gate.positive_lo(d*h.gate.positive_lo(vmin*vmin))
    return d,e


def coarse_origin(h, access, keys):
    # Convert a paid upper score into exact integer dot units. The sign
    # determines which square-root endpoint makes an upper product.
    cap = np.maximum.reduce([access.top(node) for node in access.roots])
    if not np.isfinite(cap).all():
        raise Unavailable("finite coarse origin unavailable")
    width = keys.q.shape[1]
    bits = 80
    root_floor = math.isqrt(width << (2*bits))
    low = F(root_floor,1<<bits)
    high = F(root_floor+1,1<<bits)
    shifts = np.array([
        max(max(int(r[head]) for r in keys.dots.values()),
            math.ceil(F(float(bound))*(high if bound>=0. else low)*(1<<266)))
        for head,bound in enumerate(cap)
    ],dtype=object)
    z = np.ldexp(shifts.astype(float),-266)
    il,ih = h.iv._inverse_sqrt_bounds(width)
    zlo = h.iv.down(z)
    lower = h.iv.down(zlo*np.where(zlo>=0,il,ih))
    return shifts,lower,z/math.sqrt(width)


def solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials,floor_record):
    from hull_hybrid import HullAccess
    access=HullAccess(h,store,q,phase)
    keys=h.walker.KeyReads(q,k,m,n)
    vals=h.issuer.ValueStore(v[:n],m)
    vmax=struct.unpack('<d',store.norm)[0]
    cap_B=len(book)
    Q=max(40,2*m.bit_length())
    diagnostics={}
    try:
        if access.reason:raise Unavailable(access.reason)
        if len(book)%4 or m<128 or n<=m:raise Unavailable("invalid sealed core or suffix")
        core=np.frombuffer(book,dtype='<u4').astype('i8')
        if not len(core) or core[0]<0 or core[-1]>=m or not np.all(np.diff(core)>0):
            raise Unavailable("invalid external ranked core")
        keys.read(core)
        vc=vals.rows(core)
        dots,pl,shift=coarse_origin(h,access,keys)
        diagnostics.update(coarse_origin_logit=shift.tolist(),coarse_origin_fine_rows=16*len(access.blocks))
        if not np.isfinite(vmax) or vmax<=0:raise Unavailable("no positive finite pool norm")
        retained=np.r_[core,np.arange(m,n)]
        wl,wu=h.walker.exact_weights(keys,retained,dots)
        vst=np.r_[vc,vals.tail]
        nom=np.exp(np.asarray([keys.nominal[i] for i in retained]).T-shift[:,None])
        base=nom@vst;den=nom.sum(1)
        if not (np.isfinite(den).all() and np.all(den>0.)):
            raise Unavailable('positive finite retained mass unavailable')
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
        dglob,eglob=global_floors(h,q,dots,floor_record,m)
        de,rr=gate_data(h,vst,wl,wu,y,dglob,eglob)
        if np.any(rr>=.05):raise Unavailable("retained word residual already exhausts tolerance")
        mult=h.iv.up(h.iv.up(vmax+h.iv.norm_bounds(y.astype('f8'))[1])/de)
        def code(scores):
            ww=h.p.wire.upper_weights(scores,pl)
            return units(h.iv.up(ww*mult[:,None]).max(0),Q)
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
        draws=[];observed=[[] for _ in q]
        # Fresh independent randomness. Proposal, core and actual emitted
        # word have been fixed before any audit draw or audit value read.
        audit=CountedBits(seed+982451653)
        stages=[]
        stop_tests=[]
        for nt in (trials//4,trials,4*trials):
            batch=[]
            for _ in range(nt-len(draws)):
                if total==0:break
                d=audit.randrange(total)
                idx=bisect.bisect_right(cumulative,d)
                part=rec[idx]
                row=part.pick(d-(cumulative[idx-1] if idx else 0))
                assert row not in cs and part.cap(row)>0
                batch.append((row,part.cap(row)))
            if batch:
                unique=np.unique([i for i,c in batch])
                keys.read(unique)
                _,uw=h.walker.exact_weights(keys,unique,dots)
                vv=vals.rows(unique)
                weights=[]
                for hd in range(len(q)):
                    nrm=h.iv.distance_upper(vv,y[hd].astype('f8'))
                    normalized=h.iv.up(h.iv.up(uw[hd]*nrm)/de[hd])
                    weights.append(normalized)
                by={int(i):x for i,x in zip(unique,np.stack(weights).T,strict=True)}
                for i,lim in batch:
                    for hd,x in enumerate(by[i]):
                        ceiling=min(BERN,math.ceil(F(float(x))*(1<<Q)*BERN/lim))
                        observed[hd].append(ceiling)
            draws.extend(batch)
            ub=[F(float(r))+(F(total,1<<Q)*upper_confidence(obs) if total else 0) for r,obs in zip(rr,observed,strict=True)]
            stages.append(len(draws))
            stop_tests.append([rnd_up(t) for t in ub])
            if max(ub)<=F(1,20):break
        diagnostics.update(tau=tau,bernoulli_proposals=len(low),geometric_calls=gaps,
                         gap_bits=gap_bits,conditional_mark_bits=bits,actual_hit_counts=[len(z) for z in hits],
                         hit_sha256=[hashlib.sha256(np.array(z,dtype='<u8').tobytes()).hexdigest() for z in hits],
                         switch_to_core=switch,trials=trials,audit_stages=stages,audit_stage_bounds=stop_tests,audit_unique=len(set(i for i,c in draws)),
                         audit_random_bits=audit.bits,audit_bit_calls=audit.calls,
                         reported_global_Z_lower=dglob.tolist(),reported_global_E_lower=eglob.tolist(),used_sqrt_ZE_lower=de.tolist(),
                         audit_row_sha256=hashlib.sha256(np.array([i for i,c in draws],dtype='<u8').tobytes()).hexdigest(),
                         normalized_sample_sums=[sum(xs)/BERN for xs in observed],retained_word_bound=rr.tolist(),
                         audit_bound=[rnd_up(t) for t in ub],cap_total=float(F(total,1<<Q)),
                         refined_for_audit=refined,frontier=len(rec),unopened_frontiers=access.unseen_frontier(),
                         fine_rows=16*len(access.blocks),core=len(core))
        if max(ub)>F(1,20):raise Unavailable("fresh residual audit insufficient")
        ratio=diagnostics['audit_bound'];reason=None
    except (Unavailable,h.ph.ReaderDomainError) as err:
        y,ratio=h.completion.dense_words(q,native(k[:n]),native(v[:n]),h.iv,h.gate)
        reason=str(err)
    k_before=sum(access.price().values())+cap_B+len(floor_record)+len(keys.dots)*256
    v_before=(len(vals.stored)+n-m)*256
    extra=n*256 if reason else 0
    return y,dict(**diagnostics,paid_K_B=k_before+extra,paid_V_B=v_before+extra,norm_B=128,
                  sparse_K_B=k_before,sparse_V_B=v_before,raw_K_rows=len(keys.dots),
                  raw_V_rows=len(vals.stored)+n-m,paid_metadata=access.price(),rank_list_B=cap_B,global_floor_header_B=len(floor_record),
                  fallback=reason,fallback_K_B=extra,fallback_V_B=extra,
                  actual_word_sha256=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest(),
                  output_bound=[float(a) for a in ratio])


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for z in ('repo','raw','cfg','hull','growth','out'):ap.add_argument(z,type=Path)
    ap.add_argument('--lengths',nargs='+',type=int,default=[16384,32768,65536])
    ap.add_argument('--target',type=float,default=8.)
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
        floor_record=b''
        results.append(run)
        for ix,r in enumerate(case['rows']):
            m,n,off=r['pool'],r['visible'],r['offset']
            assert int(pos[ix])+1==n
            for seal in (z['pool'] for z in case['publication']):
                if writer.raw_m<seal<=m:
                    previous=writer.raw_m
                    floor_record=update_floor(h,floor_record,k,v,previous,seal)
                    writer.write(k,seal,v)
                    lists=ranked(k,seal,templates)
                    run['publication'].append(dict(pool=seal,rank_if_unfused_K_B=seal*256,rank_list_write_B=sum(map(len,lists)),
                                                   rank_template_B=2*4*128*8,rank_float_working_bytes_one_score_array=4*seal*8,
                                                   range_header_write_B=128,range_unfused_K_B=(seal-previous)*256,range_unfused_V_B=(seal-previous)*256,
                                                   geometry=writer.history[-1]))
            tt= a.trials_multiple*(1<<((m.bit_length()-1)//2))
            y,receipt=solve(h,xg,writer,lists[ix],ix,q[ix],k,v,m,n,3245863+nominal+off,a.target,tt,floor_record)
            # A separate, uncharged dense observer measures actual emitted FP32 words.
            actual=q[ix]@native(k[:n]).T/math.sqrt(128)
            truth=np.exp(actual-actual.max(1,keepdims=True));vn=native(v[:n]);z=truth.sum(1)
            mu=truth@vn/z[:,None];R=np.sqrt(truth@(vn*vn).sum(1)/z)
            obs=np.linalg.norm(y-mu,axis=1)/R
            if 'coarse_origin_logit' in receipt:
                receipt['coarse_origin_slack']=(np.asarray(receipt['coarse_origin_logit'])-actual.max(1)).tolist()
            assert np.all(obs<=receipt['output_bound'])
            run['rows'].append(dict(offset=off,pool=m,visible=n,actual_RMS=obs.tolist(),
                                    matched_split_K_B=r['split']['query_K_B'],matched_split_V_B=r['common']['V_B'],**receipt))
            print(nominal,off,receipt['fallback'],receipt.get('cap_total'),receipt.get('audit_stages'),receipt.get('audit_bound'),
                  receipt.get('unopened_frontiers'),receipt.get('fine_rows'),receipt['paid_K_B'],receipt['paid_V_B'],flush=True)
            a.out.write_text(json.dumps(dict(results=results,target=a.target,trials_multiple=a.trials_multiple,
                                            source_sha256=sha(Path(__file__)),config_sha256=sha(a.cfg)),allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
