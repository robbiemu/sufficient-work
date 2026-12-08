#!/usr/bin/env python3
"""Paid polar-score postings for certified exhaustive small-mark and cap discovery."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys
import numpy as np
from continuum import CONFIG, ROOT, RAW, decode, digest, load, rotate
from threshold_floor import APPROX_ROOM, COMPARATORS, K_SHIFT, Q_SHIFT, dot_budget, phase_mean_bases, roots, thresholds

PILOT = ROOT/'artifacts/kv-cache-reuse/rolling-pilots'
sys.path[:0] = [str(PILOT/'projected-bounds/screen'),str(PILOT/'projected-bounds/probabilistic')]
import progressive_rows as p
import kv_cert_intervals as iv
import addressed_audit as audit
from audit_mass import load as load_file, cp_hi

D, H, ROW, LINE = 128,4,256,128
B_SHIFT, CTR_SHIFT, A_SHIFT, ALPHA_SHIFT, POST_SHIFT = 9,6,12,18,7
W_SHIFT=Q_SHIFT-B_SHIFT
POST_UNIT=1<<(Q_SHIFT+K_SHIFT-ALPHA_SHIFT-POST_SHIFT)
CTR_UNIT=1<<(K_SHIFT+B_SHIFT-CTR_SHIFT)
RADII=np.array([2,3,4,6,8,12,16,32],dtype='<i2')
A_COUNT=8
PHASES=(65088,65471)
DTYPE=np.dtype([('z','<i2'),('id','<u2')])
BANK_HEADER=LINE
MAX_ID=65536

def signed_solve(basis,q):
    at=np.ldexp(basis.astype('f8').T,-B_SHIFT)
    return np.rint(np.ldexp(np.linalg.solve(at,q.T).T,W_SHIFT)).astype('i8')

def norm_upper(x):
    return iv.norm_bounds(x)[1]

def fit(canon,freq,cold_k,phase):
    # The phase schedule is public. The only native training inputs are sealed
    # keys; all query directions are from the five independent archives.
    x=cold_k-cold_k.mean(0)
    cov=x.T@x/len(x)
    frames=np.asarray(phase_mean_bases(canon,freq,phase,cov),dtype='<i2')
    samples=rotate(canon[-384:][np.linspace(0,383,A_COUNT,dtype=int)],np.asarray(phase),freq)
    centers=np.empty((H,D),dtype='<i2')
    anchors=np.empty((H,A_COUNT,D),dtype='<i2')
    for h,b in enumerate(frames):
        map_center=np.ldexp(cold_k.mean(0)@b.T,-B_SHIFT)
        centers[h]=np.rint(np.ldexp(map_center,CTR_SHIFT)).astype('<i2')
        at=np.ldexp(b.astype('f8').T,-B_SHIFT)
        q_hat=np.linalg.solve(at,samples[:,h].T).T
        aq=np.ldexp(q_hat/np.linalg.norm(q_hat,axis=1)[:,None],A_SHIFT)
        assert np.isfinite(aq).all() and np.abs(aq).max()<2**15
        anchors[h]=np.rint(aq).astype('<i2')
    return frames,centers,anchors

class Publication:
    def __init__(self,bank):
        self.basis,self.center,self.anchors=bank
        self.pool=0
        self.runs={}
        self.rails=None
        self.history=[]
        self.dir_body=(self.basis.tobytes()+self.center.tobytes()+
                       self.anchors.tobytes()+RADII.tobytes())
        self.dir_B=p.ceil_line(len(self.dir_body))+BANK_HEADER
        self.stream_count=H*A_COUNT*len(RADII)
        self.run_header_B=LINE
        self.rail_B=4*LINE
        self.manifest=b''
        self.wide_lim=np.iinfo(np.int64).max

    def encode(self, k, start):
        n=len(k)
        assert start+n<=MAX_ID and n%p.PAGE==0
        ids=np.arange(start,start+n,dtype='<u2')
        record=np.empty((H,A_COUNT,len(RADII),n),dtype=DTYPE)
        for h in range(H):
            basis=self.basis[h].astype('i8')
            center=self.center[h].astype('i8')
            assert dot_budget(basis,k)<2**53
            zx=(k.astype('f8')@basis.T.astype('f8')).astype('i8')
            xc=zx-center*CTR_UNIT
            assert np.abs(xc).max()<2**53
            norm=norm_upper(np.ldexp(xc.astype('f8'),-(K_SHIFT+B_SHIFT)))
            a=self.anchors[h].astype('i8')
            assert dot_budget(a,xc)<2**53
            exact=np.ldexp(a.astype('f8')@xc.T.astype('f8'),-(K_SHIFT+B_SHIFT+A_SHIFT))
            for j,z in enumerate(exact):
                for g,r in enumerate(RADII):
                    zup=iv.up(z+iv.up(np.ldexp(float(r),-4)*norm))
                    code=np.ceil(np.ldexp(zup,POST_SHIFT))
                    assert code.min()>=-2**15 and code.max()<2**15
                    perm=np.argsort(-code,kind='stable')
                    record[h,j,g]['id']=ids[perm]
                    record[h,j,g]['z']=code[perm].astype('<i2')
        return record.reshape(self.stream_count,n)

    def advance(self,raw):
        assert len(raw)>0 and len(raw)%128==0
        decoded=decode(raw)
        k=np.ldexp(decoded,K_SHIFT).astype('i8')
        assert np.array_equal(k,np.ldexp(decoded,K_SHIFT))
        rails=np.stack((decoded.min(0),decoded.max(0)))
        if self.rails is None:
            self.rails=rails
            ranges=list(roots(len(k)))
        else:
            assert len(k)==p.PAGE
            self.rails=np.stack((np.minimum(self.rails[0],rails[0]),np.maximum(self.rails[1],rails[1])))
            ranges=[slice(0,len(k))]
        writes=old_reads=header_writes=header_reads=merges=0
        for s in ranges:
            start=self.pool+s.start
            pub=self.encode(k[s],start)
            assert pub.nbytes%LINE==0
            writes+=pub.nbytes
            header_writes+=self.run_header_B
            if self.pool:
                # Binary carry merge, stable at equal binned score: older
                # stream (and thus smaller ID) appears first in the merge.
                while self.runs and self.runs[next(reversed(self.runs))].shape[1]==pub.shape[1]:
                    old_start,old=self.runs.popitem()
                    assert old_start+old.shape[1]==start
                    old_reads+=old.nbytes+pub.nbytes
                    header_reads+=2*self.run_header_B
                    x=np.concatenate((old,pub),axis=1)
                    perm=np.argsort(-x['z'].astype('i4'),axis=1,kind='stable')
                    pub=np.take_along_axis(x,perm,axis=1)
                    writes+=pub.nbytes
                    header_writes+=self.run_header_B
                    merges+=1
                    start=old_start
            self.runs[start]=pub
        mh=np.asarray([(start,a.shape[1]) for start,a in self.runs.items()],dtype='<u4').tobytes()
        self.manifest=mh+bytes(p.ceil_line(len(mh))-len(mh)+LINE)
        # A run descriptor records its range and line-referenced stream base.
        self.headers={start:np.asarray([start, a.shape[1]],dtype='<u4').tobytes()+bytes(LINE-8)
                      for start,a in self.runs.items()}
        rr=self.rails.astype('f4').view('u4')
        self.raw_rails=(rr>>16).astype('<u2').tobytes()
        assert len(self.raw_rails)==self.rail_B
        self.pool+=len(k)
        assert sum(a.shape[1] for a in self.runs.values())==self.pool
        assert list(self.runs)==[s.start for s in roots(self.pool)]
        bwrite=self.dir_B if len(self.history)==0 else 0
        res=dict(pool=self.pool,append_rows=len(k),new_posts_B=writes,old_post_reads_B=old_reads,
                 directory_write_B=len(self.manifest)+bwrite+self.rail_B+header_writes,
                 prior_root_header_read_B=(header_reads+(0 if not self.history else self.history[-1]['manifest_B']+self.rail_B)),
                 manifest_B=len(self.manifest),carries=merges,raw_K_write_B=len(k)*ROW,
                 additional_raw_K_read_if_unfused_B=len(k)*ROW,
                 resident_posts_B=sum(a.nbytes for a in self.runs.values()),
                 resident_directory_B=self.dir_B+len(self.manifest)+self.rail_B+len(self.runs)*self.run_header_B)
        self.history.append(res)

class Reader:
    def __init__(self,pub,q,count):
        self.pub=pub
        self.count=count
        self.access=defaultdict(set)
        self.peek_lines=set()
        bank=np.frombuffer(pub.dir_body,dtype='<i2')
        self.rr=np.ldexp(decode(np.frombuffer(pub.raw_rails,dtype='<u2').reshape(2,D)),K_SHIFT).astype('i8')
        self.root_index=np.frombuffer(pub.manifest,dtype='<u4',count=2*len(pub.runs)).reshape(-1,2)
        self.ranges=[tuple(map(int,x)) for x in self.root_index]
        for start,size in self.ranges:
            assert np.frombuffer(pub.headers[start],dtype='<u4',count=2).tolist()==[start,size]
        self.directory_B=pub.dir_B+pub.rail_B+len(pub.manifest)+len(self.ranges)*pub.run_header_B
        self.plans=[]
        cut_bases=[0,H*D*D,H*D*(D+1),H*D*(D+1+A_COUNT)]
        basis=bank[cut_bases[0]:cut_bases[1]].reshape(H,D,D).astype('i8')
        ctr=bank[cut_bases[1]:cut_bases[2]].reshape(H,D).astype('i8')
        anchors=bank[cut_bases[2]:cut_bases[3]].reshape(H,A_COUNT,D).astype('i8')
        radii=bank[cut_bases[3]:]
        qint=np.ldexp(q,Q_SHIFT).astype('i8')
        assert np.array_equal(np.ldexp(q,Q_SHIFT),qint)
        for h in range(H):
            w=signed_solve(basis[h],q[h:h+1])[0]
            assert dot_budget(w[None],basis[h].T)<2**61
            residual=qint[h]-w@basis[h]
            assert dot_budget(residual[None],self.rr)<2**61
            error=np.maximum(residual,0)@self.rr[1]+np.minimum(residual,0)@self.rr[0]
            base=(int(w@ctr[h])*CTR_UNIT)+int(error)
            a=anchors[h]
            v=np.ldexp(w.astype('f8'),-W_SHIFT)
            ad=np.ldexp(a.astype('f8'),-A_SHIFT)
            alphas=np.rint(np.ldexp(np.maximum(0.,ad@v)/np.einsum('ij,ij->i',ad,ad),ALPHA_SHIFT)).astype('i8')
            requested=[]
            for j,aa in enumerate(alphas):
                if aa <= 0:
                    continue
                # No floating norm is used to admit a cone. Scale both
                # sides up before squaring with arbitrary-size integers.
                ws=Q_SHIFT-B_SHIFT
                f=A_SHIFT+ALPHA_SHIFT
                diff=((int(x)<<(f-ws))-int(aa)*int(y) for x,y in zip(w,a[j],strict=True))
                square=sum(d*d for d in diff)
                radii_ok=[g for g,r in enumerate(radii) if square*256<=(int(aa)*int(r)*(1<<A_SHIFT))**2]
                if radii_ok:
                    i=radii_ok[0]
                    rank=(F(square,int(aa)**2),i,int(j))
                    which=(h*A_COUNT+j)*len(RADII)+i
                    requested.append((rank,which,int(aa),base))
            required=sorted(requested)[:count]
            self.plans.append([(int(j),a,b) for _,j,a,b in required])

    def prefix(self,start,size,j,alpha,base,cut):
        a=self.pub.runs[start][j]
        def survives(code):
            return base+POST_UNIT*alpha*int(code)>=cut
        lo,hi=0,size
        while lo<hi:
            mid=(lo+hi)//2
            line=mid*DTYPE.itemsize//LINE
            self.access[start,j].add(line)
            self.peek_lines.add((start,j,line))
            if survives(a['z'][mid]):
                lo=mid+1
            else:
                hi=mid
        self.access[start,j].update(range((lo*DTYPE.itemsize+LINE-1)//LINE))
        return a['id'][:lo].astype('i8')

    def search(self,h,cut):
        # Same head and same score cut for all tests. If the head's true
        # score reaches the cut, every selected outward scalar cap does too.
        plans=self.plans[h]
        groups=[]
        for start,size in self.ranges:
            if not plans:
                groups.append(np.arange(start,start+size,dtype='i8'))
                continue
            ids=self.prefix(start,size,*plans[0],int(cut))
            for plan in plans[1:]:
                if len(ids):
                    ids=np.intersect1d(ids,self.prefix(start,size,*plan,int(cut)),assume_unique=True)
            groups.append(ids)
        return np.concatenate(groups) if groups else np.empty(0,dtype='i8')

    def bills(self):
        return dict(directory_B=self.directory_B,posting_read_B=LINE*sum(map(len,self.access.values())),
                    seek_and_tip_lines=len(self.peek_lines),
                    distinct_posting_stream_runs=len(self.access),
                    stream_plans_by_head=[[(s,a,b) for s,a,b in x] for x in self.plans])

class Keys:
    def __init__(self,q,raw,m,reader):
        self.dot,self.nominal={},{}
        self.q,self.words=q,raw
        self.tail=np.arange(m,len(raw),dtype='i8')
        self.qi=np.ldexp(q,Q_SHIFT).astype('i8')
        tail=np.ldexp(decode(raw[m:]),K_SHIFT).astype('i8')
        assert dot_budget(self.qi,np.r_[reader.rr,tail])<2**62
        self.read(np.r_[0,self.tail])
        extra=[]
        self.incumbent=np.asarray([max(self.dot,key=lambda r:(self.dot[r][h],-r)) for h in range(H)])
        for h in range(H):
            # Include potential ties; exact paid comparison chooses smallest ID.
            extra.append(reader.search(h,self.dot[self.incumbent[h]][h]))
        self.read(np.unique(np.concatenate(extra)))
        self.pivot_ids=np.asarray([max(self.dot,key=lambda r:(self.dot[r][h],-r)) for h in range(H)])
        self.piv=np.asarray([self.dot[r][h] for h,r in enumerate(self.pivot_ids)])
        self.shift=np.asarray([self.nominal[r][h] for h,r in enumerate(self.pivot_ids)])
        self.pivot_paid=set(self.dot)

    def read(self,ids):
        new=np.array([int(i) for i in ids if int(i) not in self.dot],dtype='i8')
        if len(new):
            k=decode(self.words[new])
            ki=np.ldexp(k,K_SHIFT).astype('i8')
            assert np.array_equal(ki,np.ldexp(k,K_SHIFT))
            self.dot.update(zip(new,(self.qi@ki.T).T,strict=True))
            self.nominal.update(zip(new,(self.q@k.T/math.sqrt(D)).T,strict=True))

    def weights(self, ids):
        exact=np.asarray([self.dot[i] for i in ids],dtype='i8').reshape(-1,H).T
        rel=exact-self.piv[:,None]
        assert not np.any(rel>0)
        fdelta=np.ldexp(rel.astype('f8'),-(Q_SHIFT+K_SHIFT))
        sl,sh=iv._inverse_sqrt_bounds(D)
        a=np.where(fdelta==0.,0.,iv.down(iv.down(fdelta)*sh))
        b=np.where(fdelta==0.,0.,np.minimum(0.,iv.up(iv.up(fdelta)*sl)))
        wl, wu = iv.exp_bounds(a,b)
        return wl,np.minimum(1.,wu)

class Marks:
    def __init__(self,m,seed,issuer,t):
        self.oracle=issuer.TapeOracle(m,seed)
        self.mark=lambda u:issuer.mark(self.oracle,u)
        self.roots=self.oracle.partition
        self.exposed={}
        self.small=[]
        stack=list(self.roots)
        while stack:
            node=stack.pop()
            u=self.mark(node)
            if iv.down(u)>t:
                continue
            if node[1]==1:
                self.small.append(node[0])
                self.exposed[node[0]]=u
            else:
                stack.extend(self.oracle.children(node))

    def request(self,ids):
        # Walk the original addressed chronological tape, not the posting rank.
        pending=[(u,0,len(ids)) for u in self.roots]
        while pending:
            node,a,b=pending.pop()
            start,size=node
            l,r=np.searchsorted(ids[a:b],(start,start+size))+a
            if l==r:
                continue
            if size==1:
                self.exposed[start]=self.mark(node)
            else:
                pending.extend((child,int(l),int(r)) for child in self.oracle.children(node))
        return np.asarray([self.exposed[i] for i in ids])

def exact_issuer(pub,q,k,v,m,n,vmax,seed,issuer,gate,t=2**-4):
    rr=Reader(pub,q,2)
    keys=Keys(q,k,m,rr)
    pivot_lines=rr.bills()
    marks=Marks(m,seed,issuer,t)
    vals=issuer.ValueStore(v,m)
    lowmarks=np.sort(marks.small)
    tail=keys.weights(keys.tail)
    vals_nominal=np.exp(np.asarray([keys.nominal[i] for i in keys.tail]).T-keys.shift[:,None])
    ticks=vals_nominal.sum(1),vals_nominal@vals.tail
    lo,hi=issuer.glo,issuer.ghi
    armed=set(range(H))
    stops=[None]*H
    upper_RMS=[None]*H
    words=np.empty((H,D),dtype='<f4')
    path=[]
    anchor=[None]*H
    bought=set()
    data=np.empty((6,H,0))
    ids=np.empty(0,dtype='i8')
    high_last=np.zeros(H,dtype='i8')
    terms={j:-math.log2(t)+j/4 for j in range(p.END)}
    cut=thresholds(0,keys.piv,terms)
    for j in range(p.END):
        located=[rr.search(h,cut[j][0,h]) for h in sorted(armed)]
        for h,rows in zip(sorted(armed),located,strict=True):
            high_last[h]=len(rows)
        query=np.unique(np.concatenate([lowmarks,*located] if j==0 else located))
        more=np.asarray([r for r in query if r not in bought],dtype='i8')
        if len(more):
            keys.read(more)
            seen=marks.request(more)
            wl,wu=keys.weights(more)
            fl,fh=issuer.entry_bounds(wl,wu,seen)
            hl,hh=np.searchsorted(-lo,-wu),np.searchsorted(-hi,-wl)
            bought.update(more)
            merged=np.r_[ids,more]
            order=np.argsort(merged,kind='stable')
            ids=merged[order]
            data=np.concatenate((data,np.asarray([wl,wu,fl,fh,hl,hh])),axis=2)[:,:,order]
        for h in sorted(armed):
            wl,wu,fl,fh,hl,hh=data[:,h]
            hit=fh<=j
            assert np.array_equal(hit,fl<=j)
            assert np.array_equal(fh[hit],fl[hit])
            hot=hh[hit]<=j
            assert np.array_equal(hot,hl[hit]<=j)
            candidate=ids[hit]
            keys_nominal=np.exp(np.asarray([keys.nominal[r][h] for r in candidate])-keys.shift[h])
            src=vals.rows(candidate)
            x=issuer.emitted(h,j,ticks,keys_nominal,src,hot)
            wl_all=np.r_[tail[0][h],wl[hit][hot]]
            wu_all=np.r_[tail[1][h],wu[hit][hot]]
            u=np.asarray([marks.exposed[i] for i in candidate[~hot]])
            rec,anchor[h]=gate.check(j,(lo,hi),vmax,(wl_all,wu_all),np.concatenate((vals.tail,src[hot])),
                                     src[~hot],fh[hit][~hot].astype('i8'),u,x,anchor[h])
            path.append((h,j,candidate,candidate[hot]))
            if rec['passed']:
                words[h]=x
                armed.remove(h)
                stops[h]=j
                upper_RMS[h]=max(e['ratio_upper'] for e in rec['endpoints'])
        if not armed:
            break
    assert not armed
    return (dict(stops=stops,upper_RMS=upper_RMS,output_sha256=p.prior.sha(words.tobytes()),
                 pivot=keys.pivot_ids.tolist(),pivot_paid_pool_rows=len(keys.pivot_paid)-(n-m),
                 K_tail_B=(n-m)*ROW,K_raw_pool_B=(len(keys.dot)-(n-m))*ROW,
                 low_marks_n=len(lowmarks),candidate_high_counts_when_stopped=high_last.tolist(),
                 touched_marks=len(marks.oracle.exposed),path_checks=len(path),V_B=(len(vals.stored)+n-m)*ROW,norm_B=LINE,
                 K_total_B=len(keys.dot)*ROW+rr.bills()['directory_B']+rr.bills()['posting_read_B'],
                 pivot_K_B=len(keys.pivot_paid)*ROW+pivot_lines['directory_B']+pivot_lines['posting_read_B'],
                 issuer_scratch_score_event_B=data.nbytes+ids.nbytes+words.nbytes,
                 **rr.bills()),(marks.oracle,path,words,keys.dot.keys()))

def cap_issuer(pub,q,k,v,m,n,vmax,seed,issuer,off,reference):
    rr=Reader(pub,q,2)
    cache=RetainedWords(k)
    keys=Keys(q,cache,m,rr)
    power=18
    cap=2.**-power
    # A small additional lower score margin includes any borderline candidate
    # accepted by the outward weight expression used by the downstream issuer.
    cut=thresholds(off,keys.piv,{power:power+2.**-18})[power][0]
    cand=np.unique(np.concatenate([rr.search(h,cut[h]) for h in range(H)]))
    keys.read(cand)
    _,u=keys.weights(cand)
    high=cand[(u>=cap).any(0)]
    assert np.all(np.diff(high)>0)
    r=audit.serve(q,cache,v,m,n,seed,vmax,high.astype('<u2'),power,off,issuer)
    assert r['fallback'] is None and r['output_FP32_sha256']==reference['output_FP32_sha256']
    assert r['counts']==reference['counts'] and r['omitted_ordinary_mass_cap']==reference['omitted_ordinary_mass_cap']
    assert r['ledger_K_B']==reference['ledger_K_B'] and r['ledger_V_B']==reference['ledger_V_B']
    rng=np.random.Generator(np.random.Philox([0xBE4A9137,off,power,2048]))
    aud,_=audit.complement_addresses(high,rng.integers(m-len(high),size=2048))
    extra=set(keys.dot)-set(np.r_[high,aud,np.arange(m,n)])
    assert len(cache.words)==len(np.unique(np.r_[high,aud,np.arange(m,n)]))+len(extra)
    lo,hi=thresholds(off,keys.piv,{power:power})[power]
    # Offline observer first sees every sealed row here. Check the high IDs
    # directly on exact raw dots, with both directed cut endpoints.
    exact=keys.qi@np.ldexp(decode(k[:m]),K_SHIFT).astype('i8').T
    assert np.array_equal(exact>=lo[:,None],exact>=hi[:,None])
    assert np.array_equal(np.flatnonzero((exact>=hi[:,None]).any(0)),high)
    manufacture_cost=len(extra)*ROW+rr.bills()['posting_read_B']+rr.directory_B
    return dict(reference_K_B=r['ledger_K_B'],reference_V_B=r['ledger_V_B'],difference_budget_B=APPROX_ROOM[off],
                manufactured_high_n=len(high),high_sha256=p.prior.sha(high.astype('<u2').tobytes()),
                high_score_proposals=len(cand),additional_pivot_and_preflight_raw_rows=len(extra),
                new_discovery_K_B=manufacture_cost,measured_total_K_B=manufacture_cost+r['ledger_K_B'],
                pivot_paid_pool_rows=len(keys.pivot_paid)-(n-m),outputs_sha256=r['output_FP32_sha256'],
                exact_dense_high_id_audit=True,**rr.bills())

class RetainedWords:
    def __init__(self,source):
        self.source,self.words=source,{}

    def __len__(self):
        return len(self.source)

    def __getitem__(self,indices):
        if isinstance(indices,slice):
            indices=range(*indices.indices(len(self)))
        indices=np.asarray(indices,dtype='i8')
        fresh=[int(i) for i in indices if int(i) not in self.words]
        if fresh:
            self.words.update(zip(fresh,self.source[fresh],strict=True))
        return np.asarray([self.words[i] for i in indices],dtype='<u2').reshape(-1,D)

def setup():
    import hierarchical_grant as hg
    gate=load_file('polar_gate',PILOT/'directed-sampled-output/gate.py')
    issuer=load_file('polar_issuer',PILOT/'directed-sampled-output/replay.py')
    approx=load_file('polar_approx',PILOT/'bound-slack/approximate/approximate_slack.py')
    hg.p,hg.iv=p,iv
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    audit.p,audit.iv,audit.gate,audit.approx,audit.cp_hi=p,iv,gate,approx,cp_hi
    approx.p,approx.iv,approx.gate=p,iv,gate
    approx.PROB=F(3,400)
    return hg,issuer,gate,approx

def main():
    sys.path.insert(0,str(PILOT/'bound-slack/ladder'))
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as f:
        k,v=f['k'][:,0],f['v'][:,0]
        qs=decode(f['q'][[0,383],:4])
        assert tuple(f['query_positions'][[0,383]])==PHASES
    lroot=PILOT/'bound-slack/ladder'
    rc=json.loads((lroot/'ladder-pg19-v2.json').read_bytes())
    refs=next(e['rows'] for e in rc['cases'] if e['nominal']==65536)
    exact_refs=json.loads((PILOT/'projected-bounds/screen/direct-guard-cells.json').read_bytes())['results']
    approx_refs=json.loads((PILOT/'projected-bounds/screen/addressed-audit.json').read_bytes())['results']
    hg,issuer,gate,approx=setup()
    key_cold=decode(k[:65024])
    results=[]
    for i,off in enumerate((0,383)):
        phase=PHASES[i]
        n=phase+1
        m=(n-64)//128*128
        pub=Publication(fit(canon,freq,key_cold,phase))
        pub.advance(k[:65024])
        for start in range(65024,m,128):
            pub.advance(k[start:start+128])
        z=decode(v[:m])
        vmax=float(norm_upper(z).max())
        seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
        q=qs[i]
        print(off,'published',pub.pool,flush=True)
        a,debug=exact_issuer(pub,q,k[:n],v[:n],m,n,vmax,seed,issuer,gate)
        ref=next(x for x in refs if x['offset']==off)
        hg.validate(a,debug,q,k[:n],v[:n],m,n,seed,ref)
        assert a['same_nominal_transcript'] and a['same_nominal_stops']
        assert a['output_sha256']==next(r['output_sha256'] for r in exact_refs if r['offset']==off)
        print(off,'exact',a['K_total_B'],a['pivot_K_B'],a['output_sha256'],flush=True)
        gate.logs=approx.budgets
        ar=next(r for r in approx_refs if (r['offset'],r['power'])==(off,18))
        b=cap_issuer(pub,q,k[:n],v[:n],m,n,vmax,seed,issuer,off,ar)
        del gate.logs
        gate=load_file('polar_gate',PILOT/'directed-sampled-output/gate.py')
        audit.gate=gate
        approx.gate=gate
        print(off,'cap',b['new_discovery_K_B'],b['high_score_proposals'],b['manufactured_high_n'],flush=True)
        for start in range(m,65408,128):
            pub.advance(k[start:start+128])
        results.append(dict(offset=off,pool=m,visible=n,exact_t1_16=a,approximate_c2_18=b,
                            phase_bank_lifecycle=list(pub.history),matched_split_K_B=COMPARATORS[off][0]))
    publication=[]
    for k,(a,b) in enumerate(zip(*(row['phase_bank_lifecycle'] for row in results),strict=True)):
        assert a==b
        reread=a['raw_K_write_B'] if k==0 else 0
        writes=2*(a['new_posts_B']+a['directory_write_B'])+a['raw_K_write_B']
        reads=2*(a['old_post_reads_B']+a['prior_root_header_read_B'])+reread
        publication.append(dict(pool=a['pool'],post_and_directory_write_B=2*(a['new_posts_B']+a['directory_write_B']),
                                predecessor_transfer_reads_B=reads-reread,shared_raw_backing_write_B=a['raw_K_write_B'],
                                shared_cold_postfit_raw_read_B=reread,query_independent_total_fused_B=writes+reads,
                                additional_input_read_if_unfused_B=a['raw_K_write_B'],
                                resident_two_phase_index_B=2*(a['resident_posts_B']+a['resident_directory_B']),
                                resident_raw_backing_B=a['pool']*ROW))
    data=dict(archive_sha256=digest(source),config_sha256=digest(CONFIG),
              numpy=np.__version__,calibration_sha256={name:digest(RAW/name/'layer_17.npz') for name in ('pg19-16384','pg19-32768','ruler-16384','ruler-32768','ruler-65536')},
              scope='Two resident fixed phase banks. Fused cold fit uses the incoming keys then rereads the shared raw backing once to publish both banks. Persistent lines retain across each call. A fixed-size BF16 lattice is the experimental domain.',
              results=results,combined_publication=publication)
    with args.out.open('x') as f:
        json.dump(data,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')

if __name__=='__main__':
    main()

