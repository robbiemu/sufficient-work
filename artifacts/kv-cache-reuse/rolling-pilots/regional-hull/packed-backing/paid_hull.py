"""Paid phase-template / residual-norm joint supports on immutable native-key regions."""
import argparse
import hashlib
import json
import math
from fractions import Fraction
import os
from pathlib import Path
import struct
import sys
from types import SimpleNamespace
import numpy as np

D=128
HEADS=4
TERMS=7
BASIS_SHIFT=12
QCOEF_SHIFT=16
STAT_SHIFT=8
LINE=128
REGION=np.dtype([('center','<f2',D),('max_delta','<f8'),('count','<u2',HEADS),
                 ('s','<i2',(HEADS,TERMS)),('r','<u2',(HEADS,TERMS))])
assert REGION.itemsize==384
SUBWIDTH=16
SUPPORT_SHIFT=7
SLOPES=(1,4)
SUPPORT=np.dtype([('t','<i2',(HEADS,len(SLOPES)))])
assert SUPPORT.itemsize==16 and LINE%SUPPORT.itemsize==0
POLY=np.dtype([('a','<i2',(HEADS,D)),('M','<i2',(HEADS,D,D))])
assert POLY.itemsize%LINE==0

def domain(ok,msg):
    if not ok:
        raise ph.ReaderDomainError(msg)

def qgrid(x,s):
    domain(np.isfinite(x).all(),'nonfinite calibrated transform')
    rounded=np.rint(np.ldexp(x,s))
    domain(rounded.min()>=-32768 and rounded.max()<=32767,'transform outside its int16 lattice')
    return rounded.astype('<i2')

def learn(raw,phases,names):
    with np.load(raw/'ruler-65536/layer_17.npz',allow_pickle=False) as f:
        ext=ph.prior.decode(f['k'][:65024,0]).reshape(-1,128,D)
    dx=(ext-ext.mean(1,keepdims=True)).reshape(-1,D)
    v,U=np.linalg.eigh(dx.T@dx/len(dx));domain(v.min()>0,'calibration covariance not positive')
    S=(U*np.sqrt(v))@U.T; Si=(U/np.sqrt(v))@U.T
    books=[]
    for pos in phases:
        train=ph.training_queries(raw,names,(pos,)).reshape(-1,4,D)/math.sqrt(D)
        book=np.zeros((),dtype=POLY)
        for h in range(HEADS):
            a=train[:,h]@S
            z=a.mean(0);z/=np.linalg.norm(z)
            delta=a-(a@z)[:,None]*z
            ev,p=np.linalg.eigh(delta.T@delta/len(delta))
            val=np.maximum(ev,ev.max()*1e-5)**.25
            mat=Si@((p*val)@p.T)
            # Dividing both M and its reciprocal query coordinate by inverse
            # factors only rescales its norm pair. Use the serialized matrix.
            mat/=2.**max(0,math.ceil(math.log2(np.abs(mat).max()/7.5)))
            book['M'][h]=qgrid(mat,BASIS_SHIFT)
            book['a'][h]=qgrid(z@Si,BASIS_SHIFT)
        books.append(book.tobytes())
    return books

def imul(a,b):
    # Conservative bound on every product and every partial signed sum.
    bound=ph.peak_abs(a)*ph.row_l1(b.T)
    domain(bound<2**53,'packed-template product is outside its exact float64 dot budget')
    return (a.astype(float)@b.astype(float)).astype(np.int64)

def hull(s,r):
    # Remove coordinate-dominated pairs, then interior upper-chain points.
    by_r={}
    for si,ri in zip(s.tolist(),r.tolist(),strict=True):
        by_r[ri]=max(si,by_r.get(ri,-32769))
    ds=[];best=-32769
    for ri,si in sorted(by_r.items(),reverse=True):
        if si>best:
            ds.append((ri,si));best=si
    points=[]
    for x,y in reversed(ds):
        while len(points)>=2:
            a,b=points[-2:]
            cross=(b[0]-a[0])*(y-b[1])-(b[1]-a[1])*(x-b[0])
            if cross<0:break
            points.pop()
        points.append((x,y))
    old=len(points)
    if old>TERMS:
        # A single upper-right corner contains each contiguous batch for
        # every nonnegative pair of query coefficients.
        points=[(max(t[0] for t in pts),max(t[1] for t in pts))
                for j in range(TERMS) if (pts:=points[(j*old)//TERMS:((j+1)*old)//TERMS])]
    return np.array(points,dtype=np.int64),old

def make_records(native,width,books,refine):
    assert len(native)%width==0
    nreg=len(native)//width
    decoded=ph.prior.decode(native)
    centers=decoded.reshape(nreg,width,D).mean(1).astype('<f2')
    domain(np.isfinite(centers).all(),'region center outside finite half range')
    # Half subnormals and the lowest normal bin can have odd 2^-24 units.
    units=np.rint(np.ldexp(centers.astype(float),ph.K_SHIFT))
    centers=np.ldexp(units,-ph.K_SHIFT).astype('<f2')
    k=ph.checked_lattice(decoded,ph.K_SHIFT,'packed-native key')
    c=ph.checked_lattice(centers.astype(float),ph.K_SHIFT,'packed region center')
    domain(ph.peak_abs(k)+ph.peak_abs(c)<2**53,'native center subtraction budget')
    delta=(k.reshape(nreg,width,D)-c[:,None]).reshape(-1,D)
    maxd=np.ldexp(np.abs(delta).reshape(nreg,width,D).max(axis=(1,2)).astype(float),-ph.K_SHIFT)
    output=[];compact=[];stats=[]
    for wire in books:
        b=np.frombuffer(wire,dtype=POLY,count=1)[0]
        rec=np.zeros(nreg,dtype=REGION);rec['center']=centers;rec['max_delta']=maxd
        sub=np.empty(len(decoded)//SUBWIDTH,dtype=SUPPORT) if refine else None
        lens=[]
        for h in range(HEADS):
            aa=b['a'][h].astype('i8');M=b['M'][h].astype('i8')
            proj=imul(delta,aa[:,None])[:,0]
            denom=1<<(ph.K_SHIFT+BASIS_SHIFT-STAT_SHIFT)
            sup=-((-proj)//denom)
            draw=np.ldexp(imul(delta,M).astype(float),-(ph.K_SHIFT+BASIS_SHIFT))
            ru=np.ceil(np.ldexp(iv.norm_bounds(draw)[1],STAT_SHIFT))
            domain(sup.min()>=-32768 and sup.max()<=32767 and np.isfinite(ru).all() and ru.max()<=65535,
                   'paired projection or residual radius outside packed range')
            ri=ru.astype(np.int64)
            if refine:
                for j,slope in enumerate(SLOPES):
                    maxima=(sup+slope*ri).reshape(-1,SUBWIDTH).max(1)
                    step=1<<(STAT_SHIFT-SUPPORT_SHIFT)
                    grid=-((-maxima)//step)
                    domain(grid.min()>=-32768 and grid.max()<=32767,
                           'conditional block support outside signed packed range')
                    sub['t'][:,h,j]=grid
            for j in range(nreg):
                sl=slice(j*width,(j+1)*width)
                pts,num=hull(sup[sl],ri[sl]); ct=len(pts)
                rec['count'][j,h]=ct; rec['r'][j,h,:ct]=pts[:,0];rec['s'][j,h,:ct]=pts[:,1]
                lens.append(num)
        output.append(rec.tobytes())
        if refine:
            compact.append(sub.tobytes())
        stats.append(dict(region_heads=nreg*HEADS,compressed=sum(t>TERMS for t in lens),max_chain=max(lens)))
    return output,compact,stats

def frontier_width(pool):
    target=max(128,2*math.isqrt(pool))
    return 1<<(target.bit_length()-1)

class Writer:
    def __init__(self,books,fine,phases=(65088,65471)):
        self.books,self.fine=books,fine
        self.phases=tuple(phases)
        self.records={};self.refinement={};self.built={};self.history=[];self.raw_m=0
        self.norm=b'';self.disabled='';self.native_grid=None
        self.header=self.pack_header(0)

    def pack_header(self,pool):
        # Each dyadic level and phase is a separately named append-only arena.
        # Slot offsets within an arena are region ordinal times 384.
        values=struct.pack('<8sI4HQQQQ?4H',b'KHULL002',2,D,HEADS,TERMS,REGION.itemsize,
                           pool,*self.phases,frontier_width(max(pool,128)),bool(self.disabled),
                           SUBWIDTH,SUPPORT.itemsize,*SLOPES)
        return values.ljust(LINE,b'\0')

    def write(self,keys,pool,values=None):
        old=self.raw_m
        assert pool>old and pool%128==0
        if values is not None:
            old_norm=struct.unpack('<d',self.norm)[0] if self.norm else 0.
            vmax=max(old_norm,float(iv.norm_bounds(ph.prior.decode(values[old:pool]))[1].max()))
            self.norm=struct.pack('<d',vmax)
        if not self.disabled:
            try:
                self._write_index(keys,pool)
            except ph.ReaderDomainError as exc:
                self.disabled=str(exc)
        if self.disabled:
            # Subsequent calls use raw K/V. Any old partial append is unreachable.
            self.history.append(dict(pool=pool,disabled=self.disabled,retained_joint_bytes_after_abandoned_append=
                                     sum(map(len,self.records.values()))+sum(map(len,self.refinement.values()))))
        self.raw_m=pool; self.header=self.pack_header(pool)
        self.history[-1].update(directory_write_B=LINE,norm_write_B=LINE if values is not None else 0,
                                norm_input_if_unfused_V_B=(pool-old)*256 if values is not None else 0)

    def _write_index(self,keys,pool):
        old=self.raw_m
        self.fine.write(keys[old:pool])
        self.native_grid=self.fine.global_grid()
        # All dyadic levels up to the current frontier are append-maintained.
        # A newly enabled level reuses the raw retained keys for its first seal.
        stats={};reads=0;wr=0;refinement_wr=0;fused_reads=0
        active=frontier_width(pool)
        next_refinement=self.refinement if active==frontier_width(old) else {}
        retired=0 if next_refinement is self.refinement else sum(map(len,self.refinement.values()))
        for level in range(7,active.bit_length()):
            w=1<<level
            prev=self.built.get(w,0);end=pool//w*w
            if end<=prev:continue
            arms,compact,st=make_records(keys[prev:end],w,self.books,w==active)
            self.built[w]=end
            for i,payload in enumerate(arms):
                self.records.setdefault((w,i),bytearray()).extend(payload)
                wr+=len(payload)
                if compact:
                    next_refinement.setdefault((w,i),bytearray()).extend(compact[i])
                    refinement_wr+=len(compact[i])
            # Rebuilding parent centers really can touch old raw rows. A fused
            # batch can use every newly arriving row for both relevant levels.
            reads+=(end-prev)*256
            fused_reads+=max(0,min(old,end)-prev)*256
            stats[str(w)]=st
        self.refinement=next_refinement
        self.history.append(dict(pool=pool,fine=self.fine.history[-1],joint_write_B=wr,conditional_write_B=refinement_wr,
                                 conditional_retired_B=retired,
                                 stand_alone_joint_raw_reads_B=reads,old_joint_raw_reads_if_fused_B=fused_reads,
                                 shared_phase_bank_write_B=sum(map(len,self.books)) if old==0 else 0,chains=stats))

def coeffs(q,bank):
    domain(q.ndim==2 and q.shape==(HEADS,D) and q.dtype==np.float64,'paired regions expect four native 128-coordinate heads')
    q32=q.astype(np.float32)
    domain(np.isfinite(q).all() and np.array_equal(q,q32) and not np.any(q32.view(np.uint32)&65535),
           'coarse query must consist of finite decoded native BF16 words')
    x=ph.checked_lattice(q,ph.Q_SHIFT,'native coarse query')
    b=np.frombuffer(bank,dtype=POLY,count=1)[0]
    result=[]
    for h in range(len(q)):
        ai=b['a'][h].astype('i8');mi=b['M'][h].astype('i8')
        a=np.ldexp(ai.astype(float),-BASIS_SHIFT);M=np.ldexp(mi.astype(float),-BASIS_SHIFT)
        try:
            v=np.linalg.solve(M,np.stack((q[h],a),axis=1))
        except np.linalg.LinAlgError as ex:
            raise ph.ReaderDomainError('singular frozen residual frame') from ex
        den=v[:,1]@v[:,1];domain(np.isfinite(den) and den>0,'zero or ill-conditioned template')
        lam=max(0.,float(v[:,0]@v[:,1]/den))
        li=ph.checked_lattice(np.array([lam]),QCOEF_SHIFT,'template coefficient',rounded=True)[0]
        u=ph.checked_lattice(v[:,0]-np.ldexp(float(li),-QCOEF_SHIFT)*v[:,1],QCOEF_SHIFT,
                             'residual coefficients',rounded=True)
        # q = lambda a + M u + e, exactly on the common 2^-28 grid.
        cost=(abs(int(li))*ph.peak_abs(ai)+ph.peak_abs(u)*ph.row_l1(mi)+ph.peak_abs(x[h]))
        domain(cost<2**53,'coarse query remainder exceeds exact integer domain')
        e=x[h]-li*ai-(mi@u)
        l1=sum(abs(int(t)) for t in e)
        domain(l1<2**53 and int(li)*32768<2**53,'coarse support dot exceeds exact integer budget')
        norm=float(iv.norm_bounds(np.ldexp(u.astype(float),-QCOEF_SHIFT))[1])
        result.append((int(li),norm,np.ldexp(float(l1),-ph.Q_SHIFT)))
    return result

def bound(records,q,coef):
    center=iv.scores(q,records['center'].astype(float))[1]
    out=[]
    for h,(li,unorm,e) in enumerate(coef):
        # Lambda can multiply signed stored supports, its dyadic product is exact.
        base=np.ldexp(records['s'][:,h].astype(float)*li,-(QCOEF_SHIFT+STAT_SHIFT))
        rad=iv.up(unorm*np.ldexp(records['r'][:,h].astype(float),-STAT_SHIFT))
        terms=iv.up(base+rad)
        valid=np.arange(TERMS)[None]<records['count'][:,h,None]
        delta=np.where(valid,terms,-np.inf).max(1)
        delta=iv.up(delta+iv.up(e*records['max_delta']))
        out.append(iv.up(center[h]+ph.score_upper(delta)))
    return np.stack(out)

def outward_coefficient(exact):
    value=float(exact)
    if Fraction(value)==exact:
        return value,value
    return max(0.,float(iv.down(value))),float(iv.up(value))


def conditional_coefficients(coef):
    result=[]
    left,right=SLOPES
    for li,u,_ in coef:
        lam=Fraction(int(li),1<<QCOEF_SHIFT); rad=Fraction(u)
        if rad < left*lam:
            terms=(lam,Fraction(0),Fraction(0))
        elif rad>right*lam:
            terms=(Fraction(0),lam,rad-right*lam)
        else:
            span=right-left
            terms=((right*lam-rad)/span,(rad-left*lam)/span,Fraction(0))
        assert all(x>=0 for x in terms)
        result.append([outward_coefficient(x) for x in terms])
    return np.array(result,dtype=float)


def conditional_bound(table,coefficients,radius,center,maxd,error):
    t=np.ldexp(table.astype(float),-SUPPORT_SHIFT)
    values=np.column_stack((t,radius))
    products=iv.up(values*np.where(values>=0.,coefficients[:,:,1],coefficients[:,:,0]))
    support=iv.up(iv.up(products[:,0]+products[:,1])+products[:,2])
    return iv.up(center+ph.score_upper(iv.up(support+iv.up(error*maxd))))


class CodeWindow:
    def __init__(self, arena, start, stop):
        self.arena,self.start,self.stop=arena,start,stop

    def __buffer__(self, flags):
        return memoryview(self.arena)[self.start:self.stop]


class Reader:
    def __init__(self,writer,q,phase,mode,sunk):
        self.writer,self.q=writer,q
        self.native_grid=writer.native_grid
        self.mode=mode
        sunk['directory']=LINE
        fields=struct.unpack_from('<8sI4HQQQQ?4H',writer.header)
        magic,version,dim,heads,slots,stride,pool,pos0,pos1,advertised,disabled,*compact=fields
        domain((magic,version,dim,heads,slots,stride)==(b'KHULL002',2,D,HEADS,TERMS,REGION.itemsize)
               and tuple(compact)==(SUBWIDTH,SUPPORT.itemsize,*SLOPES)
               and pool==writer.raw_m and (pos0,pos1)==writer.phases and advertised==frontier_width(pool),
               'inconsistent packed joint directory')
        domain(not disabled,'joint publication disabled: '+writer.disabled)
        self.w=128 if mode=='base' else advertised
        self.phase=phase
        self.touched=set();self.retained={};self.pages={};self.rail_lines=set();self.lines=set()
        self.coarse_sets={};self.bounds={};self.ancestors={}
        self.fine_indices=set()
        self.refinement_lines={};self.refined={};self.refinement_inputs={}
        self.refinement_stream=writer.refinement[(advertised,phase)] if mode=='conditional' else None
        self.fine_bank_B=0
        sunk['coarse_bank']=len(writer.books[phase])
        self.coef=coeffs(q,writer.books[phase])
        self.conditional_coef=conditional_coefficients(self.coef)
        self.error=np.array([t[2] for t in self.coef])
        # Reading the frontier once in address order shares all of its ancestors.
        # The rightmost short region is its own dyadic 128-row record.
        start=0
        for sz in (1<<j for j in range(self.w.bit_length()-1,6,-1)):
            count=(writer.raw_m-start)//sz
            if not count:continue
            idx=start//sz
            stream=writer.records[(sz,phase)]
            local=np.frombuffer(stream,dtype=REGION,count=count,offset=idx*REGION.itemsize)
            scores=bound(local,q,self.coef)
            if self.mode=='conditional' and sz==advertised:
                cent=iv.scores(q,local['center'].astype(float))[1]
                radii=np.ldexp(local['r'].max(2).astype(float),-STAT_SHIFT)
            for t in range(count):
                key=(start+t*sz,sz)
                self.bounds[key]=scores[:,t];self.coarse_sets[key]=True
                if self.mode=='conditional' and sz==advertised:
                    self.refinement_inputs[key]=(radii[t],cent[:,t],local['max_delta'][t])
                at,sw=key;upper=scores[:,t]
                self.ancestors[key]=upper
                while (at//sw)&1 and (at-sw,sw) in self.ancestors:
                    upper=np.maximum(upper,self.ancestors[(at-sw,sw)])
                    at-=sw;sw*=2;self.ancestors[(at,sw)]=upper
            start+=count*sz
        assert start==writer.raw_m
        self.lower_open=set()
        self.exact_lower={}
        self.frontier_keys=list(self.coarse_sets)
        self.starts=np.array([x[0] for x in self.frontier_keys],dtype=np.int64)
        self.full_end=pool//self.w*self.w

    def owner(self,start):
        if start<self.full_end:
            return start//self.w*self.w,self.w
        j=int(np.searchsorted(self.starts,start,side='right'))-1
        return self.frontier_keys[j]

    def page(self,page):
        if page not in self.pages:
            full=self.writer.fine
            local=SimpleNamespace(**full.__dict__)
            local.m=128;begin=page*ph.PAGE_TYPE.itemsize
            local.rails=bytes(full.rails[begin:begin+ph.PAGE_TYPE.itemsize])
            # These are views. Fetches occur only in Reader.block().
            code_start=page*128*full.per_row
            local.codes=CodeWindow(full.codes,code_start,code_start+128*full.per_row)
            local.global_grid=lambda: self.native_grid
            self.rail_lines.update(range(begin//LINE,(begin+ph.PAGE_TYPE.itemsize-1)//LINE+1))
            self.fine_bank_B=ph.align(len(full.basis_B)+len(full.widths_B)+len(self.native_grid))
            self.pages[page]=ph.Reader(local,self.q)
        return self.pages[page]

    def get_refinement(self,start,owner):
        idx=start//SUBWIDTH
        if idx not in self.refined:
            addr=idx*SUPPORT.itemsize
            line,offset=divmod(addr,LINE)
            if line not in self.refinement_lines:
                data=bytes(self.refinement_stream[line*LINE:(line+1)*LINE])
                assert len(data)==LINE
                self.refinement_lines[line]=data
            rec=np.frombuffer(self.refinement_lines[line],dtype=SUPPORT,count=1,offset=offset)[0]
            radius,cent,maxd=self.refinement_inputs[owner]
            self.refined[idx]=conditional_bound(rec['t'],self.conditional_coef,radius,cent,maxd,self.error)
        return self.refined[idx]

    def get(self,node):
        self.touched.add(node)
        start,sz=node
        if sz>self.w:
            return self.ancestors[node]
        owner=self.owner(start);upper=self.bounds[owner]
        if sz>=128 and sz>=owner[1]:return upper
        if self.mode=='pyramid' and owner[1]>128 and sz<=128:
            j=start//128
            if j not in self.exact_lower:
                record=np.frombuffer(self.writer.records[(128,self.phase)],dtype=REGION,count=1,offset=j*REGION.itemsize)
                self.exact_lower[j]=bound(record,self.q,self.coef)[:,0]
                self.lower_open.add(j)
            upper=np.minimum(upper,self.exact_lower[j])
        if owner in self.refinement_inputs and sz<=SUBWIDTH:
            upper=np.minimum(upper,self.get_refinement(start,owner))
        if sz>=16:return upper
        page=start//128;idx=(start%128)//16;a=start%16
        obj=self.page(page)
        row,_=obj.block(idx)
        self.lines.update(page*(128*self.writer.fine.per_row//LINE)+i for i in obj.open_code_lines)
        self.fine_indices.add(start//16)
        return np.minimum(upper,row[:,a:a+sz].max(axis=1))

    def ledger(self):
        return dict(coarse_bank=POLY.itemsize,directory=LINE,
                    frontier=len(self.coarse_sets)*REGION.itemsize,lower_regions=len(self.lower_open)*REGION.itemsize,
                    fine_bank=self.fine_bank_B,
                    old_rail_lines=len(self.rail_lines)*LINE,fine_codes=len(self.lines)*LINE,
                    conditional_lines=len(self.refinement_lines)*LINE)

def configure(repo,cfg):
    global ph,iv,p,walker,issuer,gate,completion,cells
    packet=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    os.environ['K_BOUND_EXACT']=str(packet/'bound-slack/exact')
    os.environ['K_SMOLLM3_CONFIG']=str(cfg)
    sys.path[:0]=[str(packet/'projected-bounds/exact/checked'),str(packet/'progressive-prefix'),
                  str(packet/'bound-slack/ladder'),str(packet/'projected-bounds/screen')]
    import physical_rows as ph
    import row_cells as cells
    import progressive_rows as p
    import kv_cert_intervals as iv
    import hierarchical_grant as walker
    import range_completion as completion
    walker.p,walker.iv=p,iv;walker.LEAF=1
    issuer=walker.load('joint_issuer',packet/'directed-sampled-output/replay.py')
    gate=walker.load('joint_gate',packet/'directed-sampled-output/gate.py')
    issuer.p,issuer.iv=p,iv;issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    return packet

class SparseUnavailable(ArithmeticError):
    """A trusted upper interval did not settle a sparse certificate decision."""

def coarse_entry_gate(wlo,whi,marks):
    lo,hi=issuer.entry_bounds(wlo,whi,marks)
    if not np.array_equal(lo,hi):
        raise SparseUnavailable('sample first-entry interval straddles a grid threshold')
    hlo=np.searchsorted(-issuer.glo,-whi)
    hhi=np.searchsorted(-issuer.ghi,-wlo)
    if not np.array_equal(hlo,hhi):
        raise SparseUnavailable('heavy-weight interval straddles a grid threshold')
    return lo,hi

class PaidGate:
    def check(self,j,grid,vmax,known_w,known_v,light_v,first_level,mark,out32,anchor):
        wl,wu=known_w
        dlo,dhi=gate.pslo(wl),gate.pshi(wu)
        if not (dlo>0. and math.isfinite(dhi) and math.isfinite(vmax) and vmax>0.):
            raise SparseUnavailable('sparse known weight or pool value-norm range unavailable')
        if not np.isfinite(out32).all():
            raise SparseUnavailable('proposed sparse output is nonfinite')
        tlo,thi=grid[0][j],grid[1][j]
        if (anchor is None and gate.frac(dlo)<20*gate.frac(thi)
                and gate.frac(dhi)>=20*gate.frac(tlo)):
            raise SparseUnavailable('indeterminate deterministic anchor')
        # A positive deterministic lower energy suffices for the old gate's
        # strict denominator test even if its light-row correction vanishes.
        # The conservative adapter can choose dense completion any time this
        # paid quantity is zero.
        ev=gate.positive_lo(iv.norm_bounds(known_v)[0]**2)
        qh=gate.pslo(gate.positive_lo(wl*ev))
        if not (gate.positive_lo(qh)>0. and math.isfinite(qh)):
            raise SparseUnavailable('positive deterministic energy unavailable for sparse gate')
        if not (gate.positive_lo(vmax*vmax)>0. and math.isfinite(vmax*vmax)):
            raise SparseUnavailable('usable squared pool value norm unavailable for sparse gate')
        try:
            return gate.check(j,grid,vmax,known_w,known_v,light_v,first_level,mark,out32,anchor)
        except ArithmeticError as exc:
            raise SparseUnavailable('directed sparse arithmetic unavailable') from exc

def canonical_pivot(search,roots,caps,keys):
    winners,dots,_,_=search(roots,caps,keys)
    # The best-first comparison is inclusive. Every true tie can challenge
    # the incumbent, hence its raw key was already bought by the end.
    for h in range(len(winners)):
        winners[h]=int(min(i for i,exact in keys.dots.items() if exact[h]==dots[h]))
    hs=range(len(winners))
    lows=np.array([keys.lower[i][h] for h,i in zip(hs,winners)])
    nominal=np.array([keys.nominal[i][h] for h,i in zip(hs,winners)])
    return winners,dots,lows,nominal

def serve_one(writer,q,k,v,ref,directed,nominal,mode,vmax,packed=None):
    m,n=ref['pool'],ref['visible'];off=ref['offset']
    phases=(nominal-448,nominal-65)
    phase=int(np.argmin(np.abs(np.array(phases)-(n-1))))
    seed=p.ref.seed_for(('smollm3','pg19',nominal,17,0,n-1),0)
    old_caps=walker.Caps;old_pivot=walker.pivot;reader=None;sunk={}
    old_keys=walker.KeyReads;old_values=issuer.ValueStore
    bought={}
    assert packed is None or packed.rows==m
    exact_source=packed.reader(k[m:n]) if packed is not None else None
    def get_keys(query,source,pool,length):
        operands=source if exact_source is None else exact_source
        bought['k']=old_keys(query,operands,pool,length)
        return bought['k']
    def get_values(*args):
        bought['v']=old_values(*args)
        return bought['v']
    try:
        if m==0 or n==m:
            raise SparseUnavailable('no sealed pool or no exact suffix pivot candidate')
        if not (vmax>0. and math.isfinite(vmax)):
            raise SparseUnavailable('zero or nonfinite published pool value norm')
        reader=Reader(writer,q,phase,mode,sunk)
        walker.Caps=lambda *args:reader
        walker.pivot=lambda roots,caps,keys:canonical_pivot(old_pivot,roots,caps,keys)
        walker.KeyReads,issuer.ValueStore=get_keys,get_values
        try:
            # The checked interval adapter may fail before arming a later
            # threshold. All issued paths therefore have a unique membership,
            # heavy flag, and first entry on the whole finite grid.
            checked=SimpleNamespace(glo=issuer.glo,ghi=issuer.ghi,ValueStore=get_values,
                                    TapeOracle=issuer.TapeOracle,mark=issuer.mark,
                                    emitted=issuer.emitted,entry_bounds=coarse_entry_gate)
            stages,proof=walker.serve(q,k,v,m,n,vmax,seed,b'',np.empty(0,dtype='u1'),checked,PaidGate())
        except AssertionError as exc:
            if str(exc)!='sparse certificate unavailable in this grant diagnostic':
                raise
            raise SparseUnavailable('sparse word certificate unavailable') from exc
        # All subsequently used dense operands are verifier-only reads.
        reference=dict(shared_mark_sha256=ref['shared_mark_sha256'],stops=ref['stops'],transcript=ref['transcript'])
        ledger=reader.ledger(); raw=stages['raw_reveal_and_suffix_B']
        if exact_source is not None:
            stages['exact_B_if_unpacked']=raw
            stages['packed_exact_K_ledger']=exact_source.ledger()
            raw=stages['raw_reveal_and_suffix_B']=exact_source.paid_bytes()
        stages['paid_K_B']=sum(ledger.values())+raw
        stages.update(cap_line_B=sum(ledger.values()),directory_B=ledger['directory'],ledger=ledger,
                      native_rows_with_fine_codes=16*len(reader.fine_indices),
                      frozen_parent_width=reader.w,frontier_regions=len(reader.coarse_sets),
                      complete_frontier_regions_skipped=len(reader.coarse_sets)-len({reader.owner(16*i) for i in reader.fine_indices}),
                      built_query_local_ancestor_maxima=len(reader.ancestors)-len(reader.coarse_sets),
                      finer_parent_regions_open=len(reader.lower_open),fine_pages=len(reader.pages),
                      conditional_block_caps_used=len(reader.refined),
                      fallback=False)
        walker.validate(stages,proof,q,k,v,m,n,seed,reference)
        assert stages['same_nominal_stops'] and stages['same_nominal_transcript']
        assert stages['output_sha256']==directed['output_sha256'] and stages['V_B']==ref['common']['V_B']
        matrix=ph.prior.decode(k[:m])
        exact=iv.scores(q,matrix)[1]
        worst=-np.inf
        for key,cb in reader.bounds.items():
            j,size=key
            worst=max(worst,float(np.max(exact[:,j:j+size]-cb[:,None])))
        for j,cb in reader.exact_lower.items():
            worst=max(worst,float(np.max(exact[:,j*128:j*128+128]-cb[:,None])))
        for j,cb in reader.refined.items():
            worst=max(worst,float(np.max(exact[:,j*SUBWIDTH:(j+1)*SUBWIDTH]-cb[:,None])))
        # Even the independent conservative upper (rather than the nominal dot)
        # fits the new coarse enclosures on every issued native call.
        assert worst<=0.
        stages['worst_verified_upper_minus_joint_BF16_cap']=worst
        stages['fallback_K_B']=stages['fallback_V_B']=0
    except (ph.ReaderDomainError,SparseUnavailable) as exc:
        # A fresh dense call re-reads all original operands, explicitly
        # charging both that pass and every address from a sunk partial call.
        ledger=reader.ledger() if reader else sunk
        value=p.prior.decode(v[:n])
        if packed is None:
            key=p.prior.decode(k[:n])
            sunk_K=256*len(bought['k'].dots) if 'k' in bought else 0
            fallback_K=n*256
        else:
            dense_source=packed.reader(k[m:n])
            key=p.prior.decode(dense_source[:n])
            sunk_K=exact_source.paid_bytes()
            fallback_K=dense_source.paid_bytes()
        out,ratio=completion.dense_words(q,key,value,iv,gate)
        sunk_V=256*(len(bought['v'].stored)+n-m) if 'v' in bought else 0
        stages=dict(fallback=True,reason=str(exc),ledger=ledger,paid_K_B=sum(ledger.values())+sunk_K+fallback_K,
                    V_B=sunk_V+n*256,norm_B=LINE,normalized_error_ceiling=ratio,output_sha256=p.prior.sha(out.tobytes()),
                    fallback_K_B=fallback_K,fallback_V_B=n*256,sunk_K_before_dense_B=sunk_K,
                    sunk_V_before_dense_B=sunk_V)
    finally:
        walker.Caps=old_caps;walker.pivot=old_pivot;walker.KeyReads=old_keys;issuer.ValueStore=old_values
    stages.update(pool=m,offset=off,visible=n,nominal=nominal,mode=mode,matched_split_K_B=ref['split']['query_K_B'],
                  matched_signed_K_B=ref['signed']['query_K_B'],full_BF16_K_B=n*256)
    return stages

def main(args):
    assert __debug__ and np.__version__=='2.5.5'
    packet=configure(args.repo,args.cfg)
    ledger_path=packet/'bound-slack/ladder/ladder-pg19-v2.json'
    addr=packet/'bound-slack/ladder/hierarchical-pg19.json'
    ledger=json.loads(ledger_path.read_text())
    refword={(x['case'],x['offset']):x for x in json.loads(addr.read_text())['results']}
    if args.external=='ruler':
        cells.CAL=ph.CAL=tuple(k for k in cells.CAL if k.startswith('ruler-'))
    sources={name:ph.prior.digest(args.raw/name/'layer_17.npz') for name in ph.CAL}
    result=dict(training=list(ph.CAL),training_source_hashes=sources,source_sha256=ph.prior.digest(Path(__file__)),
                numpy=np.__version__,config_sha256=ph.prior.digest(args.cfg),ledger_sha256=ph.prior.digest(ledger_path),cases=[])
    for case in ledger['cases']:
        nominal=case['nominal']
        if nominal not in args.lengths:continue
        phases=(nominal-448,nominal-65);cells.PHASES['target']=phases
        archive=args.raw/(f'pg19-{nominal}')/'layer_17.npz'
        assert ph.prior.digest(archive)==case['archive_sha256']
        assert ph.prior.digest(args.cfg)==json.loads(archive.with_name('manifest.json').read_text())['checkpoint_sha256']['config.json']
        assert f'pg19-{nominal}' not in ph.CAL
        bank,widths=ph.train(args.raw,'external-target',256)
        books=learn(args.raw,phases,ph.CAL)
        pub=Writer(books,ph.Records(bank,widths),phases)
        with np.load(archive,allow_pickle=False) as z:
            words=z['k'][:,0];v=z['v'][:,0];q=ph.prior.decode(z['q'][:,:4]);positions=z['query_positions']
        assert tuple(int(positions[i]) for i in (0,383))==phases
        phase_by_pool={x['pool']:x['offset'] for x in case['publication']}
        variant=dict(nominal=nominal,two_prospective_phases=list(phases),archive_sha256=case['archive_sha256'],
                     coarse_bank_sha256=[ph.prior.sha(t) for t in books],fine_basis_sha256=ph.prior.sha(pub.fine.basis_B),
                     rows=[])
        result['cases'].append(variant)
        for ref in case['rows']:
            m=ref['pool'];off=ref['offset'];n=ref['visible']
            for seal in sorted(phase_by_pool):
                if pub.raw_m<seal<=m:
                    pub.write(words,seal,v)
            print(nominal,off,'published',flush=True)
            # This norm is already maintained for sampling jointly with V.
            # It costs one query line, is common to all methods, and is printed.
            vmax=struct.unpack('<d',pub.norm)[0]
            for mode in args.modes:
                levels=serve_one(pub,q[off],words,v,ref,refword[(case['case'],off)],nominal,mode,vmax)
                levels['retained_fine_B']=ph.align(len(pub.fine.rails))+ph.align(len(pub.fine.codes))+ph.align(
                    len(pub.fine.basis_B)+len(pub.fine.widths_B)+len(pub.fine.global_grid()))
                levels['retained_joint_regions_B']=sum(len(x) for x in pub.records.values())
                levels['retained_conditional_regions_B']=sum(len(x) for x in pub.refinement.values())
                levels['retained_joint_books_B']=sum(map(len,books))
                levels['retained_raw_K_B']=m*256
                levels['retained_directory_B']=LINE
                variant['rows'].append(levels)
                print(nominal,off,mode,levels['paid_K_B'],levels.get('complete_frontier_regions_skipped'),
                      levels.get('native_rows_with_fine_codes'),levels.get('upper_RMS'),flush=True)
                args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
        variant['publication']=pub.history
        args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for arg in ('repo','raw','cfg','out'):ap.add_argument(arg,type=Path)
    ap.add_argument('--lengths',type=int,nargs='*',default=[65536])
    ap.add_argument('--external',choices=['all','ruler'],default='all')
    ap.add_argument('--modes',nargs='*',choices=['base','frontier','pyramid','conditional'],default=['conditional'])
    main(ap.parse_args())
