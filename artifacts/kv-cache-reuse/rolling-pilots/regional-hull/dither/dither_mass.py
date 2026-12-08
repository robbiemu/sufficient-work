"""Publish finite-dither codes, bound a fixed complement and replay the original marked word gate."""
import argparse
from fractions import Fraction as F
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys

import numpy as np


BITS = 160
COLD_ROWS = 65024
COLD_HIGH = 6000
SEAL_HIGH = 12
POSITIONS = (65088, 65471)
PAGESIZE = 128
SEED = 0x134D97BA
UCOUNT = 1 << 16
STEP_SHIFT = 16


def sha(data):
    return hashlib.sha256(data).hexdigest()


def line(n):
    return (int(n) + 127) // 128 * 128


def padded(data):
    return data + bytes(line(len(data)) - len(data))


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def setup(root):
    global pr,iv,phys,rows,approx,gate,issuer,dense_words
    pilot=root/'artifacts/kv-cache-reuse/rolling-pilots'
    os.environ['K_BOUND_EXACT']=str(pilot/'bound-slack/exact')
    checked=pilot/'projected-bounds/exact/checked'
    sys.path[:0]=[str(checked),str(pilot/'progressive-prefix'),str(root/'scripts')]
    import progressive_rows as pr
    import kv_cert_intervals as iv
    import physical_rows as phys
    import row_cells as rows
    approx=load('approximate',pilot/'bound-slack/approximate/approximate_slack.py')
    gate=load('word_gate',pilot/'directed-sampled-output/gate.py')
    issuer=load('issuer',pilot/'directed-sampled-output/replay.py')
    dense_words=load('checked_dense',pilot/'projected-bounds/screen/range_completion.py').dense_words
    approx.p,approx.iv,approx.gate=pr,iv,gate
    gate.logs=approx.budgets
    approx.PROB=F(3,400)
    issuer.p,issuer.iv=pr,iv
    issuer.glo,issuer.ghi=gate.exact_grid(pr.GRID)


def fit(raw):
    basis=rows.fitted_basis(raw,'external-ends').astype('<i2')
    b=basis.astype('f8')*2.**-rows.B_SHIFT
    archive=raw/'ruler-65536/layer_17.npz'
    with np.load(archive,allow_pickle=False) as z:
        x=pr.prior.decode(z['k'][:COLD_ROWS,0])@b.T
        train_q=pr.prior.decode(z['q'][:,:4])
        pos=z['query_positions']
    conf=json.loads(rows.CONFIG.read_bytes())
    assert pr.prior.digest(rows.CONFIG)==json.loads((raw/'pg19-65536/manifest.json').read_bytes())['checkpoint_sha256']['config.json']
    frequency=(np.float32(1)/np.float32(conf['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    mean=rows.rotate(train_q,-pos[:,None],frequency).mean(0)
    anchors=np.stack([rows.rotate(mean,np.asarray(pos0),frequency) for pos0 in POSITIONS])
    calq=rows.training_queries(raw,rows.CAL,POSITIONS)
    coeff=np.linalg.solve(b.T,calq.T).T
    width=np.ptp(x.reshape(-1,PAGESIZE,128),axis=1).mean(0)
    priority=width**2*(coeff**2).mean(axis=0)
    bits=np.ones(128,dtype='u1')
    for _ in range(BITS-128):
        w=bits.astype(int)
        gain=priority*((2.**w-1)**-2-(2.**(w+1)-1)**-2)
        bits[np.argmax(np.where(w<7,gain,0.))]+=1
    assert int(bits.sum())==BITS
    return basis,bits,anchors


def random_words(page,seed):
    # Distinct page streams fix the finite replay. The theorem uses independent
    # uniform 16-bit words across rows/coordinates, independent of original marks.
    rng=np.random.Generator(np.random.Philox([seed,page]))
    return rng.integers(UCOUNT,size=(PAGESIZE,128),dtype=np.uint32).astype(np.int64)


def bit_layout(width):
    width=width.astype(int)
    coord=np.repeat(np.arange(128),width)
    pos=np.arange(width.sum())-np.repeat(np.cumsum(width)-width,width)
    return coord,pos


def pack(codes,width):
    coord,pos=bit_layout(width)
    return np.packbits(((codes[:,coord]>>pos)&1).astype('u1'),axis=1,bitorder='little')


def unpack(data,width):
    bits=np.unpackbits(data,axis=1,bitorder='little')
    coord,pos=bit_layout(width)
    return np.add.reduceat(bits.astype(np.int64)<<pos,np.cumsum(width,dtype=np.int64)-width,axis=1)


def lattice_steps(rails,width):
    # Exact positive grid spacing in units 2^-16. Constant coordinates need no dither.
    low,high=rails.astype(np.int64)
    denom=(1<<width.astype(np.int64))-1
    span=(high-low)<<(STEP_SHIFT-rows.RAIL_SHIFT)
    return (span+denom-1)//denom


def writer(raw_k,raw_v,basis,width,anchors):
    records=[]
    peg_blob=None
    native_rails=None
    vmax=0.
    for start,count in [(0,COLD_ROWS)]+[(COLD_ROWS+128*i,128) for i in range(3)]:
        raw=raw_k[start:start+count]
        decoded=pr.prior.decode(raw)
        if start==0:
            peg_blob=padded((anchors@decoded[0]).astype('<f8').tobytes())
        pegs=np.frombuffer(peg_blob,dtype='<f8',count=8).reshape(2,4)
        # The cold proposal uses one standalone raw pass before the encode pass.
        # Appended 128-row runs fit a single raw buffer.
        rank=np.einsum('phd,td->pht',anchors,decoded,optimize=True)
        rank=(rank-pegs[:,:,None])/math.sqrt(128)
        rank[:,0]+=math.log(2)
        claim=COLD_HIGH if not start else SEAL_HIGH
        selected=[np.sort(np.argsort(-scores.max(0),kind='stable')[:claim]) for scores in rank]
        rank_blobs=[padded(s.astype('<u2').tobytes()) for s in selected]  # IDs are run-local
        selected_bits=np.zeros((2,count),dtype=bool)
        for phase in range(2):
            selected_bits[phase,selected[phase]]=True
        x=phys.project_keys(decoded,basis)
        lo,hi=phys.directed_extent(x)
        page_blob=np.stack((lo,hi),axis=1).astype('<i2').tobytes()
        parts=[bytearray(),bytearray()]
        for j in range(count//128):
            sl=slice(j*128,(j+1)*128)
            rails=np.stack((lo[j],hi[j]))
            step=lattice_steps(rails,width)
            low=rails[0].astype(np.int64)<<(rows.K_SHIFT+rows.B_SHIFT-rows.RAIL_SHIFT)
            unit=step<<(rows.K_SHIFT+rows.B_SHIFT-STEP_SHIFT)
            numerator=x[sl]-low
            assert 0<=numerator.min() and int(numerator.max())<2**48
            floor=numerator//np.maximum(unit,1)
            remainder=numerator-floor*np.maximum(unit,1)
            assert int(remainder.max())<(1<<63)//UCOUNT
            frac=(remainder*UCOUNT)//np.maximum(unit,1)
            u=random_words(start//128+j,SEED)
            c=floor+(frac+u>=UCOUNT)
            assert np.all((0<=c)&(c<(1<<width.astype(np.int64))))
            data=pack(c,width)
            for phase in range(2):
                parts[phase].extend(data[~selected_bits[phase,sl]].tobytes())
        runs=[padded(bytes(b)) for b in parts]
        new=np.stack((decoded.min(0),decoded.max(0)))
        native_rails=new if native_rails is None else np.stack((np.minimum(native_rails[0],new[0]),
                                                               np.maximum(native_rails[1],new[1])))
        native_blob=((native_rails.astype('f4').view('u4')>>16).astype('<u2')).tobytes()
        val=pr.prior.decode(raw_v[start:start+count])
        vmax=max(vmax,float(iv.norm_bounds(val)[1].max()))
        norm=padded(np.array([vmax],dtype='<f8').tobytes())
        info=np.array([start,count,claim,len(page_blob),*(len(b) for b in rank_blobs),*(len(b) for b in runs),SEED],dtype='<u8')
        records.append(dict(descriptor=padded(info.tobytes()),ranks=rank_blobs,rails=page_blob,codes=runs,
                            native=native_blob,norm=norm,pegs=peg_blob if start==0 else None))
    return records


def raw_subset(q,k,ids,m,n):
    order=np.r_[ids,np.arange(m,n)]
    original=k[order]
    key=pr.prior.decode(original)
    dots=np.concatenate([b for _,b in iv.iter_bf16_dots(q,key)],axis=1)
    piv=dots.argmax(1)
    actual=dots[np.arange(len(q)),piv]
    score=q@key.T/math.sqrt(128)
    nominal=np.exp(score-score[np.arange(len(q)),piv,None])
    low,high=iv.exp_bounds(*iv.shifted_dot_bounds(dots,actual,128))
    pivot_low=iv.scores(q,key[piv])[0].diagonal()
    return dict(ends=(low,np.minimum(high,1.)),nominal=nominal,winners=order[piv],
                pivot_low=pivot_low,exact_dots=actual,raw_ids=order,raw=original)


def obtain_ids(runs,phase):
    ids=[]
    for rec in runs:
        start,_,claimed=map(int,np.frombuffer(rec['descriptor'],dtype='<u8')[:3])
        a=np.frombuffer(rec['ranks'][phase],dtype='<u2',count=claimed).astype(int)
        assert np.all(np.diff(a)>0)
        ids.append(start+a)
    return np.concatenate(ids)


def upper(q,basis_blob,width_blob,runs,phase,piv):
    integer=np.frombuffer(basis_blob,dtype='<i2').reshape(128,128).astype(np.int64)
    b=integer.astype(float)*2.**-rows.B_SHIFT
    width=np.frombuffer(width_blob,dtype='u1')
    query=phys.checked_lattice(q,rows.Q_SHIFT,'query')
    try:
        proposal=np.linalg.solve(b.T,q.T).T
    except np.linalg.LinAlgError as exc:
        raise phys.ReaderDomainError('singular projection bank') from exc
    c=phys.checked_lattice(proposal,rows.COEF_SHIFT,'coefficient',rounded=True)
    phys.require_domain(phys.peak_abs(c)*phys.row_l1(integer.T)<2**63,'coefficient reconstruction budget')
    cq=c.astype(float)*2.**-rows.COEF_SHIFT
    reconstructed=c@integer
    phys.require_domain(phys.peak_abs(query)+phys.peak_abs(reconstructed)<2**63,'query remainder budget')
    remain=(query-reconstructed).astype(float)*2.**-rows.Q_SHIFT
    phys.require_domain(phys.peak_abs(query-reconstructed)<2**53,'inexact binary64 query remainder')
    nr=pr.prior.decode(np.frombuffer(runs[-1]['native'],dtype='<u2').reshape(2,128))
    tiny=iv.box_scores(remain,nr[:1],nr[1:])[1][1][:,0]
    # One event prices the entire fixed mass and a separate event prices the
    # weight at its (unknown, data-fixed) largest row.
    z=float(iv.sqrt_upper(gate.float_up(2*gate.ln_bounds(F(800))[1])))
    first=[];second=[];challenge=[];max_row=[]
    code_seen=0
    for rec in runs:
        desc=np.frombuffer(rec['descriptor'],dtype='<u8')
        start,count,claimed=map(int,desc[:3])
        dither_seed=int(desc[8])
        hids=np.frombuffer(rec['ranks'][phase],dtype='<u2',count=claimed)
        keep=np.ones(count,dtype=bool)
        keep[hids]=False
        stream=np.frombuffer(rec['codes'][phase],dtype='u1',count=(count-claimed)*(BITS//8)).reshape(-1,BITS//8)
        rails=np.frombuffer(rec['rails'],dtype='<i2').reshape(-1,2,128)
        cursor=0
        for j,r in enumerate(rails):
            select=keep[j*128:(j+1)*128]
            length=int(select.sum())
            if not length:
                continue
            code=unpack(stream[cursor:cursor+length],width)
            cursor+=length
            step_int=lattice_steps(r,width)
            step=np.ldexp(step_int.astype(float),-STEP_SHIFT)
            u=random_words(start//128+j,dither_seed)[select]
            # Exact binary64 decode of a dyadic score proposal. Dot products use
            # outward intervals. The equal-lattice remainder can contribute at most one dither bin.
            k0=r[0].astype(np.int64)<<(STEP_SHIFT+17-rows.RAIL_SHIFT)
            delta=2*UCOUNT*code+(UCOUNT-1)-2*u
            phys.require_domain(phys.peak_abs(k0)+phys.peak_abs(step_int)*phys.peak_abs(delta)<2**53,
                                'inexact published cell decode')
            decoded=np.ldexp((k0+step_int*delta).astype(float),-(STEP_SHIFT+17))
            sc=iv.scores(cq,decoded)[1]
            avec=iv.up(np.abs(cq)*step)
            rounded=iv.up(iv.positive_sum_bounds(avec)[1]*iv._inverse_sqrt_bounds(128)[1]/UCOUNT)
            vh=iv.up(iv.positive_sum_bounds(iv.up(avec**2))[1]/(12*128))
            sh=iv.up(iv.up(iv.up(sc+tiny[:,None])+rounded[:,None])-piv[:,None])
            e=iv.exp_bounds(sh,sh)[1]
            p=iv.up(z*iv.sqrt_upper(vh))
            # eval f(p)=exp(p)-1-p with a lower p endpoint at this same represented scalar
            ep=iv.exp_bounds(p,p)[1]
            penalty=iv.up(iv.up(ep-1.)-p)
            first.append(iv.positive_sum_bounds(e)[1])
            second.append(iv.up(vh*iv.positive_sum_bounds(iv.up(e**2))[1]))
            challenge.append(iv.up(e.max(1)*np.maximum(0.,penalty)))
            max_row.append(iv.up(e.max(1)*ep))
        assert cursor==count-claimed
        code_seen+=cursor
    mass=iv.positive_sum_bounds(np.stack(first,axis=1))[1]
    sd=iv.up(z*iv.sqrt_upper(iv.positive_sum_bounds(np.stack(second,axis=1))[1]))
    mx=np.max(challenge,axis=0)
    result=iv.up(iv.up(mass+sd)+mx)
    phys.require_domain(np.all(np.isfinite(result)),'nonfinite residual upper')
    return result,dict(decoded_sum=mass.tolist(),spread_charge=sd.tolist(),largest_charge=mx.tolist(),
                       largest_individual_cap=np.max(max_row,axis=0).tolist(),row_codes=code_seen,z_upper=z)


def eligible_upper(q,basis_blob,width_blob,runs,phase,piv):
    try:
        return upper(q,basis_blob,width_blob,runs,phase,piv)
    except (phys.ReaderDomainError,ValueError,ArithmeticError) as exc:
        # The paid raw rows remain cached for exact dense completion.
        return None,dict(reason='projection-domain',detail=str(exc))


def issue(q,store,ids,m,n,chosen,B,seed,vmax):
    # The complement bound is relative to the paid pivot. Below one it also
    # certifies that no larger original pivot was missed, on the same event.
    empty=dict(issued=False,stops=[],checks=[],values=None,words=None)
    if B is None:
        return empty|dict(reason='projection-domain')
    if not np.isfinite(vmax) or vmax<=0:
        return empty|dict(reason='zero-or-unavailable-pool-norm')
    if np.any(~np.isfinite(B)) or np.any(B<0):
        return empty|dict(reason='invalid-ordinary-bound')
    if np.any(B>=1):
        return empty|dict(reason='pivot')
    lo,hi=issuer.glo,issuer.ghi
    wl,wu=chosen['ends']
    nom=chosen['nominal']
    num=len(ids)
    vs=store
    tail=nom[:,num:]
    ticks=tail.sum(1),tail@vs.tail
    # This reference guard needs positive energy in known operands. The exact
    # suffix supplies an eligibility check before touching the original tape.
    suffix_energy=gate.positive_lo(iv.norm_bounds(vs.tail)[0]**2)
    if np.any(iv.positive_sum_bounds(gate.positive_lo(wl[:,num:]*suffix_energy))[0]<=0):
        return empty|dict(reason='unavailable-known-mass-or-energy')
    if m<=0 or m%PAGESIZE!=0:
        return empty|dict(reason='unsupported-original-tape-size')
    vnorm=max(vmax,float(iv.norm_bounds(vs.tail)[1].max()))
    rl,ru=iv.positive_sum_bounds(wl)[0],iv.positive_sum_bounds(wu)[1]
    if np.any(B>.05*ru*vnorm/vmax):
        return empty|dict(reason='ordinary')
    marks,states,visits=approx.acquired_tape(m,ids,seed)
    pl,pu=issuer.entry_bounds(wl[:,:num],wu[:,:num],marks)
    hl,hu=np.searchsorted(-lo,-wu[:,:num]),np.searchsorted(-hi,-wl[:,:num])
    anchor=[None]*len(q)
    found={}
    for j in range(len(lo)):
        for h in range(len(q)):
            if h in found:
                continue
            hit=pu[h]<=j
            if not np.array_equal(hit,pl[h]<=j):
                return empty|dict(reason='ambiguous-hit')
            ii=np.flatnonzero(hit);hot=hu[h,ii]<=j
            if not np.array_equal(hot,hl[h,ii]<=j) or not np.array_equal(pu[h,ii],pl[h,ii]):
                return empty|dict(reason='ambiguous-stage')
            value=vs.rows(ids[ii])
            x=issuer.emitted(h,j,ticks,nom[h,ii],value,hot)
            known=(np.r_[wl[h,num:],wl[h,ii[hot]]],np.r_[wu[h,num:],wu[h,ii[hot]]])
            known_values=np.vstack((vs.tail,value[hot]))
            known_d=gate.pslo(known[0])
            known_energy=gate.pslo(gate.positive_lo(known[0]*
                                                   gate.positive_lo(iv.norm_bounds(known_values)[0]**2)))
            if known_d<=0 or known_energy<=0 or not np.isfinite(x).all():
                return empty|dict(reason='unavailable-known-mass-or-energy')
            if (anchor[h] is None and F(known_d)<20*F(float(hi[j]))
                    and F(gate.pshi(known[1]))>=20*F(float(lo[j]))):
                return empty|dict(reason='indeterminate-retained-anchor')
            check,anchor[h]=gate.check(j,(lo,hi),vmax,known,known_values,
                                       value[~hot],pu[h,ii[~hot]],marks[ii[~hot]],x,anchor[h])
            allow=approx.allowed_mass(check,x,vmax,(float(rl[h]),float(ru[h])),vnorm)
            if allow>=F(float(B[h])):
                retained=float(gate.positive_lo(gate.pslo(wl[h,ii[hot]])+gate.positive_lo(lo[j]*np.count_nonzero(~hot))))
                cap=approx.omission_bounds(float(B[h]),j,lo,hi,retained)
                found[h]=(j,x,dict(ordinary_allowance_lower=approx.float_lower(allow),**cap))
        if len(found)==len(q):
            break
    if len(found)!=len(q):
        return empty|dict(reason='grid',partial_stops=[found[h][0] if h in found else None for h in range(len(q))])
    return dict(issued=True,reason=None,stops=[found[h][0] for h in range(len(q))],clock_states=states,clock_visits=visits,
                words=np.stack([found[h][1] for h in range(len(q))]),checks=[found[h][2] for h in range(len(q))],
                values=(len(vs.stored)+n-m)*256)


def bf16(values):
    f=values.astype('<f4')
    unsigned=f.view('<u4')
    assert np.array_equal(f,values) and np.all((unsigned&65535)==0)
    return (unsigned>>16).astype('<u2')


def complete(q,k,v,m,chosen,store,side_B):
    """Read just the remaining native row addresses, then use the dense certificate."""
    n=len(k)
    kk=np.empty_like(k)
    kid=chosen['raw_ids']
    kk[kid]=chosen['raw']
    missing=np.ones(n,dtype=bool);missing[kid]=False
    kk[missing]=k[missing]
    vv=np.empty_like(v)
    have=np.array(sorted(store.stored),dtype=int)
    if len(have):
        vv[have]=bf16(np.stack([store.stored[i] for i in have]))
    vv[m:]=bf16(store.tail)
    v_missing=np.zeros(n,dtype=bool);v_missing[:m]=True;v_missing[have]=False
    vv[v_missing]=v[v_missing]
    words,bounds=dense_words(q,pr.prior.decode(kk),pr.prior.decode(vv),iv,gate)
    return dict(output_FP32_sha256=sha(words.astype('<f4').tobytes()),directed_RMS_bounds=bounds,
        K_B=n*256+side_B,V_B=n*256,norm_B=128,sunk_index_B=side_B,
        earlier_raw_K_B=len(kid)*256,earlier_raw_V_B=(len(have)+n-m)*256,
        remaining_raw_K_B=int(missing.sum())*256,remaining_raw_V_B=int(v_missing.sum())*256)


def audit(q,k,v,ids,m,n,seed,B,state,chosen,individual):
    mask=np.full(n,False);mask[ids]=True;mask[m:]=True
    key=pr.prior.decode(k);value=pr.prior.decode(v)
    dots=np.concatenate([b for _,b in iv.iter_bf16_dots(q,key)],axis=1)
    assert np.array_equal(dots.max(1),chosen['exact_dots'])
    wl,wu=iv.exp_bounds(*iv.shifted_dot_bounds(dots,dots.max(1),128))
    obs=iv.positive_sum_bounds(wu[:,~mask])[1]
    assert np.all(obs<=B)
    assert np.all(wu[:,~mask].max(1)<=individual)
    marks=pr.ref.ClockForest(pr.ref.dyadic_roots(m),seed).complete(m)
    pl,pu=issuer.entry_bounds(wl[:,:m],wu[:,:m],marks)
    lo,hi=issuer.glo,issuer.ghi
    normlower=gate.positive_lo(iv.norm_bounds(value)[0]**2)
    for h,j in enumerate(state['stops']):
        assert np.array_equal(pl[h]<=j,pu[h]<=j)
        missing=(pu[h]<=j)&~mask[:m]
        ht=iv.positive_sum_bounds(np.maximum(wu[h,:m][missing],hi[j]))[1] if missing.any() else 0.
        x=state['words'][h]
        rr=gate.vector_sum(wl[h],wu[h],iv.down(value-x),iv.up(value-x))
        rms=gate.upper_ratio(float(gate.box_norm(*rr)),gate.pslo(wl[h]),gate.pslo(gate.positive_lo(wl[h]*normlower)))
        check=state['checks'][h]
        assert ht<=check['HT_upper'] and missing.sum()<=check['count_upper'] and rms<.05
        check.update(observed_HT_upper=float(ht),observed_missed_count=int(missing.sum()),
                     observed_heavy_missed=int((missing&(wl[h,:m]>=hi[j])).sum()),
                     no_missed_heavy_certified=bool(individual[h]<lo[j]),
                     original_word_RMS_upper=rms,word_sha256=sha(x.astype('<f4').tobytes()))
    return dict(actual_ordinary_upper=obs.tolist(),largest_unseen_weight_upper=wu[:,~mask].max(1).tolist(),
                missed_above_2pow18=(wl[:,~mask]>=2.**-18).sum(1).tolist())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for arg in ('repo','raw','out'):
        ap.add_argument(arg,type=Path)
    ap.add_argument('--recent-runs',type=int,choices=(0,3),default=3)
    a=ap.parse_args()
    assert __debug__
    setup(a.repo)
    archive=a.raw/'pg19-65536/layer_17.npz'
    assert pr.prior.digest(archive)==pr.prior.TEST_SHA
    basis,width,anchors=fit(a.raw)
    bb=basis.tobytes();wb=width.tobytes()
    with np.load(archive,allow_pickle=False) as r:
        k,v=r['k'][:,0],r['v'][:,0];q=pr.prior.decode(r['q'][:,:4]);pos=r['query_positions']
    records=writer(k,v,basis,width,anchors)
    data=dict(archive_sha256=pr.prior.TEST_SHA,basis_sha256=sha(bb),widths=width.tolist(),
              rng='Philox(seed,page) uint16 grid, full ideal independence assumed in confidence theorem',
              randomness=dict(replay='fixed Philox seed and regenerated digits, no physical dither-tape fetch',
                              theorem='ideal shared public iid 16-bit digits, independent of fixed operands and original marks',
                              materialized_tape_bytes_per_row=256),
              code_seed=SEED,recent_runs_policy=a.recent_runs,
              calibration={z:pr.prior.digest(a.raw/z/'layer_17.npz') for z in rows.CAL},
              provider_anchors_B=anchors.nbytes,anchors_sha256=sha(anchors.astype('<f8').tobytes()),
              publisher_runs=[],endpoints=[])
    for r in records:
        start,count,claim=map(int,np.frombuffer(r['descriptor'],dtype='<u8')[:3])
        ledger=dict(raw_input_B=(2 if not start else 1)*count*256,new_raw_backing_B=count*256,
                    codes_B=sum(map(len,r['codes'])),rank_B=sum(map(len,r['ranks'])),rails_B=len(r['rails']),
                    descriptor_B=len(r['descriptor']),native_rails_write_B=len(r['native']),
                    static_basis_width_anchor_B=(len(bb)+len(wb)+anchors.nbytes) if not start else 0,
                    persisted_row_zero_pegs_write_B=len(r['pegs']) if not start else 0,
                    row_zero_pegs_read_B=128 if start else 0,
                    reload_basis_width_anchor_B_if_not_resident=len(bb)+len(wb)+anchors.nbytes,
                    global_rails_read_B=len(r['native']) if start else 0,
                    anchor_products_per_row=2*4*128,projection_products_per_row=128*128,
                    generated_uniforms_per_row=128,ideal_tape_matched_full_raw_write_B=count*256,
                    common_value_norm_write_B=len(r['norm']),
                    common_value_norm_input_B=count*256,
                    common_previous_norm_read_B=128 if start else 0)
        data['publisher_runs'].append(dict(start=start,count=count,claimed_per_phase=claim,**ledger,
                                         code_sha256=[sha(b) for b in r['codes']],ranks_sha256=[sha(b) for b in r['ranks']]))
    for phase,off in enumerate((0,383)):
        runs=records[:1 if not off else 4]
        frozen=runs[:max(1,len(runs)-a.recent_runs)]
        raw_recent=np.concatenate([np.arange(int(np.frombuffer(r['descriptor'],dtype='<u8')[0]),int(np.frombuffer(r['descriptor'],dtype='<u8')[0])+128) for r in runs[len(frozen):]]) if len(frozen)<len(runs) else np.empty(0,dtype=int)
        ids=np.r_[obtain_ids(frozen,phase),raw_recent]
        n=int(pos[off])+1;m=(n-64)//128*128
        assert n-1==POSITIONS[phase] and m==sum(int(np.frombuffer(r['descriptor'],dtype='<u8')[1]) for r in runs)
        seed=pr.ref.seed_for(('smollm3','pg19',65536,17,0,n-1),0)
        vmax=float(np.frombuffer(runs[-1]['norm'],dtype='<f8')[0])
        state=raw_subset(q[off],k[:n],ids,m,n)
        B,control=eligible_upper(q[off],bb,wb,frozen,phase,state['pivot_low'])
        side=dict(code_B=sum(len(r['codes'][phase]) for r in frozen),rank_B=sum(len(r['ranks'][phase]) for r in frozen),
                  rails_B=sum(len(r['rails']) for r in frozen),descriptor_B=sum(len(r['descriptor']) for r in runs),
                  bank_B=len(bb)+len(wb)+len(runs[-1]['native']))
        sideB=sum(side.values());keyB=(len(ids)+n-m)*256
        result=dict(offset=off,pool=m,n=n,selected=len(ids),pivots=state['winners'].tolist(),
                    mass_cap=None if B is None else B.tolist(),
                    side=side,side_B=sideB,direct_K_B=keyB,query_K_B=keyB+sideB,components=control,
                    split_K_B=3609984 if not off else 3418240,split_V_B=148224 if not off else 97536,norm_B=128,
                    recent_raw_rows=len(raw_recent),
                    public_iid_tape_result=dict(distinct_row_digits=control.get('row_codes',0)*128,
                        added_fetch_B_if_materialized=control.get('row_codes',0)*256))
        value_store=issuer.ValueStore(v[:n],m)
        out=issue(q[off],value_store,ids,m,n,state,B,seed,vmax)
        if out['issued']:
            result['validation']=audit(q[off],k[:n],v[:n],ids,m,n,seed,B,out,state,control['largest_individual_cap'])
            result['output_sha256']=sha(out['words'].astype('<f4').tobytes())
            result['split_joint_margin_B']=result['split_K_B']+result['split_V_B']-result['query_K_B']-out['values']
        else:
            result['fallback']=complete(q[off],k[:n],v[:n],m,state,value_store,sideB)
        out.pop('words')
        result['issuer']=out
        if not phase and B is not None:
            # A deliberately coarsened, still valid upper bound exercises the exact fallback.
            control_store=issuer.ValueStore(v[:n],m)
            extra=issue(q[off],control_store,ids,m,n,state,iv.up(2*B),seed,vmax)
            assert not extra['issued']
            result['double_bound_control']=dict(reason=extra['reason'],
                                                **complete(q[off],k[:n],v[:n],m,state,control_store,sideB))
        data['endpoints'].append(result)
        print(off,result['query_K_B'],out['values'],out['stops'],result.get('split_joint_margin_B'),flush=True)
    with a.out.open('x') as f:
        json.dump(data,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')


if __name__=='__main__':
    main()
