"""Finite equality, correlation, clipping, cold-line and zero-energy controls."""
import argparse
from fractions import Fraction as F
import importlib.util
from itertools import product
import math
from pathlib import Path
import sys

import numpy as np

from common import (DIM, HERE, ROW, SUBJECT, T, UNIT, Tickets, decode, digest, dumps, grid, ids_hash,
                    integer_dot, native_word, read_layer)
from probability import fp_nearest
from static_wire import decode_bounds, radius, wire_set

sys.path.insert(0,str(SUBJECT))
import adaptive_closure as final_adaptive
import closure as old_static
import geometry as author_geometry
import packing as author_packing
import progressive as author_progressive
import replay as author_replay


def orig(path):
    spec=importlib.util.spec_from_file_location("original_"+path.stem,path)
    m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
    return m


def comparison_boundary():
    tiny=Tickets(-53).point(1)
    assert tiny[0]==T-1
    received=author_replay.TicketGrid(-53)._positive_floor(1)
    assert received==T-1 and math.exp(-2.**-53/math.sqrt(128))==1
    target=F(1,3);z=F(0)
    for j in range(100):
        z+=2*target**(2*j+1)/(2*j+1)
    rema=2*target**201/(201*(1-target**2))
    k=math.isqrt(128*(1<<240));rlo,rhi=F(k,1<<120),F(k+1,1<<120)
    g=int((1<<60)*rlo*z)
    assert int((1<<60)*rhi*(z+rema))==g
    independent=Tickets(-60);audit=author_replay.TicketGrid(-60)
    near=[independent.point(g+i)[0] for i in (0,1)]
    assert near==[T//2,T//2-1] and near==[audit._positive_floor(g+i) for i in (0,1)]
    return {"tiny_positive_gap_floor":received,"binary64_rounded_floor":T,
            "half_mass_neighbor_gaps":[g,g+1],"nearby_floor_ticks":near,
            "flat_tau8_largest_integer_hit":T//8,"integer_above_boundary":T//8+1}


def shared():
    den=8
    coarse=[(4,1),(3,5),(0,3),(2,0)]
    fine=[(2,1),(2,3),(0,2),(1,0)]
    true=[(1,1),(0,1),(0,1),(1,0)]
    page=keys=vals=overlap=0
    for marks in product(range(1,den+1),repeat=4):
        read=any(u<=max(c) for u,c in zip(marks,coarse));page+=read
        for u,c,f,t in zip(marks,coarse,fine,true):
            assert c[0]>=f[0]>=t[0] and c[1]>=f[1]>=t[1]
            take=read and u<=max(f)
            keys+=take
            got=take and u<=max(t)
            vals+=got
            assert got==(u<=max(t))
        overlap+=marks[0]<=1
    D=den**4
    assert F(page,D)==1-math.prod(F(den-max(c),den) for c in coarse)
    assert F(keys,D)==sum(F(max(c),den) for c in fine)
    assert F(vals,D)==sum(F(max(c),den) for c in true)
    assert F(overlap,D)==F(1,8)<1-(1-F(1,8))**2
    tape=[8,2,8,8]
    assert [i for i,u in enumerate(tape) if u<=max(fine[i])]==[1]
    assert not any(u<=max(x) for u,x in zip(tape,true))
    later=[8,4,8,8]
    assert any(u<=max(x) for u,x in zip(later,coarse)) and not any(u<=max(x) for u,x in zip(later,fine))
    # One proposal enumerated by integer sub-tickets. The no-hit self-loop is eliminated.
    caps,truth=[4,3,1],[1,2,1]
    c=sum(caps);row=0
    atoms=[(i,j) for i,k in enumerate(caps) for j in range(1,k+1)]
    other_accept=sum(i!=row and j<=truth[i] for i,j in atoms)
    redo=sum(i!=row and j>truth[i] for i,j in atoms)
    seen_before_two=1-(F(other_accept,c)/(1-F(redo,c)))**2
    assert seen_before_two==1-F(3,7)**2 and seen_before_two!=1-F(3,4)**2
    return {"tapes":D,"tapes_requiring_page":page,"aggregate_raw_keys":keys,"aggregate_values":vals,
            "shared_row_union":str(F(overlap,D)),"independent_head_counterfactual":str(1-F(7,8)**2),
            "fine_rejects_original_key_tape":tape,"coarse_page_only_tape":later,
            "categorical_probability_original_key_before_two_accepts":str(seen_before_two)}


def geometry():
    # Smallest BF16 lattice with signed zero, constant axes, true midpoint rows, and 2 equal variances.
    row=np.arange(256)[:,None];col=np.arange(DIM)[None,:]
    ticks=(row+3*col)%31-15
    ticks[:,0]=ticks[:,1];ticks[:,7]=0
    native=np.array([native_word(int(v)) for v in ticks.flat],dtype="<u2").reshape(ticks.shape)
    native[np.arange(0,256,3),7]=0x8000
    assert grid(native)==-133 and np.array_equal(decode(native,-133),ticks)
    q=np.array([((np.arange(DIM)%11)-5),np.zeros(DIM)],dtype=np.int64)
    dense=integer_dot(ticks,q)
    checked=0
    for name,fields,_,_ in wire_set(native):
        layout,bits=name.split("-")[:2]
        order,_=author_geometry.leaf_order(ticks,layout)
        their=author_geometry.build(native,order,int(bits),layout)
        if name.endswith("-cell"):
            their=author_geometry.Packed({k:v for k,v in their.buffers.items() if k not in ("radius_shifts","radii")})
        assert their.buffers==fields
        ug,u=author_geometry.read_bounds(their,q,-133)
        v,vg,port=decode_bounds(fields,q,-133,all_words=native)
        assert ug==vg==-133 and np.all(u==v) and np.all(u>=dense)
        assert port.charged==sum(map(len,fields.values()))
        checked+=u.size
    r=np.array([[131071,1],[131070,1024],[0,0]],dtype=np.int64)
    s,a=radius(r);s2,b=author_geometry.radii(r)
    assert s==s2 and np.array_equal(a,b) and s>0
    mids=[fp_nearest(1,1<<150),fp_nearest(-1,1<<150),fp_nearest(3,1<<150),
          fp_nearest((1<<24)+1,1<<24),fp_nearest(-((1<<24)+3),1<<24)]
    assert mids==[0,0,2,0x3f800000,0xbf800002]
    mixed=np.array([1,0x7f7f],dtype="<u2")
    try:
        author_geometry.integers(mixed,author_geometry.native_grid(mixed))
    except AssertionError:
        range_guard=True
    else:
        raise AssertionError("finite mixed extreme must exceed this capture-specific native width")
    return {"original_row_head_cap_checks":checked,"smallest_native_unit_exponent":-133,
            "scalar_radius_shift":s,"scalar_radius_words":a.tolist(),"nearest_even_canonical_zero_boundary_FP32":mids,
            "extreme_dynamic_range_rejected":range_guard}


def fixture(rare,amended):
    n=192;p=128
    k=np.zeros((n,DIM),dtype="<u2");v=np.zeros_like(k)
    qwords=np.zeros((2,DIM),dtype="<u2")
    if rare:
        k[:,1]=native_word(1<<133)  # orthogonal common offset keeps both key portions on compact nonzero grids
        k[-1,0]=native_word(512<<133)
        qwords[:,0]=native_word(1<<133)
        v[0,0]=native_word(1<<133)
    qg=grid(qwords);q=decode(qwords,qg);eg=grid(k)
    sg=qg+eg;physical=integer_dot(decode(k,eg),q);maximum=physical.max(axis=0)
    num=Tickets(sg);t=num.floors(physical,maximum)
    assert sum(int(s>0 and np.any(a & 0x7fff)) for s,a in zip(t[:,0],v))==0
    if rare:
        assert all(max(col)==T for col in t.T) and t[0,0]==0
        weight_upper=num.point(int(maximum[0])-int(physical[0,0]))[2]
        e=math.isqrt((weight_upper*10**24-1)//UNIT)+1
        assert 0<e<50_000_000_000
    else:
        e=0
    seen=np.zeros(n,dtype=bool);seen[p:]=True
    lower=t;upper=np.minimum(T,t+1)
    ncode=old_static.low_grid_words(v)
    from weights import weight_units
    norm=np.array([weight_units(z) for z in np.frombuffer(ncode,"<u2",count=n)],dtype=object)
    try:
        old_static.truncate_head(k,eg,q,maximum,author_replay.TicketGrid(sg),seen,lower,upper,norm,p,0)
    except AssertionError as exc:
        static_result=str(exc)
    else:
        raise AssertionError("preserved original static fixture cannot prove positive lower energy")
    w=author_progressive.Writer()
    for _ in range(n):w.append(k)
    pk=author_packing.Packets(w);layout=pk.layout();raw=w.receipt()["resident_index_B"]
    inputs=("RMS_value",False,pk,layout,raw,k,v,q,grid(k[p:]),qg,[old_static.low_grid_words(v[:p])])
    archive=orig(HERE/"original/adaptive_closure.py")
    try:
        archive.execute(*inputs)
    except IndexError as exc:
        old_error=str(exc)
    else:
        raise AssertionError("preserved initial adaptive reader must exhaust its rank queue")
    rec={"native_rows":n,"pool":p,"true_RMS_positive":rare,"all_nonzero_value_rows_have_zero_lower_weight":True,
         "original_static_failure":static_result,"original_adaptive_failure":old_error,
         "independent_zero_word_error_upper_times_1e12":e}
    if amended:
        heads,stats,_,_=final_adaptive.execute(*inputs)
        assert all(np.all(x==0) for _,x,_ in heads)
        assert stats["original_K_B"]==stats["original_V_B"]==ROW*n
        assert stats["value_norm_metadata_B"]==2*p
        assert stats["cold_index_and_original_KV_B"]==2*ROW*n+2*p+stats["score_index_B"]
        rec["amended_all_KV_plus_index_B"]=stats["cold_index_and_original_KV_B"]
        rec["amended_K_B"]=stats["original_K_B"];rec["amended_V_B"]=stats["original_V_B"]
    return rec

def zero_pool_boundary():
    initial=orig(HERE/"original/geometry-initial.py")
    frozen=orig(HERE/"original/geometry-zero-grid.py")
    z=np.zeros((128,DIM),dtype="<u2")
    q=np.zeros((2,DIM),dtype=np.int64);q[:,0]=1
    one=z.copy();one[:,0]=0x3f80
    ids=np.arange(128,dtype="<u4")
    assert initial.native_grid(z)==-133 and frozen.native_grid(z)==127
    inverse={}
    errors={}
    for bits in (0,2,4):
        early=initial.build(one,ids,bits,"time")
        try:
            initial.read_bounds(early,q,initial.native_grid(z))
        except (AssertionError,OverflowError) as exc:
            old_error=type(exc).__name__
        else:
            raise AssertionError("initial zero-only tail forced the finest grid")
        e,u=frozen.read_bounds(frozen.build(one,ids,bits,"time"),q,frozen.native_grid(z))
        assert e==0 and np.all(u==1)
        inverse[str(bits)]=old_error
        zero=frozen.build(z,ids,bits,"time")
        try:
            frozen.read_bounds(zero,q,frozen.native_grid(one[:64]))
        except OverflowError as exc:
            errors[str(bits)]=str(exc)
        else:
            raise AssertionError("frozen static multiplication should reject 2**127")
        checked,eg,_=decode_bounds(zero.buffers,q,0,all_words=z)
        assert eg==0 and not np.any(checked)
    k=np.concatenate((z,one[:64]));v=np.zeros_like(k);v[:,0]=0x3f80
    writer=author_progressive.Writer()
    for _ in range(len(k)):writer.append(k)
    packets=author_packing.Packets(writer);layout=packets.layout();raw=writer.receipt()["resident_index_B"]
    branches={}
    for eager in (False,True):
        read=author_progressive.Reader(packets,q,0,eager)
        src,m,steps=author_progressive.prepare(read,k)
        assert m.tolist()==[1,1] and src.seen.sum()==64
        for kind in final_adaptive.KINDS:
            heads,stats,_,_=final_adaptive.execute(kind,eager,packets,layout,raw,k,v,q,0,0,[old_static.low_grid_words(v[:128])])
            assert all(int(x[0])==0x3f800000 and not np.any(x[1:]) for _,x,_ in heads)
            branches[f"{'eager' if eager else 'lazy'}-{kind}"]=stats["cold_index_and_original_KV_B"]
    return {"initial_zero_tail_static_failure_classes":inverse,
            "frozen_zero_pool_static_OverflowError_by_width":errors,"exact_true_pool_dots":0,"rescale_integer":1<<127,
            "progressive_maximum":[1,1],"progressive_original_keys_after_max":64,"adaptive_cold_B":branches}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--amended",action="store_true",help="Also verify final adaptive terminal correction")
    a=p.parse_args()
    dumps(a.output,{"equality":comparison_boundary(),"shared_marks":shared(),"geometry":geometry(),
                    "zero_values":fixture(False,a.amended),"positive_rare":fixture(True,a.amended),
                    "static_zero_pool":zero_pool_boundary()})
