"""Independent GF power / lookup-table reduction, Fourier projections and native geometry checks.

The sole production numerical helper here constructs the same integer ceilings and is
checked against a separate scalar lower margin. The second-moment test uses the
PCG64 reproduction seed and recomputes its pair kernel. It has no role in the paid run.
"""
import argparse
import ctypes
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np
import finite_field_review as field


def gf_mul(a,b):
    a=np.asarray(a,dtype=np.uint32).copy()
    b=np.asarray(b,dtype=np.uint32).copy()
    z=np.zeros_like(a)
    for _ in range(32):
        z ^= np.where((b & 1)!=0,a,np.uint32(0))
        high=(a>>31).astype(bool)
        a = (a<<1)^np.where(high,np.uint32(141),np.uint32(0))
        b >>= 1
    return z


def make_power(n):
    t=np.arange(n,dtype=np.uint32)
    p=np.ones(n,dtype=np.uint32)
    out=[]
    for j in range(12):
        out.append(p)
        if j<11:p=gf_mul(p,t)
    return out


def fields(coeff,powers):
    # Evaluate the degree-11 polynomial by a dot product of powers. For each
    # coefficient, precompute multiplication by all possible bytes in each limb.
    n=len(powers[0])
    out=np.zeros((n,len(coeff)),dtype=np.uint32)
    for j,p in enumerate(powers):
        basis=coeff[:,j].copy()
        for limb in range(4):
            lut=np.zeros((256,len(coeff)),dtype=np.uint32)
            for bit in range(8):
                size=1<<bit
                lut[size:2*size]=lut[:size]^basis
                basis=(basis<<1)^np.where((basis>>31)!=0,np.uint32(141),np.uint32(0))
            out ^= lut[(p>>(8*limb))&255]
    return out


def digits(z):
    ans=np.zeros((len(z),128),dtype=np.int8)
    for j in range(8):
        x=(z[:,:64]>>(3*j))&7
        ans[:,j//4::2]+=(x==0).astype(np.int8)-(x==1).astype(np.int8)
    return ans


def tail_check(v,n,rad):
    # Enumerate integer partitions of an exponent (up to 12) and count the
    # allocation of non-singleton blocks. This differs from the issuer recurrence.
    def moments(k,least,left,groups):
        if k==0:
            if not groups:return F(1)
            occ={}
            for g in groups:occ[g]=occ.get(g,0)+1
            count=math.factorial(left)//math.prod(math.factorial(g) for g in groups)//math.prod(math.factorial(t) for t in occ.values())
            return count*(n*F(v))**len(groups)*F(21,10)**(left-2*len(groups))
        return sum((moments(k-g,g,left,groups+(g,)) for g in range(least,k+1)),F(0))
    mom=[moments(k,2,k,()) for k in range(13)]
    # Use a short search that includes all candidate shifts, verifying the inequality
    # on the rational value of the reported normalized radius.
    best=1.
    for i in range(81):
        shift=F(float(i*.05*math.sqrt(n*v)))
        bound=sum(math.comb(12,r)*mom[r]*shift**(12-r) for r in range(13))
        best=min(best,float(bound/(n*F(rad)+shift)**12))
    assert best<=.002
    return best


def pcg_audit(units,zi,ph,h):
    n=1<<20
    g=np.random.Generator(np.random.PCG64(528145+1009*ph+h))
    cdf=np.cumsum(units,dtype=np.uint64)
    total=int(cdf[-1])
    phi=((3+np.cos(2*np.pi*np.arange(4096)/4096))/4)**4
    total_kernel=0.
    for _ in range(n//4096):
        ids=np.searchsorted(cdf,g.integers(total,size=(2,4096),dtype=np.uint64),side='right')
        ii=np.remainder(zi[ids[0]]-zi[ids[1]],4096)
        total_kernel+=math.fsum(np.prod(phi[ii],axis=1))
    m=total_kernel/n
    z=math.log(2000)/(2*n)
    return m,(math.sqrt(m+z)+math.sqrt(z))**2


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    ap=argparse.ArgumentParser()
    for nm in ('repo','raw','dir','out'):ap.add_argument(nm,type=Path)
    args=ap.parse_args()
    sys.path.insert(0,str(args.repo/'scripts'))
    import kv_cert_intervals as iv
    assert field.gcd(field.exponentiate(2,1<<16)^2,field.MODULUS)==1
    assert field.exponentiate(2,1<<32)==2
    n=65536; powers=make_power(n)
    local=Path(__file__).parent
    sys.path.insert(0,str(local/'frozen'))
    import finite_root as producer
    turns=1<<20
    tr=np.arange(turns,dtype=np.int64)
    coslo=np.empty(turns); coshi=np.empty(turns)
    clib=ctypes.CDLL(str(local/'phase.dylib'))
    clib.cos_turns.argtypes=[ctypes.c_uint,ctypes.c_void_p,ctypes.c_void_p]
    clib.cos_turns(turns,coslo.ctypes.data,coshi.ctypes.data)
    si=(turns//4-tr)%turns
    pc,ps=producer.trig(tr,turns)
    cs_err=float(np.max(np.maximum(abs(coslo-pc),abs(coshi-pc))))
    sn_err=float(np.max(np.maximum(abs(coslo[si]-ps),abs(coshi[si]-ps))))
    assert max(cs_err,sn_err)<1e-13
    # Integer turns keep this directed upper independent of any platform libm.
    psi_upper=np.nextafter(3+coshi,np.inf)/4
    psi_upper=np.minimum(1.,np.nextafter(psi_upper*psi_upper,np.inf))
    psi_upper=np.minimum(1.,np.nextafter(psi_upper*psi_upper,np.inf))
    Cimpl=ctypes.CDLL(str(args.dir/'seed.dylib'))
    Cimpl.gen.argtypes=[ctypes.c_void_p,ctypes.c_uint32,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
    with np.load(args.raw/'pg19-65536/layer_17.npz') as z:
        ks=(z['k'][:,0].astype('<u4')<<16).view('<f4').astype(float)
        qbank=(z['q'][[0,-1],:4].astype('<u4')<<16).view('<f4').astype(float)
    output=[]
    omega_sample=[0,1,2,5,11,127,128,1023,3001,6723,16384,32769,40959,55555,65534,65535]
    for ph in range(2):
        paid=json.loads((args.dir/('seal.json' if ph else 'cold.json')).read_text())
        nraw=paid['visible']
        raw=ks[:65024]
        path=args.dir/f'physical-7000-{ph}'
        ids=np.fromfile(path/'rank.bin','<u2').astype(int)
        hid=np.ones(65024,dtype=bool);hid[ids]=False
        xk=raw[hid]
        candidates=[];anchors=[];heads=[]
        for h in range(4):
            buf=(path/f'header{h}.bin').read_bytes()
            ab=np.frombuffer(buf,dtype='<f4',count=128,offset=0).astype(float)
            cb=np.frombuffer(buf,dtype='<f4',count=128,offset=512).astype(float)
            M=np.frombuffer(buf,dtype='<f4',count=16384,offset=1024).astype(float).reshape(128,128)
            lim,tot,sc,nu=struct.unpack_from('<dqid',buf,66560)
            cf=np.frombuffer(buf,'<u4',792,66588).reshape(66,12)
            assert len(buf)==69756 and cf.tobytes()==hashlib.shake_256(
                f'K Li root finite characteristic f0 per phase {ph}, head {h}, version 1'.encode()).digest(3168)
            zwords=fields(cf,powers)
            freq=digits(zwords)
            freq_c=np.empty((n,128),dtype='i1');coins_c=np.empty((n,2),dtype=np.uint32)
            Cimpl.gen(cf.ctypes.data,0,n,freq_c.ctypes.data,coins_c.ctypes.data)
            assert np.array_equal(freq,freq_c) and np.array_equal(zwords[:,-2:],coins_c)
            phase=qbank[ph,h]/math.sqrt(128)
            d=phase-ab
            ui=np.rint(np.linalg.solve(M,d)*(2**20/(2*math.pi))).astype(np.int64)
            u=ui*(2*math.pi/2**20)
            pr=d-M@u
            rng=range(0,n,512)
            qphase=np.concatenate([freq[start:start+512].astype(np.int64)@ui for start in rng])
            cs=np.cos((qphase % 2**20)*(2*math.pi/2**20));sn=np.sin((qphase % 2**20)*(2*math.pi/2**20))
            signed=np.fromfile(path/f'coeff{h}.bin',dtype=np.int8).reshape(n,2)
            obs=(signed[:,0]*cs+signed[:,1]*sn)/127.
            pp=paid['per_head'][h]
            Em=math.fsum(obs)/n
            assert abs(Em-pp['mean']/pp['C'])<1e-13
            assert abs(float(np.std(obs))-pp['std']/pp['C'])<1e-13
            rad=pp['tail']/pp['C']
            tailprob=tail_check(pp['vu'],n,rad)
            assert pp['vu']>=nu+1/(2*127**2)+1.e-8
            assert pp['cap']>=pp['C']*(Em+3e-9+rad)*(1-1e-14)
            anchors.append(ab)
            za=(raw-cb)@M
            candidates.append(raw@ab+np.square(za).sum(1)/2)
            zz=(xk-cb)@M
            zi=np.rint(zz*4096/(2*math.pi)).astype(np.int32)
            zr=zi*(2*math.pi/4096)
            max_dot_round=2.**-42*128*(1+np.abs(xk-cb).max())*(1+np.abs(M).max())+1e-10
            max_log_round=2.**-42*128*((np.abs(xk).max()+1)*(np.abs(ab).max()+1)+(np.abs(zr).max()+1)**2)+1e-10
            assert max_dot_round<5e-7 and max_log_round<1e-6
            assert (np.abs(xk-cb)<=lim).all() and np.abs(zi).max()*512<2**24
            logw=xk@ab+np.square(zr).sum(1)/2
            units=np.ceil(np.ldexp(iv.exp_bounds(logw,iv.up(logw+1e-6))[1],-sc)).astype(np.uint64)
            assert int(units.sum(dtype=np.uint64))==tot and 0<int(np.min(units))<=int(np.max(units))<=2**43
            alpha=units.astype(float)/tot
            # Published integers dominate a verifiably larger log value on these inputs.
            log_slack=np.log(np.ldexp(units.astype(float),sc))-logw
            assert np.min(log_slack)>max_log_round*1.01
            theta=(freq[omega_sample].astype(np.int32)@zi.T) % 4096
            bank=np.exp((2j*math.pi/4096)*np.arange(4096))
            fc=bank[theta]@alpha
            vv=127*np.column_stack((fc.real,fc.imag))
            v0=np.floor(vv)
            chk=np.clip(v0+(zwords[omega_sample,-2:].astype(float)*2**-32<(vv-v0)),-127,127).astype('i1')
            assert np.array_equal(chk,signed[omega_sample])
            pmin=float(phase@ks[paid['pivot'][h]])
            resid=lim*np.abs(pr).sum()+np.abs(u).sum()*(np.pi/4096+5e-7)
            Cnom=math.ldexp(float(tot),sc)*math.exp(d@cb-pmin+(u@u)/2+resid)
            assert 1-1.e-10 <= pp['C']/Cnom <= 1+1.e-6
            dist=zr-u
            gaussian=alpha@np.exp(-np.square(dist).sum(1)/2)
            chart=alpha@np.prod(((3+np.cos(dist))/4)**4,axis=1)
            phase_lattice=(zi.astype(np.int64)*256-ui)%turns
            # Binary64 ordinary positive products incur <2e-14 relative error in
            # 128 factors, which stay above 2^-512. Each unit is an exact integer
            # below 2^43. Bound the positive weighted sum and the conversion of S.
            row_upper=np.minimum(1.,np.nextafter(np.prod(psi_upper[phase_lattice],axis=1)*(1+1e-12),np.inf))
            num_upper=iv.positive_sum_bounds(np.nextafter(units.astype(float)*row_upper,np.inf))[1]
            kernel_upper=float(np.nextafter(num_upper/np.nextafter(float(tot),0.),np.inf))
            Ckernel_upper=float(np.nextafter(pp['C']*kernel_upper,np.inf))
            original=np.exp(xk@phase-pmin).sum()
            assert original<=Cnom*gaussian*(1+1e-12) and gaussian<=chart
            assert pp['C']*chart<=Ckernel_upper<=pp['cap']
            trace_mean,trace_upper=pcg_audit(units,zi,ph,h)
            assert trace_upper <= nu
            heads.append(dict(head=h,independent_feature_coordinates=int(freq.size),field_coordinates=int(zwords.size),
                degree_11_root_sha256=sha(freq.tobytes()),rounding_coin_sha256=sha(zwords[:,-2:].tobytes()),
                checked_published_frequency_addresses=omega_sample,log_margin_min=float(np.min(log_slack)),
                key_projection_rounding_max=float(max_dot_round),log_guard_max=float(max_log_round),
                fixed_deterministic_native_mass=float(original),C_gaussian=float(pp['C']*gaussian),
                C_positive_kernel=float(pp['C']*chart),directed_C_positive_kernel_upper=Ckernel_upper,
                max_frozen_cos_error_vs_MPFR=cs_err,max_frozen_sin_error_vs_MPFR=sn_err,
                realized_estimate=float(Em*pp['C']),reported_cap=pp['cap'],
                pair_sample_average=trace_mean,reconstructed_pair_upper=trace_upper,issued_pair_upper=nu,
                diagonal_contribution_lower=float(alpha@alpha),quantization_variance_charge=1/(2*127**2),
                exact_partition_tail_upper=tailprob,slack_against_true_mean=float(pp['cap']-pp['C']*chart)))
        rank_s=np.asarray(anchors)@(raw-raw[0]).T
        rank_s[0]+=math.log(2)
        main=np.ones(65024,dtype=bool)
        main[np.argsort(-rank_s.max(0),kind='stable')[:7000]]=False
        costs=np.asarray(candidates)
        peaks=np.max(costs[:,main],axis=1,keepdims=True)
        zsum=np.log(np.exp(costs[:,main]-peaks).sum(1,keepdims=True))+peaks
        high=np.flatnonzero(main)[np.argsort(-np.max((costs-zsum)[:,main],axis=0),kind='stable')[:768]]
        main[high]=False
        assert np.array_equal(main,hid)
        output.append(dict(phase=ph,rank_sha256=sha(ids.astype('<u2').tobytes()),heads=heads))
        print(ph,[(x['C_positive_kernel'],x['reported_cap']) for x in heads],flush=True)
    args.out.write_text(json.dumps(output,indent=2)+'\n')

if __name__=='__main__':
    main()
