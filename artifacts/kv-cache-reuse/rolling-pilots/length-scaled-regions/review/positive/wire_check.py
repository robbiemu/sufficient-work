"""Independent 8-bit and addressed-bit decoder, native range, mark-blind subtraction and logical-byte check."""
import argparse
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np

COLD, WIDTH, DIV = 65024, 128, 256
PI_LO = math.nextafter(math.pi, -math.inf)

def load(path):
    return json.loads(path.read_bytes())

def line(n):
    return -(-n//128)*128

def sq_min(lo, step, code, ui):
    low=(lo+step*code)*DIV
    high=low+(step-1)*DIV
    diff=np.maximum(0, np.maximum(low-ui,ui-high))
    assert diff.size==0 or int(diff.max())**2*WIDTH < 2**53
    return np.einsum('ij,ij->i',diff,diff)

def decoded_rows(path, ids, bits):
    store=np.memmap(path, mode='r', dtype='u1').reshape(-1,16*bits)
    cols=np.arange(WIDTH)*bits
    return ((store[ids[:,None], cols//8] >> (cols%8)) & ((1<<bits)-1)).astype('i8')

def covering_lines(indices, bytes_per):
    return len(np.unique(indices//(128//bytes_per)))*128

def decimal_endpoint(cell_sq, C, R, cnt):
    """Bound the exact product endpoint evaluated on real Gaussian cell uppers."""
    # pi_lo <= pi; the tiny directed corrections are all many orders below the producer's ULP.
    with localcontext() as ctx:
        ctx.prec=70
        ctx.rounding=ROUND_FLOOR
        fac=(D(PI_LO)/D(2**19))**2/D(2)
        acc=ctx.next_minus((D(1)/500).ln())
        for ss, k in zip(cell_sq,cnt,strict=True):
            ctx.rounding=ROUND_FLOOR
            exponent=-(fac*D(int(ss)))
            ctx.rounding=ROUND_CEILING
            upper=ctx.next_plus(exponent.exp())*D(C)/D(R)
            ctx.rounding=ROUND_FLOOR
            t=D(1)-upper
            if t<=0: return D(R)
            acc+=D(int(k))*ctx.next_minus(t.ln())
        z=ctx.next_minus((acc/D(int(cnt.sum()))).exp())
        ctx.rounding=ROUND_CEILING
        return D(R)*(1-z)

def signcode(dots):
    return np.packbits(dots>=0, axis=-1, bitorder='little').copy().view('<u2').reshape(dots.shape[:-1])

def listings(index, ui, zi, om):
    planes=np.fromfile(index/'planes','<i2').reshape(WIDTH,80,14)
    qcode=signcode(np.tensordot(ui,planes.astype('i8'),axes=([0],[0])))
    dirs=np.memmap(index/'directory',mode='r',dtype='<u4').reshape(80,-1)
    posting=np.memmap(index/'postings',mode='r',dtype='<u2').reshape(80,-1)
    assert dirs.shape[1]*4==line(4*(2**14+1)) and posting.shape[1]*2==line(2*len(om))
    dl,pl=set(),set()
    lists=[]
    for t,code in enumerate(qcode):
        requested=np.asarray([int(code), *(int(code)^(1<<j) for j in range(14))])
        found=[]
        for bucket in requested:
            start,end=map(int, dirs[t,bucket:bucket+2])
            assert 0<=start<=end<=len(om)
            da=4*(t*dirs.shape[1]+int(bucket))
            dl.update((da//128, (da+7)//128))
            pa=2*(t*posting.shape[1]+start)
            if start<end:
                pl.update(range(pa//128,(pa+2*(end-start)-1)//128+1))
                found.extend(posting[t,start:end].tolist())
        if t in (0,79):
            gg=planes[:,t,:].astype(float)
            assert np.abs(gg).max()*float(np.abs(zi).max())*128<2**53
            direct=signcode(zi.astype(float)@gg)
            assert np.array_equal(np.sort(found),om[np.isin(direct,requested)])
        lists.extend(found)
    return np.unique(lists),len(lists),len(dl),len(pl),line(planes.nbytes)+128*(len(dl)+len(pl))

def separate(args):
    sys.path.insert(0,str(args.oracle))
    import prior_verify as vr
    import dense_support as ds
    sys.path.insert(0,str(args.repo/'scripts'))
    import kv_cert_intervals as original_iv
    base=args.repo/'artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up'
    ext=load(base/'review/fourier/input-pins.json')
    rawfile=args.raw/'pg19-65536/layer_17.npz'
    with rawfile.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==ext['raw_files']['pg19-65536/layer_17.npz']
    with np.load(rawfile) as z: kw,qw,positions=z['k'][:,0],z['q'][:,:4],z['query_positions']
    ans=[]
    for off in (127,255):
        n=int(positions[off])+1
        m=(n-64)//128*128
        k,q=ds.bf(kw[:n]),ds.bf(qw[off])
        qs,ks=ds.min_bf_scale(qw[off]),ds.min_bf_scale(kw[:n])
        qi,ki=(q*qs).astype('i8'),(k*ks).astype('i8')
        vr.fits_inner(qi,ki)
        dots=qi@ki.T
        wl,wu=vr.exp_interval(dots-dots.max(1)[:,None],1-(ks*qs).bit_length())
        for cal in ('all','ruler'):
            row=next(g for g in load(args.profiles/(cal+'-compact-angular-8.json')) if g['offset']==off)
            expanded=next(g for g in load(args.profiles/(cal+'-expanded.json')) if g['offset']==off)
            bank=args.aligned/('65536-'+cal)/('physical-7000-'+str(int(off==255)))
            rank=np.fromfile(bank/'rank.bin','<u2').astype(int)
            om=np.setdiff1d(np.arange(COLD),rank)
            assert len(om)==57256 and np.all(np.diff(rank)>0)
            retained=set(rank)|set(range(COLD,n))
            extra=set(); sample_union=set(); expenses=line(2*len(rank))+128*(1+(m-COLD)//128)
            pub=128+line(2*len(rank))
            head_reports=[]
            for h,rec in enumerate(row['heads']):
                if rec['method']=='fourier':
                    cost=line((bank/f'header{h}.bin').stat().st_size)+line((bank/f'coeff{h}.bin').stat().st_size)
                    assert cost==rec['metadata_B']
                    expenses+=cost; pub+=cost
                    continue
                folder=args.profiles/'compact'/cal/str(off)/f'{h}-8192-8'
                index=args.profiles/'lsh'/cal/str(off)/str(h)
                hv=rec['hash']; wire={}
                hblob=(folder/'header').read_bytes()
                assert hblob[:66580]==(bank/f'header{h}.bin').read_bytes()[:66580] and not any(hblob[66580:])
                a,c,M=[np.frombuffer(hblob,dtype='<f4',count=j,offset=o).astype(float) for j,o in ((128,0),(128,512),(128**2,1024))]
                M=M.reshape(WIDTH,WIDTH)
                limit,S,exponent=struct.unpack_from('<dqi',hblob,66560)
                yy=(k[om]-c)@M
                zi=np.rint(yy*(4096/(2*np.pi))).astype('i8')
                zf=(2*np.pi/4096)*zi
                assert float(np.abs(k[om]-c).max())<=limit
                lg=k[om]@a+(zf*zf).sum(1)/2
                units=np.ceil(np.ldexp(original_iv.exp_bounds(lg,original_iv.up(lg+1e-6))[1],-exponent)).astype('u8')
                assert sum(map(int,units))==S<2**63 and int(units.max())<2**43
                rnd=np.random.Generator(np.random.PCG64(77019931+1000*off+h))
                ranks=rnd.integers(S,size=8192,dtype='u8')
                order,cnt=np.unique(np.searchsorted(np.cumsum(units,dtype='u8'),ranks,side='right'),return_counts=True)
                ids=om[order]
                desc=struct.unpack_from('<8I',(folder/'descriptor').read_bytes())
                assert desc==(h,off,8192,8,len(ids),len(om),COLD,WIDTH)
                samp=np.fromfile(folder/'sample_ids','<u2',count=len(ids))
                mult=np.fromfile(folder/'sample_counts','<u4',count=len(ids))
                assert np.array_equal(samp,ids) and np.array_equal(cnt,mult)
                sample_union.update(ids.tolist())
                ax=(folder/'axis').read_bytes()
                lo=np.frombuffer(ax,'<i2',128,0).astype('i8')
                step=np.frombuffer(ax,'<u2',128,256).astype('i8')
                assert np.array_equal(lo,zi.min(0)) and np.all(step>0)
                true_codes=(zi-lo)//step
                assert true_codes.max()<256
                scodes=np.fromfile(folder/'sample_codes','u1',count=len(ids)*128).reshape(-1,128)
                assert np.array_equal(scodes,true_codes[order])
                for name,bit,width in [('guard2',6,2),('guard3',5,1),('guard4',4,1)]:
                    assert np.array_equal(decoded_rows(folder/name,om,width), (true_codes>>bit)&((1<<width)-1))
                u=np.linalg.solve(M,q[h]/np.sqrt(128)-a)
                ui=np.rint(u*(2**20/(2*np.pi))).astype('i8')
                dsq=((zi*DIV-ui)**2).sum(1)
                assert np.max(np.abs(zi*DIV-ui))**2*128<2**53
                actual_min=float(math.sqrt(int(dsq.min()))*2*math.pi/2**20)
                r=hv['angular_threshold']
                assert F(r)**2 <= F(7,10)**2*int(ui@ui)*(F(PI_LO)/2**19)**2
                # This stronger fixed-native margin makes the intended support true under every possible hash/sample realization.
                pi_hi=math.nextafter(math.pi,math.inf)
                assert F(128)*(2*F(pi_hi)/4096)**2 < F(1,50)**2
                assert int(dsq.min())*(F(PI_LO)/2**19)**2 > (F(r)+F(1,32)+F(1,50))**2
                C,R=rec['C'],rec['R']
                point_kernel=C*np.exp(-dsq*(math.pi/2**19)**2/2)
                fac_hi=math.nextafter((pi_hi/2**19)**2/2,math.inf)
                neg_lower=-np.nextafter(dsq.astype(float)*fac_hi,math.inf)
                kernel_lower=np.nextafter(C*original_iv.exp_bounds(neg_lower,neg_lower)[0],-math.inf)
                true_upper=np.nextafter(np.nextafter(wu[h,om]*math.nextafter(float(S),math.inf),math.inf)/units.astype(float),math.inf)
                assert (true_upper<=kernel_lower).all()
                assert point_kernel.max()<R and true_upper.max()<R
                cell_sq=sq_min(lo,step,scodes,ui)
                assert np.all(cell_sq<=dsq[order])
                delta=decimal_endpoint(cell_sq,C,R,cnt)
                assert delta<=D(rec['cap'])
                cand,postings,dl,pl,hash_cost=listings(index,ui,zi,om)
                assert (len(cand),postings,dl,pl)==(hv['unique_candidates'],hv['candidate_record_count'],hv['directory_lines'],hv['postings_lines'])
                wire['hash_index']=hash_cost
                overlap,irow,isam=np.intersect1d(cand,ids,return_indices=True)
                other=np.setdiff1d(cand,ids)
                # Compare the exact integer distance against the rational squared threshold, with an interval proof for the closest decisions.
                def unresolved(squares):
                    hs=(np.asarray(squares,dtype=float)**.5)*(math.pi/2**19)
                    assert len(hs)==0 or np.abs(hs-r).min()>1e-12
                    return hs<r
                pending=overlap[unresolved(cell_sq[isam])]
                high=decoded_rows(folder/'guard2',other,2)
                second=unresolved(sq_min(lo,64*step,high,ui)); three=other[second]
                high3=2*high[second]+decoded_rows(folder/'guard3',three,1)
                third=unresolved(sq_min(lo,32*step,high3,ui)); four=three[third]
                high4=2*high3[third]+decoded_rows(folder/'guard4',four,1)
                fourth=unresolved(sq_min(lo,16*step,high4,ui))
                exact=np.union1d(pending,four[fourth])
                assert (len(overlap),len(other),len(three),len(four),len(exact))==(hv['sampled_candidate_overlap'],hv['n_guard_hi2'],hv['n_guard_bit3'],hv['n_guard_bit4'],hv['exact_refinements'])
                assert len(exact)==0 and hv['radius']==r
                wire.update(addressed_guard_hi2=covering_lines(other,32),addressed_guard_bit3=covering_lines(three,16),addressed_guard_bit4=covering_lines(four,16))
                for name in ('descriptor','header','axis','sample_ids','sample_counts','sample_codes'):
                    wire[name]=(folder/name).stat().st_size
                assert wire==rec['wire_B'] and sum(wire.values())==rec['metadata_B']
                expense=sum(p.stat().st_size for path in (index,folder) for p in path.iterdir() if p.is_file())
                assert expense==rec['publication_B']
                expenses+=sum(wire.values());pub+=expense
                xids=np.fromfile(args.profiles/'reservoir'/cal/str(off)/f'h{h}-4096'/'id','<u2')
                extra.update(cand.tolist());extra.update(xids.tolist())
                head_reports.append(dict(h=h, exact_population_nearest=actual_min, radius=r,
                                         clearance=actual_min-r, max_native_X_over_Y=float((true_upper/point_kernel).max()),
                                         population_Y_max=float(point_kernel.max()),r_bound=R,
                                         dyadic_total=S,large_num=int(units.max()), endpoint_70digits_upper=str(delta),
                                         unique_samples=len(ids), candidates=len(cand), addressed_counts=[len(other),len(three),len(four),len(exact)], wire_B=wire))
            assert len(sample_union)==row['sample_union']
            assert expenses==row['metadata_B'] and pub==row['full_root_index_publication_B']
            assert not retained.intersection(extra) and len(extra)==expanded['charged_complement_keys']
            extra=np.asarray(sorted(extra))
            subs=[]
            for h,b0 in enumerate(expanded['original_ordinary']):
                sub=vr.xsum(wl[h,extra])
                b1=expanded['post_subtraction_cap'][h]
                assert F(b0)-F(b1) <= sub
                subs.append(float(sub))
            assert expanded['K_B']==expanded['metadata_B']+256*(len(retained)+len(extra))
            ans.append(dict(cal=cal,off=off,index_B=expenses,publication_B=pub,sample_union=len(sample_union),expanded_added_rows=len(extra),
                            expanded_exact_lower_sum_per_head=subs,heads=head_reports))
    return ans

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','aligned','profiles','oracle','out'):
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(separate(a),indent=2)+'\n')
