"""Fixed gate. Run prepare.py, then this file. PCG64 replays the stated ideal independent integer draws."""
from pathlib import Path
import json, math, struct, hashlib, os, sys
from decimal import Decimal as D,localcontext, ROUND_CEILING,ROUND_FLOOR
import numpy as np

HERE=Path(__file__).resolve().parent
W=65536
Q=1<<20
STRIDE=256
BASESEED=2026120817
HORIZONS={0:1536,3:384}
RECORD=384
line=lambda n: ((n+127)//128)*128
def padded(b):return b+bytes(line(len(b))-len(b))
def digest(b):return hashlib.sha256(b).hexdigest()
def upper_kernel(d2,power=1):
    # pi > 3.1415926535. Avoid cancellation. Decimal exp is correctly rounded to nearest.
    with localcontext() as c:
        c.prec=48;c.rounding=ROUND_FLOOR
        t=D(2*31415926535**2*int(d2)*power)/D(10**20*Q**2)
        return c.next_plus(t.copy_negate().exp())
def boxes(z,B):
    # Fixed, query-blind 64-leaf balanced kd split by widest range. Leaf bounds also support fixed partitions on append.
    leaves=[np.arange(len(z))]
    for _ in range(6):
        children=[]
        for ix in leaves:
            a=z[ix].astype('i4')
            j=int((a.max(0)-a.min(0)).argmax());order=ix[np.argsort(a[:,j],kind='stable')]
            children.extend(np.array_split(order,2))
        leaves=children
    return b''.join(struct.pack('<Q',int(B[ix].sum()))+z[ix].min(0).astype('<i2').tobytes()+z[ix].max(0).astype('<i2').tobytes() for ix in leaves)
def publish(h,out):
    mat=np.load(HERE/f'cold-{h}.npz')
    z,B,S=mat['z'],mat['B'],int(mat['S']);N=HORIZONS[h]
    (out/'header').write_bytes(padded(mat['head'].tobytes()))
    (out/'boxes').write_bytes(padded(boxes(z,B)))
    (out/'descriptor').write_bytes(padded(struct.pack('<7Q',BASESEED,h,N,W,128,64,RECORD)))
    cold=np.arange(len(B)); constant_cdf=np.r_[np.uint64(0),B.cumsum(dtype='u8')]
    cache={};descriptors=[];total=0;occupied=0
    with (out/'buckets').open('wb') as f:
        for t in range(N):
            # independent per-head/table hash and reservoir streams under the ideal randomness model
            rh=np.random.Generator(np.random.PCG64(np.random.SeedSequence([BASESEED,h,t,0])))
            rr=np.random.Generator(np.random.PCG64(np.random.SeedSequence([BASESEED,h,t,1])))
            const=int(rh.integers(4))==0
            j=128 if const else int(rh.integers(128));s=int(rh.integers(W))
            if const:
                first=0;order=cold;cdf=constant_cdf;ends=np.array([0,len(B)])
            else:
                if j not in cache:
                    order=np.argsort(z[:,j],kind='stable')
                    cache[j]=(order,z[order,j].astype('i8')*STRIDE,np.r_[np.uint64(0),B[order].cumsum(dtype='u8')])
                order,axis,cdf=cache[j]
                first=int((axis[0]+s)//W);last=int((axis[-1]+s)//W)
                ends=np.r_[0,np.searchsorted(axis,np.arange(first+1,last+1)*W-s),len(B)]
            lengths=np.diff(ends)
            # Each table includes one sentinel, read for an out-of-range key. Complete record fetch is the fixed format.
            descriptors.append(struct.pack('<HHiII',j,s,first,len(lengths),total))
            total+=len(lengths)+1
            for start,stop in zip(ends[:-1],ends[1:]):
                mass=int(cdf[stop]-cdf[start]);rec=struct.pack('<Q',mass)
                if mass:
                    rank=int(cdf[start])+int(rr.integers(mass,dtype='u8'))
                    rep=order[np.searchsorted(cdf,np.uint64(rank),side='right')-1]
                    rec+=z[rep].astype('<i2').tobytes();occupied+=1
                f.write(rec+bytes(RECORD-len(rec)))
            f.write(bytes(RECORD))
    (out/'tables').write_bytes(padded(b''.join(descriptors)))
    return dict(table_slots=total,nonempty_buckets=occupied,materialized_B=sum(p.stat().st_size for p in out.iterdir()),cold_sorted_axes=len(cache),streaming_equivalent_memberships=N*len(B))
def prob_num(lo,hi,u):
    far=np.maximum(np.abs(lo-u),np.abs(hi-u))
    return 128*W+3*int(np.maximum(0,W-far).sum())
def bound(boxblob,u,C,S):
    # E Z^2 <= C^2 sum_i alpha_i K_i^2/p_i, by A_b/S <= 1.
    # Range covered by the same boxes. All squared distances are exact int64.
    den=4*128*W;V=D(0);R=D(0);mass_sum=0;lo_g=[];hi_g=[];weights=[];kernel=[];pmin=[]
    for g in range(64):
        off=g*520;mass=struct.unpack_from('<Q',boxblob,off)[0];mass_sum+=mass
        lo=np.frombuffer(boxblob,'<i2',128,off+8).astype('i8')*STRIDE
        hi=np.frombuffer(boxblob,'<i2',128,off+264).astype('i8')*STRIDE
        sep=np.maximum(0,np.maximum(lo-u,u-hi));d2=int(sep@sep);pn=prob_num(lo,hi,u)
        lo_g.append(lo);hi_g.append(hi);weights.append(mass);kernel.append((upper_kernel(d2),upper_kernel(d2,2)));pmin.append(pn)
        R=max(R,C*kernel[-1][0]*den/D(pn))
    assert mass_sum==S
    for g in range(64):
        # U_g,l is exact integer upper on simultaneous collision numerator with two interval-valued rows.
        weighted_pair=0
        for l in range(64):
            span=np.maximum(u,np.maximum(lo_g[g],lo_g[l]))-np.minimum(u,np.minimum(hi_g[g],hi_g[l]))
            upper_n=128*W+3*int(np.maximum(0,W-span).sum())
            weighted_pair+=weights[l]*upper_n
        p=pmin[g]
        factor=min(D(den)/D(p),D(weighted_pair)*D(den)/(D(S)*D(p*p)))
        V+=C*C*D(weights[g])*kernel[g][1]*factor/D(S)
    return V,R
def read(h,out,pub):
    live=np.load(HERE/f'live-{h}.npz')
    A=D(float(live['allowance']))
    N=HORIZONS[h];header=(out/'header').read_bytes();S=struct.unpack_from('<q',header,66568)[0]
    repo=Path(os.environ.get('K_ROOT_REPO','/Users/macdev/.codex/worktrees/k-native-key-buckets/sufficient-work'))
    sys.path.insert(0,str(repo/'artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/positive'))
    from positive import root_C
    q=live['q'];pivot=float(live['pivot_low'])
    a,c,m=[np.frombuffer(header,'<f4',cnt,k).astype(float) for cnt,k in [(128,0),(128,512),(16384,1024)]]
    m=m.reshape(128,128);lim,tot,sc=struct.unpack_from('<dqi',header,66560)
    u=np.rint(np.linalg.solve(m,q/math.sqrt(128)-a)*(Q/(2*np.pi))).astype('i8')
    C=D(root_C(q,pivot,a,c,m,lim,tot,sc))
    bd=(out/'boxes').read_bytes();params=(out/'tables').read_bytes();descriptor=(out/'descriptor').read_bytes()
    assert struct.unpack_from('<7Q',descriptor)==(BASESEED,h,N,W,128,64,RECORD)
    V,R=bound(bd,u,C,S);nconst=0;ns=0;zs=[];address_hash=hashlib.sha256()
    with (out/'buckets').open('rb') as f:
        for t in range(N):
            j,s,first,count,base=struct.unpack_from('<HHiII',params,16*t)
            code=0 if j==128 else int((int(u[j])+s)//W)
            nconst+=j==128
            slot=base+(code-first if first<=code<first+count else count)
            address_hash.update(struct.pack('<I',slot));f.seek(RECORD*slot);data=f.read(RECORD);assert len(data)==RECORD
            mass=struct.unpack_from('<Q',data)[0]
            if not mass:zs.append(D(0));continue
            ns+=1;x=np.frombuffer(data,'<i2',128,8).astype('i8')*STRIDE
            diff=x-u;d2=int(diff@diff);pn=prob_num(x,x,u)
            zs.append(C*D(mass)*upper_kernel(d2)*D(4*128*W)/(D(S)*D(pn)))
    with localcontext() as c:
        ln=D(400).ln();ln_lo=c.next_minus(ln);ln_hi=c.next_plus(ln)
        c.rounding=ROUND_CEILING
        mean=sum(zs)/D(N)
        m_cap=mean+c.next_plus((2*V*ln_hi/D(N)).sqrt())
        c.rounding=ROUND_FLOOR
        m_floor=c.next_minus((2*V*ln_lo/D(N)).sqrt())
        def product_floor(n,lower):
            c.rounding=ROUND_CEILING if lower else ROUND_FLOOR
            logfactor=(ln_lo if lower else ln_hi).copy_negate()/D(n)
            factor=c.next_plus(logfactor.exp()) if lower else c.next_minus(logfactor.exp())
            c.rounding=ROUND_FLOOR if lower else ROUND_CEILING
            return R*(1-factor)
        r_floor=product_floor(N,True)
        lp=ln_hi.copy_negate()
        for z in zs:
            c.rounding=ROUND_CEILING
            quotient=z/R
            c.rounding=ROUND_FLOOR
            low=1-quotient
            if low<=0:lp=D('-Infinity');break
            lp+=c.next_minus(low.ln())
        c.rounding=ROUND_FLOOR
        ratio=max(D(0),c.next_minus((lp/D(N)).exp()))
        c.rounding=ROUND_CEILING
        r_cap=R*(1-ratio)
        moment_min=int((2*V*ln/(A*A)).to_integral_value(rounding=ROUND_CEILING))
        range_min=int(((-ln)/(1-A/R).ln()).to_integral_value(rounding=ROUND_CEILING))
        assert product_floor(range_min-1,True)>A and product_floor(range_min,False)<=A
        c.rounding=ROUND_FLOOR
        assert c.next_minus((2*V*ln_lo/D(moment_min-1)).sqrt())>A
        c.rounding=ROUND_CEILING
        assert c.next_plus((2*V*ln_hi/D(moment_min)).sqrt())<=A
    query=dict(header=len(header),boxes=len(bd),descriptor=len(descriptor),table_parameters=len(params),buckets=RECORD*N)
    return dict(head=h,horizon=N,prefactor=float(C),allowance=float(A),outcome='fail' if min(m_floor,r_floor)>A else 'check',nonempty=ns,constant=nconst,
        V_upper=str(V),range_upper=str(R),observed_upper_mean=str(mean),moment_zero_floor=str(m_floor),moment_observed_upper=str(m_cap),
        product_zero_floor=str(r_floor),product_observed_upper=str(r_cap),range_tables_necessary=range_min,moment_tables_necessary=moment_min,
        query_streams_B=query,query_B=sum(query.values()),publication=pub,address_sha256=address_hash.hexdigest(),
        range_min_query_B=sum(query[k] for k in ('header','boxes','descriptor'))+line(16*range_min)+RECORD*range_min)
def oracle(h):
    # Diagnostic paid by neither writer nor reader. Estimates the exact unrestricted moment input upper, without pair scan.
    mat=np.load(HERE/f'cold-{h}.npz');q=np.load(HERE/f'live-{h}.npz')
    x=mat['z'].astype('i8')*STRIDE; u=q['u'];C=float(q['C']);diff=x-u
    w=mat['B'].astype(float)/int(mat['S']);K=np.exp(-2*math.pi**2*(diff*diff).sum(1)/Q**2)
    p=.25+.75*np.maximum(0,W-np.abs(diff)).sum(1)/(128*W)
    return dict(mean=float(w@(C*K)),E2_majorant_with_exact_rows=float(w@(C*C*K*K/p)),row_range_majorant=float(np.max(C*K/p)))
def main():
    result=dict(parameters=dict(k=1,width=W,beta='1/4',delta='1/400',seed=BASESEED,cell_count=64,head_horizons=HORIZONS),heads=[])
    for h in HORIZONS:
        out=HERE/f'wire-{h}';out.mkdir(exist_ok=True);pub=publish(h,out)
        with localcontext() as c:
            c.prec=48;c.rounding=ROUND_CEILING;r=read(h,out,pub)
        r['stream_sha256']={p.name:digest(p.read_bytes()) for p in sorted(out.iterdir())}
        r['dense_oracle']=oracle(h);result['heads'].append(r)
        print(h,r['observed_upper_mean'],r['V_upper'],r['product_zero_floor'],r['moment_zero_floor'],r['range_tables_necessary'],flush=True)
    result['combined_root_query_B']=sum(h['query_B'] for h in result['heads'])
    result['combined_root_publication_B']=sum(h['publication']['materialized_B'] for h in result['heads'])
    base=Path(os.environ.get('K_ROOT_REPO','/Users/macdev/.codex/worktrees/k-native-key-buckets/sufficient-work'))/'artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up'
    case=next(c for c in json.loads((base/'aggregate/receipts/matched-seals.json').read_text())['cases'] if c['nominal']==65536)
    matched=next(r for r in case['rows'] if r['offset']==127)
    paid=json.loads((base/'interior-seals/65536-all/paid-127.json').read_text())
    old=json.loads((base.parent/'length-scaled-regions/positive/all-compact-angular-8.json').read_text())[0]
    common=dict(retained_and_suffix_K=old['exact_keys']*256,rank=paid['rank_B'],descriptors=paid['descriptor_B'],
                fourier_1=old['heads'][1]['metadata_B'],fourier_2=old['heads'][2]['metadata_B'])
    joint=matched['split']['query_K_B']+matched['common']['V_B']
    result.update(fixed_query_B=common,matched_joint_B=joint,matching_norm_each_side_B=matched['common']['norm_read_B'])
    result['unchanged_fourier']={h:dict(cap=old['heads'][h]['cap'],reference_allowance=[0,0.031141882073112886,0.023251087039794314][h]) for h in (1,2)}
    free=joint-sum(common.values())
    assert free==1353088 and free-66688-128==1286272
    result['available_before_both_roots_and_V_B']=free
    result['given_budget_after_head0_header_descriptor_B']=free-66688-128
    result['slack_before_V_B']=free-result['combined_root_query_B']
    result['query_K_before_V_B']=sum(common.values())+result['combined_root_query_B']
    result['maximum_head0_only_tables_zero_V_no_head3']=(free-66688-128-33280)//400
    result['same_phase_whole_cold_index_B']=15616+128+common['fourier_1']+common['fourier_2']+result['combined_root_publication_B']
    result['cold_exact_backing_B']=65024*256
    result['publication_plus_existing_K_backing_B']=result['cold_exact_backing_B']+result['same_phase_whole_cold_index_B']
    history=[r for r in case['publication'] if r['offset'] in (0,127)]
    result['split_fused_K_publication_B']={r['offset']:r['layouts']['split']['fused_K_write_B'] for r in history}
    result['positive_first_append_K_and_descriptor_B']=128*256+128
    result['split_first_append_directory_reread_B']=history[1]['layouts']['split']['directory_old_read_B']
    result['evidence_revision']='f9fbacdc0b0b5efdc3e5e2bb9d78c97e06682327'
    (HERE/'receipt.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
