"""Standalone continuation screen from artifacts/kv-cache-reuse/li-k-search. Python + NumPy only."""
from collections import Counter
import csv, hashlib, json, zlib
from pathlib import Path
import numpy as np

study=Path("seal-boundary")
L=[0,13,27]
M=["cap8","quadratic","append_complete_blocks","whole_prefix_seven","raw_K"]
mapping=dict(zip(L,(0,2,1)))
pos=list(range(16439,16455))+list(range(16567,16583))
RMS="RMS_value"
KIND=["mass_1_over_40",RMS]
def sha(b):return hashlib.sha256(b).hexdigest()
def j(p):return json.loads(p.read_bytes())
def tofp(words):return (words.astype("<u4")<<16).view("<f4").astype(np.float64)
def unpack(d,b,n):
    a={}
    for key,v in d.items():
        blob=b[v["start_B"]:v["start_B"]+v["payload_B"]]
        z=zlib.decompressobj()
        r=z.decompress(blob)
        assert z.eof and not z.unused_data and not z.unconsumed_tail
        assert sha(r)==v["u32le_sha256"] and len(r)==4*v["count"]
        ids=np.frombuffer(r,dtype="<u4")
        assert np.max(ids)<n and np.unique(ids).size==ids.size
        a[key]=ids
    return a
def gate(h,f,rms):
    if f:
        a,u,e,s,t,r,b=(h[x] for x in ["retained_lower_ticks","unopened_upper_ticks","retained_rounding_allowance_ticks","retained_lower_weight_times_norm","retained_lower_weight_times_squared_norm","retained_rounding_times_norm","unopened_upper_weight_times_norm"])
    else:
        a,u,e,s,t,r,b=(h[x] for x in ["retained_floor","unopened_upper","rounding_allowance","retained_norm","retained_norm2","rounding_norm","unopened_norm_upper"])
    assert min(u,e,s,t,r,b)>=0 and a>0 and h["dense_omitted_upper_ticks"]<=u
    if rms:
        assert t and u+e<=a
        assert (500*129*(a*(b+r)+(u+e)*s))**2 <= (23*128)**2*a**3*t
    else:assert 39*u<=a
    return a,u
def append_cost(t,F):
    return 32768*t+F+128*(1+4*t-(t+15)//16)
def cold(t,F):
    return F+128*(1+(t+15)//16)
def spectral_cost(t):
    return 128*(1+6*t-(t+63)//64)
def energy(v):
    return np.einsum('ij,ij->i',v,v)
def totals(tab,kind):
    return [sum(tab[l,m,kind] for l in L) for m in M]+[sum(tab[l,M[mapping[l]],kind] for l in L)]
def dot(a,b):
    return np.einsum('ij,kj->ik',a,b)
cost,build,ct,post,high=Counter(),{},Counter(),Counter(),{}
new=j(study/'capture/manifest.json')
for l in L:
    tag=f'layer-{l:02}'
    a=study/'capture'/f'{tag}.npz'
    assert sha(a.read_bytes())==new['captures'][a.name]['file_sha256']
    with np.load(a) as d:
        kw,vw,qw,p=(d[k] for k in ('key_words','value_words','query_words','query_positions'))
    with np.load(Path('decode-workload/capture')/a.name) as d:
        for k,y in zip(('key_words','value_words','query_words','query_positions'),(kw,vw,qw,p)):
            assert np.array_equal(d[k],y[:len(d[k])])
    assert p[18:].tolist()==pos
    k,v,q=map(tofp,(kw,vw,qw[18:]))
    v2=energy(v)
    dest=study/'results'/tag
    fine,full=dest/'fine',dest/'full'
    fw,kwr=(j(t/'writer.json') for t in (fine,full))
    rec=[j(t/'receipt.json')['calls'] for t in (fine,full)]
    traces=[(t/'addresses.zstreams').read_bytes() for t in (fine,full)]
    F={}
    for ii,m in enumerate(M[:3]):
        logs=fw['events'][m] if ii<2 else kwr['append_blocks']
        body=((fine/f'{m}-frames.bin') if ii<2 else (full/'append-frames.bin')).read_bytes()
        assert len(logs)==129
        F[m]=[0]
        for t,ev in enumerate(logs,1):
            assert ev['seal']==t and ev['eligible_at_rows']==128*t+64*(ii<2)
            assert ev['raw_original_K_block_sha256' if ii<2 else 'original_words_sha256']==sha(kw[(t-1)*128:t*128].tobytes())
            if ii<2: assert ev['raw_original_V_block_sha256']==sha(vw[(t-1)*128:t*128].tobytes())
            win=ev['selected' if ii<2 else 'winner']
            assert win==min(ev['candidates'],key=lambda r:(r['frame_B'],r.get('id'),r.get('layout'),r.get('encoding')))
            assert win['frame_B']%128==0
            lo=F[m][-1]
            hi=lo+win['frame_B']
            assert sha(body[lo:hi])==win['frame_sha256']
            F[m].append(hi)
        assert len(body)==F[m][-1]
    whole={}
    for w in kwr['whole_prefixes']:
        assert w['winner']==min(w['candidates'],key=lambda r:(r['frame_B'],r['id']))
        whole[w['position']]=w['winner']['frame_B']
    assert sorted(whole)==pos
    for m in M:
        for kind in KIND:
            build[l,m,kind]= (33024*129 if kind==RMS else 0)
            if m in F:build[l,m,kind]+=append_cost(129,F[m][-1])
            if m==M[1]:build[l,m,kind]+=spectral_cost(129)
            if m==M[3]:build[l,m,kind]+=sum((p+1)*256+whole[p] for p in pos)
    for i,p0 in enumerate(pos):
        n=p0+1; g=(n-64)//128; b=n//128
        tail=np.arange(128*g,n)
        logit=dot(k[:n],q[i])
        w=np.exp((logit-logit.max(axis=0))/np.sqrt(128))
        den=w.sum(axis=0)
        dense=np.einsum('ih,ij->hj',w,v[:n])/den[:,None]
        scale=np.sqrt((w*v2[:n,None]).sum(axis=0)/den)
        paired={}
        for f,rows in enumerate(rec):
            call=rows[i]
            assert call['rows']==n and call['position']==p0 and call['fine_blocks']==g
            for row in call['decisions']:
                m,kind=row['method'],row['criterion']
                rms=kind==RMS
                assert row['status']=='issued' and row['postdecision_gate_and_word_checks']
                a=unpack(row['diagnostic_address_streams'],traces[f],n)
                ct['streams']+=len(a)
                ct['calls']+=1
                paid=a['V_first_paid_order']
                assert np.array_equal(np.sort(paid),np.union1d(a['head0_retained_order'],a['head1_retained_order']))
                assert np.isin(tail,paid).all()
                bill=256*(len(paid)+g*rms)
                if f==0:
                    ids=a['K_first_paid_order']
                    assert np.isin(paid,ids).all()
                    assert np.all(logit[ids].max(axis=0)==logit.max(axis=0))
                    bill+=cold(g,F[m][g])+256*len(ids)
                    if m==M[1]:bill+=128+256*g+128*((g+63)//64)
                else:
                    if m==M[2]:bill+=cold(b,F[m][b])+256*(n%128)
                    elif m==M[3]:bill+=whole[p0]
                    else:assert m==M[4];bill+=256*n
                assert bill==row['cold_B']==sum(row['sources'].values())
                cost[l,m,kind]+=bill
                for h,head in enumerate(row['heads']):
                    A,U=gate(head,f==0,rms)
                    kept=a[f'head{h}_retained_order']
                    assert np.isin(tail,kept).all()
                    if f==1:
                        sig=(paid.tobytes(),kept.tobytes(),head['FP32_sha256'])
                        assert paired.setdefault((kind,h),sig)==sig
                    r=bytes.fromhex(head['FP32_words_little_endian_hex'])
                    assert len(r)==512 and sha(r)==head['FP32_sha256']
                    vec=np.frombuffer(r,dtype='<f4')
                    residual=np.linalg.norm(dense[h]-vec)/scale[h]
                    missed=np.ones(n,bool);missed[kept]=False
                    frac=w[missed,h].sum()/den[h]
                    assert residual<=head['dense_original_RMS_error_upper_times_1e8']/1e8+1e-12
                    assert frac<=U/(A+U)+1e-12
                    if rms:assert residual<=.05
                    else:assert frac<=.025
                    post[kind,'rms_gt_5']+=int(residual>.05)
                    post[kind,'mass_gt_2.5']+=int(frac>.025)
                    for metric,x in [('err',residual),('mass',frac)]:
                        high[kind,metric]=max(high.get((kind,metric),(-1,)),(float(x),l,p0,m,h))
                    ct['heads']+=1;ct['words']+=vec.size
    print(tag,'ok')
life=cost.copy();life.update(build)
for row in csv.DictReader((study/'lifecycle.csv').open()):
    if row['phase']!='new_32':continue
    for table,key in [(build,'build_B'),(cost,'cold_sum_B'),(life,'build_plus_cold_B')]:
        method,kind=row['method'],row['criterion']
        if row['layer']=='all':
            left=totals(table,kind)[(M+['preselected_layer_route']).index(method)]
        else:left=table[int(row['layer']),method,kind]
        assert left==int(row[key])
    assert int(row['including_common_B'])==left+(3 if row['layer']=='all' else 1)*(16583*512+32*1536)
print(ct,post,high)
for kind in KIND:print(kind,totals(life,kind))
