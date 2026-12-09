"""Positive fixed-horizon Gaussian estimates from line-addressed compact coordinates."""
from angular import *
from positive import root_C, upper_proportions
import argparse
PACK=HERE/'compact'
def encode(vals,width):
    # One byte packs bit0..bit7 of consecutive small unsigned coordinate digits, little endian.
    assert vals.ndim==2 and vals.shape[1]==128 and np.all((vals>=0)&(vals<(1<<width)))
    bits=((vals.astype('u1')[:,:,None]>>np.arange(width,dtype='u1'))&1).reshape(len(vals),128*width)
    return np.packbits(bits,axis=1,bitorder='little')
def decode(digits,width):
    bits=np.unpackbits(digits,axis=1,bitorder='little').reshape(len(digits),128,width)
    return np.sum(bits*(1<<np.arange(width)),axis=2).astype('i8')
def write_blob(path,data):
    path.write_bytes(data+bytes(ceiling(len(data))-len(data)))
def directory(cal,off,h,n,b):
    return PACK/cal/str(off)/f'{h}-{n}-{b}'
def build(cal,off,h,n,b,with_hash):
    om,zi,units,S,head=positive_material(cal,off,h); folder=directory(cal,off,h,n,b);folder.mkdir(parents=True,exist_ok=True)
    rng=np.random.Generator(np.random.PCG64(77019931+1000*off+h));cdf=units.cumsum(dtype='u8')
    inds,counts=np.unique(np.searchsorted(cdf,rng.integers(S,size=n,dtype='u8'),side='right'),return_counts=True)
    lo=zi.min(0);step=(zi.max(0)-lo+256)//256
    assert np.all((-32768<=lo)&(lo<=32767)) and np.all((0<step)&(step<=65535))
    x=(zi-lo)//step;assert x.min()==0 and x.max()<256
    dims=lo.astype('<i2').tobytes()+step.astype('<u2').tobytes()
    write_blob(folder/'header',head);write_blob(folder/'axis',dims)
    write_blob(folder/'sample_ids',om[inds].astype('<u2').tobytes())
    write_blob(folder/'sample_counts',counts.astype('<u4').tobytes())
    write_blob(folder/'sample_codes',encode(x[inds]>>(8-b),b).tobytes())
    for label,v,w in ([('guard2',x>>6,2),('guard3',(x>>5)&1,1),('guard4',(x>>4)&1,1)] if with_hash else []):
        cold=np.zeros((65024,16*w),'u1');cold[om]=encode(v,w);write_blob(folder/label,cold.tobytes())
    write_blob(folder/'descriptor',struct.pack('<8I',h,off,n,b,len(inds),len(om),65024,128))
    return folder
def take_all(path,live_bytes=None):
    with path.open('rb') as f:
        blob=f.read()
    assert len(blob)%128==0
    if live_bytes is None:return blob,len(blob)
    assert len(blob)==ceiling(live_bytes) and not any(blob[live_bytes:])
    return blob[:live_bytes],len(blob)
def addressed(path,positions,bytes_per_row):
    """Read all and only the distinct physical lines containing the requested aligned subrecords."""
    assert 128%bytes_per_row==0
    positions=np.asarray(positions,int);rows_per_line=128//bytes_per_row
    lines,ix=np.unique(positions//rows_per_line,return_inverse=True)
    blocks=[]
    with path.open('rb') as stream:
        for line in lines:
            stream.seek(128*int(line));data=stream.read(128);assert len(data)==128;blocks.append(data)
    if not len(lines): return np.empty((0,bytes_per_row),'u1'),0
    words=np.frombuffer(b''.join(blocks),'u1').reshape(len(lines),rows_per_line,bytes_per_row)
    return words[ix,positions%rows_per_line],len(lines)*128
def cell_min_square(lo,step,code,ui):
    lower=(lo+step*code)*(root.QPH//root.KEYPH)
    upper=(lo+step*(code+1)-1)*(root.QPH//root.KEYPH)
    gap=np.maximum(np.maximum(lower-ui,ui-upper),0)
    if len(gap): assert int(np.abs(gap).max())**2*128<2**53
    return (gap*gap).sum(axis=1)
def grid_distance_lower(square):
    # Norms are exact integer squares followed by a directed sqrt and angular unit.
    iv=root.iv;denom=np.ldexp(math.nextafter(np.pi,-math.inf),1-20)
    return iv.down(iv.down(np.sqrt(np.asarray(square,dtype=float)))*denom)
def upper_observations(square,C):
    # Avoid a square root; alpha = (2pi/QPH)^2/2 is floored before an upward exponential.
    iv=root.iv;fac=np.ldexp(math.nextafter(np.pi,-math.inf),1-20)
    half=iv.down(iv.down(fac*fac)/2)
    ex=-iv.down(np.asarray(square,dtype=float)*half)
    return iv.up(C*iv.exp_bounds(ex,ex)[1])
def signed_refine(kw,rows,c,M,ui):
    if not len(rows):return 1e99
    z=np.rint(((root.native(kw[rows])-c)@M)*(root.KEYPH/(2*np.pi))).astype('i8')
    diff=z*(root.QPH//root.KEYPH)-ui
    assert int(np.abs(diff).max())**2*128<2**53
    return max(0.,float(root.iv.down(grid_distance_lower(np.min((diff*diff).sum(1)))-1/32)))
def reader(b,with_hash):
  def paid(cal,off,h,n,query,pivot,denom):
    folder=directory(cal,off,h,n,b);bill={}
    ds,bill['descriptor']=take_all(folder/'descriptor',32);hh,oo,nn,bb,nuniq,pool,cold,width=struct.unpack('<8I',ds)
    assert (hh,oo,nn,bb,pool,cold,width)==(h,off,n,b,57256,65024,128)
    header,bill['header']=take_all(folder/'header',1024+128*128*4+20)
    a=np.frombuffer(header,'<f4',128,0).astype(float);c=np.frombuffer(header,'<f4',128,512).astype(float);M=np.frombuffer(header,'<f4',128**2,1024).reshape(128,128).astype(float)
    lim,S,sc=struct.unpack_from('<dqi',header,1024+128**2*4)
    C=root_C(query,pivot,a,c,M,lim,S,sc)
    u=np.linalg.solve(M,query/np.sqrt(128)-a);ui=np.rint(u*(root.QPH/(2*np.pi))).astype('i8')
    axis,bill['axis']=take_all(folder/'axis',512)
    lo=np.frombuffer(axis,'<i2',128,0).astype('i8');step=np.frombuffer(axis,'<u2',128,256).astype('i8')
    buf,bill['sample_ids']=take_all(folder/'sample_ids',2*nuniq);ids=np.frombuffer(buf,'<u2').astype(int)
    buf,bill['sample_counts']=take_all(folder/'sample_counts',4*nuniq);mult=np.frombuffer(buf,'<u4').astype('i8')
    assert int(mult.sum())==n and np.all(mult>0) and np.all(np.diff(ids)>0)
    buf,bill['sample_codes']=take_all(folder/'sample_codes',16*b*nuniq)
    digits=decode(np.frombuffer(buf,'u1').reshape(nuniq,16*b),b)
    x2=cell_min_square(lo,(1<<(8-b))*step,digits,ui)
    samples=upper_observations(x2,C)
    exact=np.empty(0,dtype=int);R=C;detail={};guardpub=0;eligible=True
    if with_hash:
        # The angular table address pass consumes no native K or compact coordinates.
        info,(_,_,guard_ui)=locate(cal,off,h,HERE/'lsh'/cal/str(off)/str(h),operands=(c,M,ui))
        assert np.array_equal(ui,guard_ui)
        candidates=info.pop('candidate_ids');r=info['angular_threshold'];bill['hash_index']=info['query_overhead_B'];guardpub=info['publication_B']
        # Full sampled-coordinate records are already resident. Their intervals can screen coincident hash candidates.
        overlap,ic,isamp=np.intersect1d(candidates,ids,assume_unique=True,return_indices=True)
        sampled_uncertain=overlap[grid_distance_lower(x2[isamp])<r]
        other=np.setdiff1d(candidates,ids,assume_unique=True)
        raw2,bill['addressed_guard_hi2']=addressed(folder/'guard2',other,32);h2=decode(raw2,2)
        margin2=grid_distance_lower(cell_min_square(lo,64*step,h2,ui))
        unresolved=margin2<r
        look3=other[unresolved]
        raw3,bill['addressed_guard_bit3']=addressed(folder/'guard3',look3,16);h3=h2[unresolved]*2+decode(raw3,1)
        margin3=grid_distance_lower(cell_min_square(lo,32*step,h3,ui))
        unresolved3=margin3<r
        look4=look3[unresolved3]
        raw4,bill['addressed_guard_bit4']=addressed(folder/'guard4',look4,16)
        h4=h3[unresolved3]*2+decode(raw4,1)
        margin4=grid_distance_lower(cell_min_square(lo,16*step,h4,ui))
        exact=np.union1d(sampled_uncertain,look4[margin4<r])
        paid_r=min(r,signed_refine(live()[0],exact,c,M,ui))
        # Sample overlap affects which keys need a native refinement. Issue only on the original,
        # independently fixed radius r; any lower attained radius returns an ineligible cap and completes.
        eligible=paid_r>=r
        if eligible:
            ex=root.iv.up(-root.iv.down(r*r)/2)
            R=float(root.iv.up(C*root.iv.exp_bounds(ex,ex)[1]))
        detail=dict(**info,radius=paid_r,sampled_candidate_overlap=len(overlap),n_guard_hi2=len(other),n_guard_bit3=len(look3),n_guard_bit4=len(look4),exact_refinements=len(exact))
    cap=upper_proportions(C,R,mult,samples,1,np.ones(len(mult),'i4'),denom) if eligible else max(1.,C)
    public=sum(p.stat().st_size for p in folder.iterdir() if p.is_file() and (with_hash or p.name not in ('guard2','guard3','guard4'))) + guardpub
    return dict(method='compact angular' if with_hash else 'compact global',horizon=n,unique=nuniq,C=C,R=R,cap=cap,metadata_B=sum(bill.values()),wire_B=bill,publication_B=public,hash=detail),exact.tolist(),ids.tolist()
  return paid
def replay(cal,kind,b,force=False):
    with_hash=kind=='angular';output=[]
    for off,pattern in [(127,[131072,0,0,65536]),(255,[131072,32768,0,65536])]:
        counts=[8192 if with_hash and x else x for x in pattern]
        for h,n in enumerate(counts):
            if n:
                if with_hash:publish(cal,off,h)
                build(cal,off,h,n,b,with_hash)
        setup=[(c,None,500 if with_hash else 400) for c in counts]
        profile=run(cal,off,setup,compact_head=reader(b,with_hash))
        profile['coordinate_bits']=b;profile['mode']=kind
        profile['full_root_index_publication_B']=15616+128+sum(x.get('publication_B',x['metadata_B']) for x in profile['heads'])
        profile['raw_refinement_union']=profile['charged_complement_keys'];profile['compact_sample_union']=profile['sample_union']
        matched=next(c for c in json.loads((base/'aggregate/receipts/matched-seals.json').read_text())['cases'] if c['nominal']==65536)
        pair=next(x for x in matched['rows'] if x['offset']==off)
        profile['paired_split_K_B']=pair['split']['query_K_B'];profile['paired_split_V_B']=pair['common']['V_B']
        profile['joint_query_margin_split_B']=profile['paired_split_K_B']+profile['paired_split_V_B']-profile['query_K_B']-profile['query_V_B']
        print(cal,kind,b,off,[round(x['cap'],6) for x in profile['heads']],profile['issued'],profile['raw_refinement_union'],profile['query_K_B'],profile['query_V_B'],profile['joint_query_margin_split_B'],flush=True)
        output.append(profile)
    (HERE/f'{cal}-compact-{kind}-{b}.json').write_text(json.dumps(output,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cal',required=True,choices=('all','ruler'));p.add_argument('--kind',required=True,choices=('angular','global'));p.add_argument('--bits',type=int,default=8,choices=(4,6,7,8));a=p.parse_args()
    replay(a.cal,a.kind,a.bits)

