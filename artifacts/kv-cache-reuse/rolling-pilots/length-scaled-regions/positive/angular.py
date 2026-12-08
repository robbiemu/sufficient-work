"""Fixed-maximizer sign-hash control. Files persist as aligned little-endian table arrays."""
from inputs import *
from positive import ceiling,run,publish_reservoir
import math
HERE=Path(__file__).resolve().parent
K=14;T=80;Q=2048;SEED=71906848
# Sample each signed plane coordinate through a finite positive dyadic table on j/2048, -12Q<=j<=12Q.
# Midpoint integral error for exp(-x*x/2) on a width h bin is <=h^3/24, since |f''|<=1.
# Across the 49153 bins, normalization, negligible clipped Gaussian tails and dyadic rounding,
# total variation per coordinate is <2/Q^2+1e-9. The two Gaussian sign rounding errors have
# probability <=2 sqrt(2/pi)*sqrt(128)/(2Q); add 128 times the coordinate TV and the clipped
# Gaussian tail. This is <.00447. For r<=.7||u|| the finite one-bit collision exceeds 187/250.
@lru_cache
def plane_law():
    ticks=np.arange(-12*Q,12*Q+1,dtype='i8')
    ex=-ticks.astype(float)**2/(2*Q**2)
    low,up=root.iv.exp_bounds(ex,ex)
    mass=np.ceil(np.ldexp(up,40)).astype('u8')
    assert np.all(mass.astype(float)-np.ldexp(low,40)<2) and np.all(mass>=1)
    return np.cumsum(mass,dtype='u8')
def finite_planes(rng):
    cdf=plane_law();ranks=rng.integers(int(cdf[-1]),size=(128,T,K),dtype='u8')
    return (np.searchsorted(cdf,ranks,side='right')-12*Q).astype('<i2')
def proved():
    from fractions import Fraction
    p=Fraction(187,250)
    pj=p**K+K*(1-p)*p**(K-1)
    assert (1-pj)**T < Fraction(1,2000)
def codes(zi,G):
    product=zi.astype('f8')@G.astype('f8')
    assert np.abs(zi).max()*128.*np.abs(G).max()<2**53
    return np.sum((product.reshape(len(zi),-1,K)>=0)*np.left_shift(1,np.arange(K)),axis=2).astype('<u2')
def publish(cal,off,h):
    ids,zi,_,_,_=positive_material(cal,off,h);place=HERE/'lsh'/cal/str(off)/str(h);place.mkdir(parents=True,exist_ok=True)
    rng=np.random.Generator(np.random.PCG64(SEED+100*off+h))
    g=finite_planes(rng);(place/'planes').write_bytes(g.tobytes())
    with (place/'directory').open('wb') as do,(place/'postings').open('wb') as po:
        for start in range(0,T,8):
            c=codes(zi,g[:,start:start+8].reshape(128,-1))
            for col in c.T:
                cnt=np.bincount(col,minlength=1<<K)
                offv=np.r_[0,cnt.cumsum()].astype('<u4').tobytes();ix=ids[np.argsort(col,kind='stable')].astype('<u2').tobytes()
                do.write(offv+bytes(ceiling(len(offv))-len(offv)))
                po.write(ix+bytes(ceiling(len(ix))-len(ix)))
    return place
def locate(cal,off,h,place,operands=None,header_path=None):
    # No complement vector materialization or per-row query scan in this function; raw keys are read only for addressed candidates.
    if operands is None:
        bank=aligned/('65536-'+cal)/f'physical-7000-{int(off==255)}'
        _,_,q,_=live()
        path=(bank/f'header{h}.bin') if header_path is None else header_path
        with path.open('rb') as f: hbuf=f.read(1024+128*128*4+20)
        a=np.frombuffer(hbuf,'<f4',128,0).astype(float);c=np.frombuffer(hbuf,'<f4',128,512).astype(float);M=np.frombuffer(hbuf,'<f4',128*128,1024).reshape(128,128).astype(float)
        u=np.linalg.solve(M,q[off,h]/np.sqrt(128)-a);ui=np.rint(u*(root.QPH/(2*np.pi))).astype('i8')
    else:
        c,M,ui=operands
    unorm=math.sqrt(int(ui@ui))*2*np.pi/root.QPH
    radix=(1<<K);directory_stride=ceiling(4*(radix+1));post_stride=ceiling(2*57256)
    assert abs(int(ui@ui))<2**53 and 0<unorm<50
    radius=math.floor(.7*unorm*256*(1-1e-12))/256
    g=np.fromfile(place/'planes','<i2').reshape(128,T*K);qs=codes(ui.reshape(1,-1),g).ravel()
    dl=set();pl=set();ids=[];records=0
    with (place/'directory').open('rb') as df, (place/'postings').open('rb') as pf:
        for t,code in enumerate(qs):
            for j in range(-1,K):
                key=int(code) if j<0 else int(code)^(1<<j)
                offset=t*directory_stride+4*key
                df.seek(offset);st,en=map(int,np.frombuffer(df.read(8),'<u4'));dl.update(range(offset//128,(offset+7)//128+1))
                if en==st:continue
                addr=t*post_stride+2*st; cnt=(en-st)*2
                pf.seek(addr);ids.extend(np.frombuffer(pf.read(cnt),'<u2').tolist());records+=en-st
                pl.update(range(addr//128,(addr+cnt-1)//128+1))
    cand=np.unique(ids).astype(int)
    return dict(cal=cal,off=off,h=h,angular_threshold=radius,candidate_record_count=records,unique_candidates=len(cand),candidate_ids=cand,directory_lines=len(dl),postings_lines=len(pl),query_overhead_B=128*(len(dl)+len(pl))+ceiling((place/'planes').stat().st_size),publication_B=sum((place/filename).stat().st_size for filename in ('planes','directory','postings'))), (c,M,ui)
def read_branch(cal,off,h,place,header_path=None):
    info,(c,M,ui)=locate(cal,off,h,place,header_path=header_path)
    cand=info.pop('candidate_ids');kw=live()[0];radius=info['angular_threshold']
    zint=np.rint(((root.native(kw[cand])-c)@M)*(root.KEYPH/(2*np.pi))).astype('i8');diff=zint*(root.QPH//root.KEYPH)-ui
    if len(cand): assert np.max(np.abs(diff))<2**22 and 128*int(np.abs(diff).max())**2<2**53
    squared=np.sum(diff*diff,axis=1)
    minimum=math.sqrt(int(squared.min()))*2*np.pi/root.QPH if len(cand) else 1e99
    paid_lower=max(0.,minimum*(1-1e-12)-1/32)
    return dict(**info,radius=min(radius,paid_lower),cert_success=True,closest_candidate=minimum,read_ids=cand.tolist())
