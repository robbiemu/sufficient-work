"""Exercise the frozen root consumer and its original gate at growing append-only native prefixes."""
from serve_root import *
import tempfile

def bf(x):
 f=np.asarray(x,dtype='<f4')
 u=f.view('<u4')
 assert np.all((u&65535)==0)
 return (u>>16).astype('<u2')
def keys_and_values(m):
 q=np.zeros((4,128))
 for h in range(4):q[h,h]=8.
 k=np.zeros((m+64,128),dtype='<u2');v=np.zeros_like(k);v[:,16]=bf(1.)
 for s in range(8,m.bit_length()):
  start=2**s
  k[start:min(start+64,len(k)),:4]=bf(float(s*s))
 for s in range(7,m.bit_length()):
  # Individual non-sink rows within the trailing half of an epoch have opposite values.
  j=2**s+77
  if j<len(v):v[j,16]=bf(-1.)
 return q,k,v
def publish_at(m,work):
 q,k,v=keys_and_values(m);decoded=native(k[:m])
 # Every current and historical rank is given by these stored quarter-unit query anchors.
 # Sealed positive-score sinks precede zero keys, then native row ID breaks ties.
 r=min(m,max(CORE+EXTRA,64*m.bit_length()))
 scores=decoded[:,:4].max(1)/2
 ids=np.sort(np.argsort(-scores,kind='stable')[:r]);outside=np.ones(m,bool);outside[ids]=False
 assert (decoded[outside]==0).all()
 rank=ids.astype('<u2').tobytes();(work/'rank.bin').write_bytes(rank)
 (work/'directory.bin').write_bytes(struct.pack('<4Q',0,m,m+63,r)+bytes(96))
 # All omitted transformed phases are exactly equal. Combine their identical integer masses
 # before computing the Fourier coefficient. Its real part is one, imaginary part zero.
 # Every offline pair observation is exactly one, so ν=1 is proved by this equality.
 weight=int(math.ceil(float(iv.exp_bounds(np.asarray(0.),np.asarray(1e-6))[1])*2**42))
 tab=trig(np.arange(KEYPH),KEYPH)
 for h in range(4):
  aa=np.zeros(128,'<f4');aa[h]=.5
  obj=dict(a=aa,c=np.zeros(128,'<f4'),M=np.eye(128,dtype='<f4'),lim=0.,tot=(m-r)*weight,sc=-42,
           prior_obs=(1.,1.),seedhex=hashlib.shake_256(f'K Li root finite characteristic f0 per phase 0, head {h}, version 1'.encode()).hexdigest(66*12*4),
           zi=np.zeros((1,128),'i4'),alpha=np.array([1.]))
  (work/f'head{h}.bin').write_bytes(header(obj))
  (work/f'coef{h}.bin').write_bytes(write_coeff(obj,65536,*tab))
 (work/'norm.bin').write_bytes(struct.pack('<d',float(d.iv.norm_bounds(native(v[:m]))[1].max()))+bytes(120))
 return q,k,v
def one(m,work):
 q,k,v=publish_at(m,work)
 desc,db=buy(work/'directory.bin');_,size,_,ct=struct.unpack_from('<4Q',desc);assert size==m
 rr,rb=buy(work/'rank.bin');ids=np.frombuffer(rr,'<u2').astype(int);assert len(ids)==ct
 chosen=d.raw_subset(q,k,ids,m,len(k)); bb=[];side=db+rb
 for h in range(4):
  hbuf,hs=buy(work/f'head{h}.bin');coef,cs=buy(work/f'coef{h}.bin')
  cap=upper(hbuf,coef,q[h],chosen['pivot_low'][h],65536);bb.append(cap['cap']);side+=hs+cs
 B=np.asarray(bb);vs=d.issuer.ValueStore(v,m);vm=struct.unpack_from('<d',buy(work/'norm.bin')[0])[0]
 seed=d.pr.ref.seed_for(('finite-root','growth',m,17,0,m+63),0)
 issued=d.issue(q,vs,ids,m,len(k),chosen,B,seed,vm)
 if not issued['issued']:
  return dict(m=m,issued=False,complete=d.complete(q,k,v,m,chosen,vs,side),reason=issued['reason'])
 check=d.audit(q,k,v,ids,m,len(k),seed,B,issued,chosen,B)
 ret=dict(m=m,issued=True,rank_rows=len(ids),unopened=m-len(ids),pivot=chosen['winners'].tolist(),root_B=B.tolist(),
  K_B=side+256*(len(ids)+64),V_B=issued['values'],norm_B=128,stops=issued['stops'],clock_nodes=issued['clock_visits'],
  sample_dense_ordinary=check['actual_ordinary_upper'],worst_RMS=max(z['original_word_RMS_upper'] for z in issued['checks']),
  output_sha256=d.sha(issued['words'].astype('<f4').tobytes()),word_allow_lower=[z['ordinary_allowance_lower'] for z in issued['checks']])
 return ret
if __name__=='__main__':
 d.setup(REPO);a=argparse.ArgumentParser();a.add_argument('output',type=Path);params=a.parse_args()
 with tempfile.TemporaryDirectory() as t:
  rows=[]
  for m in (8192,16384,32768,65536):
   rows.append(one(m,Path(t)));print(rows[-1],flush=True)
 params.output.write_text(json.dumps(rows,indent=2)+'\n')
