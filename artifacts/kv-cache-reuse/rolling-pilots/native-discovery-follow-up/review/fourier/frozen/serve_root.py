"""Read the published finite root summaries, then separately enumerate the original native tape and FP32 residuals."""
from finite_root import *
import os, json, sys, argparse
REPO=ROOT
PACK=REPO/'artifacts/kv-cache-reuse/rolling-pilots/regional-hull/finite-dither'
sys.path.insert(0,str(PACK))
# gf32.py exposes compiled linear-dither code in its own archive packet, unused by this root.
# The repository dither issuer imports the module at load only; supply a stub that cannot encode or decode rows.
from types import ModuleType
sys.modules['gf32']=ModuleType('gf32')
import dither_mass as d
def align(n):return (n+127)//128*128
def buy(path,n=None):
 with path.open('rb') as f:
  data=f.read(n) if n is not None else f.read()
 assert n is None or len(data)==n
 return data,align(len(data))
def run(i,counts,core,do_shadow=True,force=False,offset=None):
 d.setup(REPO)
 with np.load(RAW/HISTORY/'layer_17.npz',allow_pickle=False) as z:
  words=z['k'][:,0];v=z['v'][:,0]; qs=d.pr.prior.decode(z['q'][:,:4]);pos=z['query_positions']
 off=[0,383][i] if offset is None else offset;q=qs[off];n=int(pos[off])+1;m=(n-64)//128*128;T=OUT/f'physical-{core}-{i}'
 metadata=[buy(T/'run0.bin')]+[buy(OUT/f'append-{j}.bin') for j in range(1,(m-M0)//128+1)]
 runs=[struct.unpack_from('<4Q',b) for b,_ in metadata]
 assert runs[0][0]==0 and all(r[0]==sum(x[1] for x in runs[:j]) for j,r in enumerate(runs))
 assert sum(r[1] for r in runs)==m and runs[0][2]==POSITIONS[i] and all(r[2]==0 for r in runs[1:])
 rank,rkB=buy(T/'rank.bin');ids=np.r_[np.frombuffer(rank,'<u2').astype(int),np.arange(runs[0][1],m)]
 normblob,nB=buy(OUT/f'norm-{m}.bin');vm=struct.unpack_from('<d',normblob)[0]
 chosen=d.raw_subset(q,words[:n],ids,m,n)
 bounds=[];headers=0;coefB=0;unavailable=None
 for h,num in enumerate(counts):
  hdr,xb=buy(T/f'header{h}.bin');coef,yb=buy(T/f'coeff{h}.bin',2*num)
  headers+=xb;coefB+=yb
  try:
   res=upper(hdr,coef,q[h],chosen['pivot_low'][h],num)
   if not np.isfinite(res['cap']): raise ArithmeticError('nonfinite root upper')
  except (AssertionError,ArithmeticError,ValueError,np.linalg.LinAlgError) as problem:
   unavailable=f'{type(problem).__name__}: {problem}';res={'cap':None}
  bounds.append(res)
 B=None if unavailable is not None else np.array([r['cap'] for r in bounds])*(2 if force else 1)
 vs=d.issuer.ValueStore(v[:n],m);origseed=d.pr.ref.seed_for(('smollm3','pg19',NOMINAL,17,0,n-1),0)
 issue=d.issue(q,vs,ids,m,n,chosen,B,origseed,vm)
 other=sum(s for _,s in metadata)
 side=rkB+headers+coefB+other
 keyB=side+(len(ids)+n-m)*256
 rl=d.iv.positive_sum_bounds(chosen['ends'][0])[0]
 ordinary=None if B is None else [float(d.iv.up(b/d.iv.down(b+r))) for b,r in zip(B,rl,strict=True)]
 baseline=next((r for r in CASE['rows'] if r['offset']==off),None)
 result=dict(nominal=NOMINAL,calibration=list(CAL),phase=i,archive_sha256=CASE['archive_sha256'],original_ordinary_fraction_upper=ordinary,service_domain_failure=unavailable,offset=off,pool=m,visible=n,raw_sealed_rows=len(ids),recent_sealed=int(m-M0),untouched_complement=M0-core-EXTRA,
  input_frequencies=counts,per_head= bounds,pivot=chosen['winners'].tolist(),rank_B=rkB,header_B=headers,coefficient_B=coefB,descriptor_B=other,
  attempted_query_K=keyB,norm_B=nB,baseline_K=baseline['split']['query_K_B'] if baseline else None,baseline_V=baseline['common']['V_B'] if baseline else None,issued=issue['issued'])
 if issue['issued']:
  if do_shadow:
   report=d.audit(q,words[:n],v[:n],ids,m,n,origseed,B,issue,chosen,B)
   result['independent_dense_shadow']=report
  result.update(query_K=keyB,query_V=issue['values'],stops=issue['stops'],checks=issue['checks'],output_sha256=d.sha(issue['words'].astype('<f4').tobytes()))
 else:
  completion=d.complete(q,words[:n],v[:n],m,chosen,vs,side)
  result.update(query_K=completion['K_B'],query_V=completion['V_B'],failed=issue['reason'],complete=completion)
 result['margin_joint']=result['baseline_K']+result['baseline_V']-result['query_K']-result['query_V'] if baseline else None
 print(off,counts,result['issued'],result.get('stops'),result['query_K'],result['query_V'],result['margin_joint'],flush=True)
 return result
def publish_norms():
 d.setup(REPO)
 with np.load(RAW/HISTORY/'layer_17.npz',allow_pickle=False) as z:
  v=z['v'][:,0]
 norm=0.
 for start in (0,M0,M0+128,M0+256):
  count=M0 if not start else 128
  if start: OUT.joinpath(f'append-{1+(start-M0)//128}.bin').write_bytes(struct.pack('<4Q',start,128,0,0)+bytes(96))
  norm=max(norm,float(d.iv.norm_bounds(d.pr.prior.decode(v[start:start+count]))[1].max()))
  OUT.joinpath(f'norm-{start+count}.bin').write_bytes(struct.pack('<d',norm)+bytes(120))

if __name__=='__main__' and sys.argv[1:] == ['--publish-norms']:
 publish_norms()
 sys.exit(0)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--phase',type=int,required=True);ap.add_argument('--counts',type=int,nargs=4,required=True);ap.add_argument('--core',type=int,default=CORE);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--offset',type=int,choices=[0,127,255,383]);ap.add_argument('--no-shadow',action='store_true');ap.add_argument('--coarsen',action='store_true');a=ap.parse_args();z=run(a.phase,a.counts,a.core,not a.no_shadow,a.coarsen,a.offset);a.out.write_text(json.dumps(z,indent=2,sort_keys=True)+'\n')
