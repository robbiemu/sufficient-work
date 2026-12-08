"""Derive the actual original weighted-RMS ceiling on each accepted head from its purchased gate state."""
import argparse, os, sys, json
from pathlib import Path
from fractions import Fraction as F
import math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import serve_root as r
import numpy as np
def run(i):
 d=r.d;orig=d.setup;seen=[]
 def capture(repo):
  orig(repo);old=d.approx.allowed_mass
  def calculated(record,word,vmax,ret,ncap):
   allow=old(record,word,vmax,ret,ncap)
   seen.append((record,d.sha(word.astype('<f4').tobytes()),word.copy(),vmax,ret,ncap))
   return allow
  d.approx.allowed_mass=calculated
 d.setup=capture
 try:out=r.run(i,[65536]*4,7000)
 finally:d.setup=orig
 if not out['issued']:return out
 data=[]
 for rec,stat,j in zip(out['checks'],out['per_head'],out['stops'],strict=True):
  B=F(float(stat['cap']))
  record,key,y,vmax,ret,ncap=next(e for e in seen if e[0]['level']==j and e[1]==rec['word_sha256'])
  eq=min(F(record['Q_lower']),F(ret[1])*F(ncap)**2)
  ny=F(float(d.iv.norm_bounds(y.astype(float))[1]));A=tuple(map(F,record['A']))
  rad=F(record['arithmetic_residual_upper'])+F(record['bennett_radius_upper'])
  dist=F(record['output_center_distance_upper'])
  direct=[];rat=[]
  for den in map(F,ret):
   root=d.approx.root_lower(den*eq)
   l=rad+max(abs(den-A[0]),abs(den-A[1]))*dist
   direct.append((l+B*(F(vmax)+ny))/root);rat.append(l/root)
  ro=max(rat);sq=ro**2+B/F(ret[0])*(1+ro)**2;far=math.sqrt(float(sq))
  while F(far)**2<sq:far=math.nextafter(far,math.inf)
  bound=d.gate.float_up(min(max(direct),F(far)))
  assert bound<=.05
  data.append(dict(stop=j,retained_bound=d.gate.float_up(ro),direct=d.gate.float_up(max(direct)),cauchy=far,original_certified_upper=bound,output_sha256=key))
 return dict(offset=out['offset'],source=out['output_sha256'],bounds=data)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('dest',type=Path);opt=a.parse_args()
 opt.dest.write_text(json.dumps([run(i) for i in [0,1]],indent=2)+'\n')
