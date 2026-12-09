"""Explicit full allowed GF seed, BF16 query, omitted row; no development replay input."""
import json
import math
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent/'frozen'))
import finite_root as fr
import numpy as np

n=65536
coef=np.zeros(66*12,dtype='<u4')
q=np.zeros(128)
q[0]=9
a=c=np.zeros(128,dtype='<f4')
M=np.eye(128,dtype='<f4')
sc=-42
units=math.ceil((1+2e-6)*2**42)
obj=dict(a=a,c=c,M=M,lim=1.,tot=units,sc=sc,prior_obs=(1.01,1.),seedhex=coef.tobytes().hex())
freq,coin=fr.gen(coef,0,1)
assert np.all(freq==4) and np.all(coin==0)
qm=np.asarray([127,0],dtype='i1').tobytes()*n
res=fr.upper(fr.header(obj),qm,q,0.,n)
assert 0<res['cap']<1.e-300   # original single unseen k=0 has mass 1 at pivot 0
t=(3+math.cos(1))/4
out=dict(exact_BF16_query_first=9,all_other_query_coords=0,omitted_key='zero vector',
         paid_pivot=0.,nu_upper=1.01,count=n,seed='all 792 little-endian uint32 zero',
         frequencies=[4]*128,actual_omitted_pivot_mass=1.,reported_upper=res['cap'],
         measured_mean=res['mean'],tail=res['tail'],C=res['C'],
         favorable_distance_one_inflation=math.exp(.5)*t**4,
         periodic_distance_two_pi_inflation=math.exp(2*math.pi**2))
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
print(res)
