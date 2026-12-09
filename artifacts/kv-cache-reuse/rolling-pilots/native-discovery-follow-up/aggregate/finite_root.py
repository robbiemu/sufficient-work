from native_input import *
import argparse
import ctypes, struct
from fractions import Fraction as F
import sys
sys.path.insert(0,str(ROOT/'scripts'))
import kv_cert_intervals as iv
L=ctypes.CDLL(str(OUT/'seed.dylib'))
L.gen.argtypes=[ctypes.c_void_p,ctypes.c_uint32,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
KEYPH=4096
QPH=1<<20
CORE=7000
EXTRA=768
def trig(ph,den):
 # Quadrant reduction on integer turns, Taylor on [-pi/4,pi/4]; per-value absolute error below 1e-13.
 ix=np.asarray(ph,dtype='i8')%den
 quarter=den//4
 near=(ix+quarter//2)//quarter
 t=(ix-near*quarter)*(2*np.pi/den); t2=t*t
 sn=t.copy();cs=np.ones_like(t);ut=t.copy();uc=np.ones_like(t)
 for j in range(1,10):
  ut=ut*(-t2/((2*j)*(2*j+1)));uc=uc*(-t2/((2*j-1)*(2*j)))
  sn+=ut;cs+=uc
 z=near%4
 return np.where(z%2==0,cs,-sn)*np.where(z//2==0,1.,-1.),np.where(z%2==0,sn,cs)*np.where(z//2==0,1.,-1.)
def epos(v,n,d=0.002):
 # Twelve-wise central moment majorant. FCt: cumulants for n independent centered variables with absolute bound 2 and variance v.
 # n v times the compound-Poisson jump moments 2^(j-2); union-free fixed bound.
 var=n*v
 sig=math.sqrt(var)
 base=[1.,0.]
 for r in range(2,13):
  base.append(sum(math.comb(r-1,j-1)*var*2.1**(j-2)*base[r-j] for j in range(2,r+1)))
 choices=[]
 for shift in np.arange(0,4.01,.05)*sig:
  mom=sum(math.comb(12,r)*base[r]*shift**(12-r) for r in range(13))
  choices.append(((mom/d)**(1/12)-shift,float(shift)))
 nominal,shift=min(choices);shift=F(shift)
 rad=nominal/n*(1+1e-11);v0=F(float(v)); bound=F(21,10)
 m=[F(1),F(0)]
 for r in range(2,13):
  m.append(sum(math.comb(r-1,j-1)*n*v0*bound**(j-2)*m[r-j] for j in range(2,r+1)))
 numerator=sum(math.comb(12,r)*m[r]*shift**(12-r) for r in range(13))
 assert 500*numerator<=(n*F(rad)+shift)**12
 return rad
def seed(seedhex):
 return np.frombuffer(bytes.fromhex(seedhex),dtype='<u4')
def gen(coeff,start,count):
 f=np.empty((count,128),dtype='i1');z=np.empty((count,2),dtype='u4')
 L.gen(coeff.ctypes.data,start,count,f.ctypes.data,z.ctypes.data)
 return f,z
def meanstat(prob,zi,h,i,n=1<<20):
 # Positive trigonometric polynomial with 4 independent digit summands. Bound normalized |E|² via independent random pairs.
 rng=np.random.Generator(np.random.PCG64(528145+1009*i+h))
 prob=np.asarray(prob,dtype='u8');cdf=prob.cumsum(dtype='u8');total=int(cdf[-1])
 co,_=trig(np.arange(KEYPH),KEYPH);bank=np.minimum(1.,((3+co+1e-13)/4)**4+2e-14)
 s=0.
 for start in range(0,n,4096):
  rank=rng.integers(total,size=(2,4096),dtype='u8');ids=np.searchsorted(cdf,rank,side='right')
  terms=bank[(zi[ids[0]]-zi[ids[1]])%KEYPH]
  s+=np.minimum(1.,terms.prod(1)*(1.+1e-12)).sum()
 avg=s/n+1e-11
 z=7.601/(2*n)  # ln(2000) < 7.601
 return float((np.sqrt(avg+z)+np.sqrt(z))**2*(1+1e-12)),float(avg)
def wf(root,phase,core,extra):
 k,ids,om,aa,mats,cs=calibrated(phase,core,extra)
 # Hold two immutable rank masks, core and complement; all newest appended sealed rows paid at read.
 maps=[]
 for h in range(4):
  M=mats[h].astype('<f4'); c=cs[h].astype('<f4'); a=aa[h].astype('<f4')
  kk=k[om]; dx=kk-c; xx=dx@M.astype(float); zi=np.rint(xx*(KEYPH/(2*np.pi))).astype('i4')
  limit=np.abs(dx).max(); Qlimit=np.abs(xx).max()
  assert limit<1000 and Qlimit<100 and np.abs(M).max()<100 and np.abs(a).max()<20 and np.abs(c).max()<100
  # For supported sizes, absolute native dot error here is below 5e-7 even if every term attains its maximal supported magnitude.
  zf=(2*np.pi/KEYPH)*zi; logr=kk@a.astype(float)+(zf*zf).sum(1)/2
  assert np.abs(kk).max()<1000 and np.abs(logr).max()<100 and len(kk)<=65536
  sc=int(math.ceil(float(logr.max()/math.log(2))))-42
  assert 2.**-42*128*(np.abs(dx).max()+1)*(np.abs(M).max()+1)+1e-10<5e-7
  assert 2.**-42*128*((np.abs(kk).max()+1)*(np.abs(a).max()+1)+(np.abs(zf).max()+1)**2)+1e-10<1e-6
  upper_units=iv.exp_bounds(np.asarray(logr),iv.up(logr+1e-6))[1]
  units=np.ceil(np.ldexp(upper_units,-sc)).astype('u8')
  assert units.max()<=2**43 and units.min()>=1
  tot=int(units.sum(dtype='u8'));alpha=units.astype(float)/tot
  prior_obs=meanstat(units,zi,h,phase)
  seedhex=hashlib.shake_256(f'K Li root finite characteristic f0 per phase {phase}, head {h}, version 1'.encode()).hexdigest(66*12*4)
  maps.append(dict(a=a,c=c,M=M,zi=zi,lim=float(np.ceil(limit+1e-10)),tot=tot,sc=sc,alpha=alpha,prior_obs=prior_obs,seedhex=seedhex))
 return maps,ids,om
def header(obj):
 # Explicitly aligned little-endian prototype payload.
 return obj['a'].astype('<f4').tobytes()+obj['c'].astype('<f4').tobytes()+obj['M'].astype('<f4').tobytes()+struct.pack('<dqid',obj['lim'],obj['tot'],obj['sc'],obj['prior_obs'][0])+bytes.fromhex(obj['seedhex'])
def recover(buf):
 a=np.frombuffer(buf,'<f4',128,0).astype(float);c=np.frombuffer(buf,'<f4',128,512).astype(float)
 M=np.frombuffer(buf,'<f4',128*128,1024).reshape(128,128).astype(float)
 off=1024+128*128*4;lim,tot,sc,nu=struct.unpack_from('<dqid',buf,off);cf=np.frombuffer(buf,'<u4',66*12,off+28)
 return a,c,M,lim,tot,sc,nu,cf
def write_coeff(obj,num,co,si):
 zi=obj['zi'].astype('f4');alpha=obj['alpha'];out=np.empty((num,2),dtype='i1');cf=seed(obj['seedhex'])
 assert np.abs(zi).max()*4*128<2**24
 t=np.stack((co,si),axis=-1).view('complex128').reshape(-1)
 for st in range(0,num,128):
  freq,dith=gen(cf,st,128)
  ph=(freq.astype('f4')@zi.T).astype('i4')&(KEYPH-1)
  comp=t[ph]@alpha
  v=np.stack((comp.real,comp.imag),axis=1)*127
  z=np.floor(v);frac=v-z
  out[st:st+128]=(z+(dith.astype(float)*2**-32<frac)).clip(-127,127).astype('i1')
 return out.tobytes()
def upper(buf,coeff,q,piv,num):
 a,c,M,lim,tot,sc,nu,cf=recover(buf);d=q/np.sqrt(128)-a
 u=np.linalg.solve(M,d); ui=np.rint(u*(QPH/(2*np.pi))).astype('i4');ur=ui*(2*np.pi/QPH)
 assert np.abs(ur).max()<50 and np.abs(ui).max()*128*4<2**53 and np.abs(q).max()<100
 # Error in numeric d, the matrix residual, feature-angle pi, and scalar prefactor is charged by the explicit allowance.
 sl,su=iv._inverse_sqrt_bounds(128)
 dl=iv.down(iv.down(np.minimum(q*sl,q*su))-a);du=iv.up(iv.up(np.maximum(q*sl,q*su))-a)
 pil,piu=math.nextafter(np.pi,-math.inf),math.nextafter(np.pi,math.inf)
 u0=np.ldexp(ui.astype(float),1-20)
 ul=iv.down(np.minimum(u0*pil,u0*piu));uu=iv.up(np.maximum(u0*pil,u0*piu))
 pl=iv.down(np.minimum(M*ul[None,:],M*uu[None,:]));pu=iv.up(np.maximum(M*ul[None,:],M*uu[None,:]))
 wl=iv.sum_bounds(pl)[0];wu=iv.sum_bounds(pu)[1]
 err=iv.up(np.maximum(np.abs(iv.down(dl-wu)),np.abs(iv.up(du-wl))))
 umax=np.maximum(np.abs(ul),np.abs(uu))
 acc=iv.up(lim*iv.positive_sum_bounds(err)[1])
 diff=iv.up(acc+iv.up(iv.positive_sum_bounds(umax)[1]*iv.up(piu/KEYPH+5e-7)))
 cdu=iv.sum_bounds(iv.up(np.maximum(c*dl,c*du)))[1]
 sq=iv.positive_sum_bounds(iv.up(umax*umax))[1]/2
 expl=iv.up(iv.up(iv.up(cdu-piv)+sq)+diff)
 if not np.isfinite(expl):raise ArithmeticError('nonfinite exponential')
 scale=iv.up(np.ldexp(iv.up(float(tot)),sc))
 C=float(iv.up(iv.exp_bounds(expl,expl)[1]*scale))
 x=np.frombuffer(coeff,'i1',2*num).reshape(-1,2).astype(float)/127
 ph=[]
 for st in range(0,num,512):
  f,_=gen(cf,st,min(512,num-st));ph.append(f.astype('i8')@ui.astype('i8'))
 co,si=trig(np.concatenate(ph),QPH)
 obs=(x[:,0]*co+x[:,1]*si)
 # Conditional stochastic rounding adds <= 2/(4*127^2). Residual bias from approximate coefficient and discrete coin <
 # 1.1e-9 per component for supported sizes. Independent rounding across components is not needed for the squared complex norm.
 vu=float(iv.up(nu+1/(2*127**2)+1e-8))
 # |X-EX| <= 2 since E X >= -3e-9 and the expectation of the unrounded feature lies in [0,1].
 tail=epos(vu,num)
 ou=float(iv.up(iv.sum_bounds(obs)[1]/num))
 b=iv.up(C*iv.up(iv.up(ou+3e-9)+tail))
 assert C>0 and np.abs(obs).max()<1.42
 return dict(cap=float(np.nextafter(max(0.,b)*(1+1e-9),np.inf)),C=C,std=C*obs.std(),mean=C*obs.mean(),vu=vu,tail=C*tail)
def made(i,num,core):
 maps,ids,om=wf(OUT,i,core,EXTRA);T=OUT/f'physical-{core}-{i}';T.mkdir(exist_ok=True)
 (T/'rank.bin').write_bytes(ids.astype('<u2').tobytes());tab=trig(np.arange(KEYPH),KEYPH)
 (T/'run0.bin').write_bytes(struct.pack('<4Q',0,M0,POSITIONS[i],len(ids))+bytes(96))
 for h,obj in enumerate(maps):
  (T/f'header{h}.bin').write_bytes(header(obj))
  print('writer',i,h,'audit',obj['prior_obs'],'start',flush=True)
  (T/f'coeff{h}.bin').write_bytes(write_coeff(obj,num,*tab));print('done',i,h,num,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--phase',type=int,required=True);ap.add_argument('--num',type=int,default=65536);ap.add_argument('--core',type=int,default=CORE)
 a=ap.parse_args();assert a.num%128==0 and 0<a.num<=2**32
 made(a.phase,a.num,a.core)
