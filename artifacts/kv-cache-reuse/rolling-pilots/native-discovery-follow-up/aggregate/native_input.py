"""Frozen external calibration and rank mask, with only cold key rows exposed to the publisher."""
import hashlib
import json
import math
import os
from pathlib import Path
import numpy as np
O=Path(__file__).resolve().parent
RAW=Path(os.environ['K_ROOT_RAW'])
CONFIG=Path(os.environ['K_ROOT_CONFIG'])
ROOT=Path(os.environ['K_ROOT_REPO'])
OUT=Path(os.environ['K_ROOT_OUTPUT'])
CAL=('pg19-16384','pg19-32768','ruler-16384','ruler-32768','ruler-65536')
NOMINAL=int(os.environ.get('K_ROOT_LENGTH','65536'))
assert NOMINAL in (16384,32768,65536)
if os.environ.get('K_ROOT_CAL','all')=='ruler': CAL=tuple(t for t in CAL if t.startswith('ruler-'))
POSITIONS=(NOMINAL-448,NOMINAL-65)
M0=NOMINAL-512
HISTORY=f'pg19-{NOMINAL}'
CASE=next(c for c in json.loads((ROOT/'artifacts/kv-cache-reuse/rolling-pilots/bound-slack/ladder/ladder-pg19-v2.json').read_text())['cases'] if c['nominal']==NOMINAL)
def native(x):
 return (x.astype('<u4')<<16).view('<f4').astype(float)
def rot(x,t,f):
 a,b=np.split(x,2,axis=-1);co=np.cos(t*f);si=np.sin(t*f)
 return np.concatenate((a*co-b*si,a*si+b*co),axis=-1)
def lse(x):
 a=x.max()
 return a+np.log(np.exp(x-a).sum())
def lc(x):
 a=x.max()
 return np.exp(x-a)/np.exp(x-a).sum()
def corth(x):
 e,u=np.linalg.eigh((x+x.T)*.5)
 return (u*np.sqrt(np.maximum(e,e.max()*1e-8)))@u.T
def publisher_input(i):
 phase=POSITIONS[i];meta=json.loads((RAW/HISTORY/'manifest.json').read_text())
 assert hashlib.sha256(CONFIG.read_bytes()).hexdigest()==meta['checkpoint_sha256']['config.json']
 cfg=json.loads(CONFIG.read_bytes());assert cfg['no_rope_layers'][17] and cfg['rope_scaling'] is None
 f=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype(float)
 stages=[]
 for source in CAL:
  with np.load(RAW/source/'layer_17.npz',allow_pickle=False) as z:
   tr=native(z['q'][:,:4]);pos=z['query_positions']
  stage=rot(tr,-pos[:,None,None],f)
  stages.append(stage)
  if source=='ruler-65536':anchor=rot(stage.mean(0),phase,f)/np.sqrt(128)
 ext=rot(np.concatenate(stages).reshape(-1,128),phase,f).reshape(-1,4,128)/np.sqrt(128)
 with (RAW/HISTORY/'layer_17.npz').open('rb') as source:
  assert hashlib.file_digest(source,'sha256').hexdigest()==CASE['archive_sha256']
 with np.load(RAW/HISTORY/'layer_17.npz',allow_pickle=False) as z:
  keys=native(z['k'][:M0,0])
 sc=anchor@keys.T;sco=sc-sc[:,:1];sco[0]+=np.log(2.)
 idx=np.argsort(-sco.max(0),kind='stable')
 return keys,idx,anchor,ext
def calibrated(i,core,extra):
 k,idx,aa,ext=publisher_input(i)
 mats=[];cs=[];wp=[]
 main=np.ones(len(k),bool);main[idx[:core]]=False
 for h in range(4):
  a=aa[h];alpha=lc(k[main]@a);c=alpha@k[main]
  dx=k[main]-c;ckp=(dx*alpha[:,None]).T@dx;root=corth(ckp);ir=np.linalg.inv(root)
  dc=ext[:,h]-ext[:,h].mean(0)
  t=corth(corth(root@(dc.T@dc/len(dc))@root))
  M=1.04*ir@t
  zz=(k-c)@M;ar=k@a;z2=(zz*zz).sum(axis=1)
  cost=ar+z2*.5;wp.append(cost-lse(cost[main]))
  mats.append(M);cs.append(c)
 if extra:
  high=np.flatnonzero(main)[np.argsort(-np.vstack(wp)[:,main].max(0),kind='stable')[:extra]]
  main[high]=False
 return k,np.flatnonzero(~main),np.flatnonzero(main),aa,mats,cs
