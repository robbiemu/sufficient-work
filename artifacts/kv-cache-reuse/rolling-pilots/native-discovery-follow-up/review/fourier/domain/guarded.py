"""Publish completed phase snapshots atomically, including disabled-phase dense service."""
from pathlib import Path
import json
import os
import struct
import sys
import tempfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'packet'))
import finite_root as f
import serve_root as r

DISABLED=(1<<64)-1

def build_phase(target,phase,pool,num=65536,core=7000):
 """target is a fresh snapshot path with exact K/V already maintained by its caller."""
 target=Path(target);target.mkdir(exist_ok=True,parents=True)
 public=target/f'physical-{core}-{phase}'
 if public.exists():raise FileExistsError(public)
 with tempfile.TemporaryDirectory(dir=target) as temporary:
  stage=Path(temporary);previous=f.OUT;f.OUT=stage
  reason=None
  try:
   f.made(phase,num,core)
  except (AssertionError,ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
   reason=type(exc).__name__+': '+str(exc)
  finally:f.OUT=previous
  partial=stage/public.name
  sunk=sum(r.align(x.stat().st_size) for x in partial.glob('*.bin'))
  if reason is None:
   os.rename(partial,public)
   return dict(enabled=True,published_B=sunk,sunk_partial_B=0)
  disabled=stage/'disabled';disabled.mkdir()
  descriptor=struct.pack('<4Q',0,pool,f.POSITIONS[phase],DISABLED)+bytes(96)
  (disabled/'run0.bin').write_bytes(descriptor)
  os.rename(disabled,public)
  return dict(enabled=False,reason=reason,published_B=128,sunk_partial_B=sunk,
   direct_K_B_input_if_fit_had_read_all_keys=pool*256)

def disabled_completion(descriptor,q,k,v,common_norm):
 start,pool,phase,nr=struct.unpack_from('<4Q',descriptor)
 assert start==0 and nr==DISABLED and len(k)==len(v) and pool<=len(k)
 r.d.setup(r.REPO)
 words,err=r.d.dense_words(q,r.d.pr.prior.decode(k),r.d.pr.prior.decode(v),r.d.iv,r.d.gate)
 return dict(issued=False,reason='disabled root',query_K=128+len(k)*256,
  query_V=len(v)*256,norm_B=common_norm,output_sha256=r.d.sha(words.astype('<f4').tobytes()),original_RMS_upper=err,
  full_original_rows=len(k),unopened_ordinary_mass=0,missed_HT=0,missed_count=0)

def select_or_dense(target,i,off,counts,core=7000):
 # A positive descriptor belongs to the frozen positive reader. Its first acquisition
 # is passed to that reader as a staged line and appears exactly once in its normal ledger.
 root=Path(target);descriptor,price=r.buy(root/f'physical-{core}-{i}'/'run0.bin')
 if struct.unpack_from('<4Q',descriptor)[3]!=DISABLED:
  original=r.buy;original_out=r.OUT
  def staged(path,n=None):
   if path==root/f'physical-{core}-{i}'/'run0.bin':return descriptor,price
   return original(path,n)
  r.buy=staged;r.OUT=root
  try:return r.run(i,counts,core,offset=off)
  finally:r.buy=original;r.OUT=original_out
 with np.load(f.RAW/f.HISTORY/'layer_17.npz',allow_pickle=False) as z:
  n=int(z['query_positions'][off])+1;m=(n-64)//128*128
  k=z['k'][:n,0];v=z['v'][:n,0];q=f.native(z['q'][off,:4])
 _,nb=r.buy(root/f'norm-{m}.bin')
 return disabled_completion(descriptor,q,k,v,nb)

def fixture():
 import native_input as ni
 m=8192; keys=np.zeros((m,128),float)
 a=np.zeros((4,128));a[:,0]=1
 ext=np.repeat(a[None],12,axis=0)
 orig=ni.publisher_input
 with tempfile.TemporaryDirectory() as tmp:
  ni.publisher_input=lambda phase:(keys,np.arange(m),a,ext)
  try:publication=build_phase(tmp,0,m)
  finally:ni.publisher_input=orig
  folder=Path(tmp)/'physical-7000-0'
  assert publication['reason'].startswith('LinAlgError') and list(folder.iterdir())==[folder/'run0.bin']
  desc,b=r.buy(folder/'run0.bin');assert b==128
  k=np.zeros((m+64,128),dtype='<u2');v=k.copy();v[::2,16]=0x3f80;v[1::2,16]=0xbf80
  norm=Path(tmp)/'norm.bin';norm.write_bytes(struct.pack('<d',1.)+bytes(120))
  _,nb=r.buy(norm)
  outcome=disabled_completion(desc,a,k,v,nb)
  assert outcome['query_K']==(m+64)*256+128 and outcome['query_V']==(m+64)*256
  assert max(outcome['original_RMS_upper'])<=.05
  return dict(publication=publication,dense_completion=outcome)
if __name__=='__main__':
 Path(sys.argv[1]).write_text(json.dumps(fixture(),indent=2)+'\n')
