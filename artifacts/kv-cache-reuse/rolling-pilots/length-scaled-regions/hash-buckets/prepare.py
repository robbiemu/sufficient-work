"""Authenticate original bank, rebuild only the two requested fixed-complement lattice inputs."""
from pathlib import Path
import sys, json, os, math, struct
import numpy as np
out=Path(__file__).resolve().parent
repo=Path(os.environ.get('K_ROOT_REPO','/Users/macdev/.codex/worktrees/k-native-key-buckets/sufficient-work'))
posdir=repo/'artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/positive'
sys.path.insert(0,str(posdir))
from positive import live,positive_material,root_C,aligned,root,base
import serve_root as four
kw,v,q,pos=live()
d=four.d; d.setup(repo)
off=127
n=int(pos[off])+1; m=(n-64)//128*128
bank=aligned/'65536-all'/'physical-7000-0'
rank=np.fromfile(bank/'rank.bin','<u2').astype(int)
chosen=d.raw_subset(q[off],kw[:n],np.r_[rank,np.arange(65024,m)],m,n)
paid=json.loads((bank.parent/'paid-127.json').read_text())
cal=next(s for s in json.loads((aligned/'grant-all.json').read_text())['rows'][0]['profiles'] if s['aligned'])
reference=next(v for v in cal['variants'] if v['slack']==2.0)
for h in (0,3):
    om,z,B,S,head=positive_material('all',127,h)
    assert z.min()>=-32768 and z.max()<32768
    a,c,M=[np.frombuffer(head,'<f4',cnt,offset).astype(float) for cnt,offset in [(128,0),(128,512),(16384,1024)]]
    M=M.reshape(128,128);lim,tot,sc=struct.unpack_from('<dqi',head,66560)
    u=np.rint(np.linalg.solve(M,q[off,h]/math.sqrt(128)-a)*(root.QPH/(2*np.pi))).astype('i8')
    C=root_C(q[off,h],chosen['pivot_low'][h],a,c,M,lim,tot,sc)
    assert C==paid['per_head'][h]['C']
    np.savez(out/f'cold-{h}.npz',z=z.astype('<i2'),B=B,S=S,head=np.frombuffer(head,'u1'))
    np.savez(out/f'live-{h}.npz',q=q[off,h],pivot_low=chosen['pivot_low'][h],u=u,C=C,allowance=reference['checks'][h]['ordinary_allowance_lower'])
    print(h,C,len(om),int(z.min()),int(z.max()),flush=True)
