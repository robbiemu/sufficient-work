"""Authenticate all live/archive and prefill-facing rank and tilt operands independently of the held-out query."""
from functools import lru_cache
from pathlib import Path
import hashlib, importlib.util, os, sys, json, struct
import numpy as np
repo=Path(os.environ.get('K_ROOT_REPO','/Users/macdev/.codex/worktrees/k-native-key-buckets/sufficient-work'))
base=repo/'artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up'
aligned=Path(os.environ.get('K_POSITIVE_ALIGNED','/private/tmp/k-root-interior-seals.9Ak1fQuI'))
raw=Path(os.environ.get('K_ROOT_RAW','/private/tmp/pr16-stage.RRsxegqg/verified/raw/smollm3'))
cfg=Path(os.environ.get('K_ROOT_CONFIG','/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json'))
os.environ.update(K_ROOT_RAW=str(raw),K_ROOT_REPO=str(repo),K_ROOT_CONFIG=str(cfg),K_SMOLLM3_CONFIG=str(cfg),K_ROOT_OUTPUT=str(aligned/'65536-all'))
sys.path.insert(0,str(base/'aggregate'));import finite_root as root
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
@lru_cache
def pins():
    p=json.loads((base/'review/fourier/input-pins.json').read_text())
    assert digest(cfg)==p['checkpoint_config_sha256']
    for path,value in p['raw_files'].items():
        assert digest(raw/path)==value,path
    inner=dict((path,sha) for sha,path in (line.split(maxsplit=1) for line in (base/'SHA256SUMS').read_text().splitlines()))
    for filename in ['aggregate/native_input.py','aggregate/finite_root.py','aggregate/serve_root.py','aggregate/receipts/matched-seals.json','interior-seals/replay.py']+[f'interior-seals/65536-{cal}/paid-{off}.json' for cal in ('all','ruler') for off in (127,255)]:
        assert digest(base/filename)==inner[filename]
    for path in p['repo_files']:
        if path.endswith('.py'): assert digest(repo/path)==p['repo_files'][path],path
    return dict(raw=p['raw_files'],config=p['checkpoint_config_sha256'])
@lru_cache
def native_cold(cal,phase):
    pins()
    spec=importlib.util.spec_from_file_location(f'cold_{cal}',base/'aggregate/native_input.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.CAL=tuple(s for s in mod.CAL if cal=='all' or s.startswith('ruler-'))
    mod.POSITIONS=(65215,65343)
    k,ids,om,aa,mats,cs=mod.calibrated(phase,7000,768)
    rd=aligned/('65536-'+cal);bank=rd/f'physical-7000-{phase}'
    assert (bank/'rank.bin').read_bytes()==ids.astype('<u2').tobytes()
    assert struct.unpack_from('<4Q',(bank/'run0.bin').read_bytes())==(0,65024,mod.POSITIONS[phase],7768)
    for j in (1,2,3):
        assert struct.unpack_from('<4Q',(rd/f'append-{j}.bin').read_bytes())==(65024+(j-1)*128,128,0,0)
    phase_off=(127,255)[phase]
    assert (base/'interior-seals'/('65536-'+cal)/f'paid-{phase_off}.json').read_bytes()==(rd/f'paid-{phase_off}.json').read_bytes()
    return k,ids,om,aa,mats,cs
@lru_cache
def positive_material(cal,off,h):
    phase=int(off==255);rd=aligned/('65536-'+cal);bank=rd/f'physical-7000-{phase}'
    k,ids,om,aa,mats,cs=native_cold(cal,phase);ki=k[om]
    a=aa[h].astype('<f4');c=cs[h].astype('<f4');M=mats[h].astype('<f4')
    dx=ki-c;xx=dx@M.astype(float);zi=np.rint(xx*(root.KEYPH/(2*np.pi))).astype('i4')
    limit=np.abs(dx).max()
    assert limit<1000 and np.abs(xx).max()<100 and np.abs(M).max()<100 and np.abs(a).max()<20 and np.abs(c).max()<100
    zf=(2*np.pi/root.KEYPH)*zi;logr=ki@a.astype(float)+(zf*zf).sum(1)/2
    assert np.abs(ki).max()<1000 and np.abs(logr).max()<100 and len(ki)<=65536
    import math
    sc=int(math.ceil(float(logr.max()/math.log(2))))-42
    assert 2.**-42*128*(np.abs(dx).max()+1)*(np.abs(M).max()+1)+1e-10<5e-7
    assert 2.**-42*128*((np.abs(ki).max()+1)*(np.abs(a).max()+1)+(np.abs(zf).max()+1)**2)+1e-10<1e-6
    units=np.ceil(np.ldexp(root.iv.exp_bounds(np.asarray(logr),root.iv.up(logr+1e-6))[1],-sc)).astype('u8')
    assert units.max()<=2**43 and units.min()>=1
    S=int(units.sum(dtype='u8'))
    prefix=a.tobytes()+c.tobytes()+M.tobytes()+struct.pack('<dqi',float(np.ceil(limit+1e-10)),S,sc)
    assert (bank/f'header{h}.bin').read_bytes()[:len(prefix)]==prefix
    return om,zi,units,S,prefix
@lru_cache
def live():
    pins()
    with np.load(raw/'pg19-65536/layer_17.npz') as f:
        return f['k'][:,0],f['v'][:,0],root.native(f['q'][:,:4]),f['query_positions']

