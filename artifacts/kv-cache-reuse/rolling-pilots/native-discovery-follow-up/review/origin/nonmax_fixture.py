from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from fractions import Fraction
import ctypes
import json
import math
import sys
import numpy as np
import warnings

repo, panelpath, cand, cfg, here = map(Path, sys.argv[1:])
sys.path.insert(0, str(cand))
from origin import ScoreOrigin, signed_dot_bounds
import run_origin
panel = run_origin.load_panel(panelpath)
hull, backing, ordinary, audit, lib, pins = panel.prepare(repo,cfg,here/'weights_signed.dylib',here)
origin = ScoreOrigin(hull)
book=np.zeros((),dtype=hull.POLY)
book['a'][:,0]=4096
book['M']=np.broadcast_to(np.eye(128,dtype=np.int16)*1024,(4,128,128))
qwords=np.zeros((4,128),dtype='<u2')
qwords[:,0]=0x3f80
k=np.zeros((129,128),dtype='<u2')
k[7,0]=0x4100
v=np.zeros_like(k)
v[:,1]=0x3f80
v[7,0]=0x4000
q=audit.decode(qwords)
writer=hull.Writer([book.tobytes()]*2,hull.ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))
store=backing.Backing(backing.encode_bank(k))
pub=backing.publication(writer,store,k,v,128)
assert writer.raw_m==128 and not writer.disabled
with warnings.catch_warnings():
    warnings.simplefilter("error", RuntimeWarning)
    old, first=panel.run_paid(hull,writer,store,q,k,v,0,128,129)
    new, state=origin.serve(panel,writer,store,q,k,v,0,128,129)
    assert not old["fallback"] and not new["fallback"], (old,new)
    assert old["pivot"]==[7]*4 and new["score_origin_rows"]==[0]*4
    ref=panel.verify(hull,ordinary,audit,lib,old,first,qwords,q,k,v)
    with patch.object(hull.iv,"shifted_dot_bounds",lambda raw,ref,width:signed_dot_bounds(hull.iv,raw,ref,width)), patch.object(hull.p.wire,"upper_weights",origin.region_weights):
        audit_new=run_origin.origin_audit(panel)(hull,ordinary,audit,lib,new,state,qwords,q,k,v)
    assert new["unique_pool_rows"]==128
    assert new["native_rows_with_fine_codes"]==128
    assert audit_new["transcript"]!=ref["transcript"]
    sample_0=[[int(h),len(hits),len(heavy)] for h,j,hits,heavy in state["proof"][1] if j==0]
    old_0=[[int(h),len(hits),len(heavy)] for h,j,hits,heavy in first["proof"][1] if j==0]
    assert all(item[1:]==[128,128] for item in sample_0)
    assert all(item[2]==1 for item in old_0)
    print(json.dumps(dict(old_level0=old_0,new_level0=sample_0,old_stops=old['stops'],new_stops=new['stops'],
      old_K=old['paid_K_B'],new_K=new['paid_K_B'],full_K=old['full_BF16_K_B'],pool_rows=new["unique_pool_rows"],
      old_words=old["output_sha256"],new_words=new["output_sha256"],new_max_weight=math.exp(8/math.sqrt(128)),
      new_directed_RMS_billionths=audit_new["directed_realized_RMS_billionths"],new_upper_RMS=new["upper_RMS"],ordinary=audit_new["ordinary"]["ordinary_upper"])))


# The same first sealed row and suffix now leave the heavy weight outside the
# directed exponential domain. The dense reread is additional to sunk costs.
qwords[:,0]=0x4480
q=audit.decode(qwords)
with np.errstate(over="ignore"):
    new,state=origin.serve(panel,writer,store,q,k,v,0,128,129)
assert new["fallback"] and new["reason"]=="signed weight interval is outside the finite sparse domain"
assert new["fallback_K_B"]==store.resident_bytes()+256
assert new["paid_K_B"]==sum(new["ledger"].values())+new["sunk_K_before_dense_B"]+new["fallback_K_B"]
res=panel.verify(hull,ordinary,audit,lib,new,state,qwords,q,k,v)
print(json.dumps({k:new[k] for k in ["reason","fallback_K_B","sunk_K_before_dense_B","paid_K_B","normalized_error_ceiling"]}))
