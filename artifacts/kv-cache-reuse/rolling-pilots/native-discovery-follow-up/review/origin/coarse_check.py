"""Check the upper integer origin and every proposed integer cap on the native six-call replay."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from direct_check import exact_scaled

variant, counts_path = Path(sys.argv[1]),Path(sys.argv[2])
del sys.argv[1:3]
sys.path.insert(0,str(variant.parent))
import importlib.util
spec=importlib.util.spec_from_file_location("coarse_wide",variant)
coarse=importlib.util.module_from_spec(spec)
spec.loader.exec_module(coarse)
original_origin,original_units,original_solve=coarse.coarse_origin,coarse.units,coarse.solve
decisions=[]
head_origin=[]
cap_checks=outside_old=object_total=max_bitlen=0
def dominates(A,cap,width):
    b = Fraction(float(cap))*(1<<266)
    if b>=0:return A>=0 and A*A>=width*b*b
    return A>=0 or A*A<=width*b*b

def origin(h,access,keys):
    shift,lower,nominal=original_origin(h,access,keys)
    bounds = np.max(np.stack([access.upper[node] for node in access.roots]),axis=0)
    assert len(access.blocks)==0
    for i,(s,c,l) in enumerate(zip(shift,bounds,lower,strict=True)):
        assert dominates(int(s),c,keys.q.shape[1])
        assert dominates(int(s),l,keys.q.shape[1])
        assert int(s)>=max(int(row[i]) for row in keys.dots.values())
    head_origin.append(shift.copy())
    return shift,lower,nominal

def units(x,scale):
    global cap_checks,outside_old,object_total,max_bitlen
    actual=original_units(x,scale)
    assert len(actual)==len(x)
    for y,z in zip(x,actual,strict=True):
        numerator,denominator=float(y).as_integer_ratio()
        C=int(z)
        assert (C-1)*denominator < numerator*(1<<scale) <= C*denominator
        max_bitlen=max(max_bitlen,C.bit_length())
    cap_checks+=len(x)
    outside_old+=int((x>2**12).sum())
    object_total+=len(x) if actual.dtype==object else 0
    return actual

def solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials,floor_record):
    words,roll=original_solve(h,xg,store,book,phase,q,k,v,m,n,seed,target,trials,floor_record)
    assert roll["fallback"] is None
    qw=(q.astype("<f4").view("<u4")>>16).astype("<u2")
    ki,ks=exact_scaled(k[:n]);qi,qs=exact_scaled(qw)
    assert 2*128*int(abs(ki).max())*int(abs(qi).max())<2**63
    raw=(qi @ ki.T).max(axis=1)
    gap=[int(t)-(int(r)<<(266-ks-qs)) for t,r in zip(head_origin[-1],raw,strict=True)]
    assert min(gap)>=0
    decisions.append(dict(pool=m,visible=n,integer_gaps=[str(x) for x in gap],
        bounds=roll["output_bound"],finite_max_ceilings_above_old_limit=outside_old,
        changed_fine_roots=roll["refined_for_audit"]))
    return words,roll

with patch.object(coarse,"coarse_origin",origin), patch.object(coarse,"units",units), patch.object(coarse,"solve",solve):
    coarse.main()
print("native checked",len(head_origin),cap_checks,outside_old,object_total,max_bitlen)
native_info=dict(calls=decisions,ceilings=cap_checks,over_4096=outside_old,object_elements=object_total,max_cap_integer_bits=max_bitlen)
with np.errstate(over="ignore"):
    for scale in (40,100):
        z=units(np.array([0.,math.ldexp(1.,-1074),4096.,math.nextafter(4096,math.inf),2.**52,1e200,sys.float_info.max]),scale)
        assert z.dtype==object
# Negative and positive binary64 caps, square and nonsquare widths, and zero.
iv=sys.modules["kv_cert_intervals"]
caps=np.array([-1.5,0.,float(np.nextafter(1.,2.)),math.ldexp(1.,350)])
for width in (1,2,3,128,169):
    acc=SimpleNamespace(roots=[(0,1)],top=lambda _:caps)
    keys=SimpleNamespace(q=np.zeros((4,width)),dots={0:np.array([-(1<<1000)]*4,dtype=object)})
    shifts,low,_=original_origin(SimpleNamespace(iv=iv),acc,keys)
    for s,cap,l in zip(shifts,caps,low,strict=True):
        assert dominates(int(s),cap,width) and dominates(int(s),l,width)
native_info["signed_root_edge_checks"]=len(caps)*5
counts_path.write_text(json.dumps(native_info,indent=2,sort_keys=True)+"\n")
