"""Independent exact feature and 1x1/2x2 sample checks for the projected-key study."""
from fractions import Fraction as Q
from pathlib import Path
from struct import unpack_from
import argparse
import json
import torch
import numpy as np
import replay_tc_c2_projection as p

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
if not __debug__:
    raise RuntimeError("enable assertions")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--lib", required=True, type=Path)
lib = p.load(parser.parse_args().lib)
counters={}
def inc(k,v=1): counters[k]=counters.get(k,0)+v
def arr(a): return [[Q(z) for z in r] for r in a.tolist()]
def dot(a,b): return sum(x*y for x,y in zip(a,b,strict=True))
def key1or2(x,start,lam):
    # exact scalar or 2x2 adjugate applied to x_start
    a=dot(x[0][start:], x[0][start:])+lam
    u=x[0][start]
    if len(x)==1: return [u/a]
    b=dot(x[0][start:],x[1][start:])
    d=dot(x[1][start:],x[1][start:])+lam
    v=x[1][start]; det=a*d-b*b
    assert det>0
    return [(d*u-b*v)/det,(a*v-b*u)/det]
def independent_dense(x,raw,lam):
    # eliminate the trailing free residuals directly in exact feature space
    d=len(raw); xs=list(zip(*x))
    gram=[[dot(r,s)+lam*(i==j) for j,s in enumerate(xs)] for i,r in enumerate(xs)]
    peak=max(map(abs,raw)) or 1
    b=[3*w/peak for w in raw]
    f=[]; codes=[]; conditional=[]
    for j in range(d):
        mat=[r[j:]+[-dot(r[:j], f)] for r in gram[j:]]
        for i in reversed(range(1,d-j)):
            pivot=mat[i][i]
            assert pivot>0
            for k in range(i):
                if mat[k][i]:
                    scale=mat[k][i]/pivot
                    mat[k]=[q-scale*s for q,s in zip(mat[k],mat[i])]
        t=b[j]+mat[0][-1]/mat[0][0]
        q=max(-3,min(3,round(t)))
        codes.append(q); f.append(q-b[j]); conditional.append(t)
    return codes,conditional
def narrow_checks(keys,exact,d):
    for variant in (keys,p.keep(keys,d-1,True)):
        for j,v in enumerate(arr(variant.y.T),1):
            de=[a-b for a,b in zip(v,exact[j])]
            assert dot(de,de)<=Q(variant.error[j-1].item())**2
            assert dot(v,v)<=Q(variant.length[j-1].item())**2
            inc("key_bounds")
def check_projection(x,xx,keys,exact,d):
    packet=p.project(lib,xx,keys,d)
    D,k,bits,size=p.HEADER.unpack_from(packet)
    assert D==d and size==len(packet) and bits==27
    if k<d: inc("truncations")
    off=16
    for j in range(1,k):
        *t,e=unpack_from(f"<{j}iQ",packet,off)
        off+=4*j+8
        tdiff=[a+2**bits*dot(col,exact[j]) for a,col in zip(t,zip(*x))]
        assert sum(v*v for v in tdiff)<=e*e
        inc("projected_bounds")
    assert off==size
    return packet
def check_bank(x0,raw,proposals):
    x=arr(x0); d=x0.shape[1]
    xx,ww=p.packet.resident(x0),p.packet.resident(raw)
    lam=sum(dot(row,row) for row in x)/(50*d)
    exact=[key1or2(x,j,lam) for j in range(d)]
    truth=[independent_dense(x,row,lam)[0] for row in arr(raw)]
    inc("dense_exact_codes",len(truth)*d)
    expected=torch.tensor(truth,dtype=torch.int8)
    full=p.solve(lib,xx,1,float(lam))
    for trial in [full]+[p.verified(lib,xx,1,torch.tensor(y,dtype=torch.float64)) for y in proposals]:
        narrow_checks(trial,exact,d)
        packet=check_projection(x,xx,trial,exact,d)
        codes,ls,_,_,native=p.packet.readout(lib,packet,raw,ww)
        if not native: inc("integer_retries")
        for row,row_ref,l in zip(codes.tolist(),truth,ls.tolist()):
            assert row[:l]==row_ref[:l]
            inc("prefix_codes",l)
    for method in p.ORDER:
        batch=len(raw) if method=="joint" else 2
        kept=1 if method=="fp64" else min(2,d-2) if method=="fp32" else None
        ledger,_=p.run(lib,x0,raw,xx,ww,expected,method,d,kept,batch,p.LIMIT)
        inc("method_banks")
        inc("key_retries",sum(bool(leg["retry_keys"]) for leg in ledger["calls"]))
        inc("exact_repairs",sum(leg["exact_solves"] for leg in ledger["calls"]))
        inc("mismatched_prefix_lengths",sum(min(leg["prefix"])<max(leg["prefix"]) for leg in ledger["calls"]))
        for leg in ledger["calls"]:
            if leg["retry_keys"]: assert leg["first_stop"]<=leg["reused_keys"]
        prev=ledger["retained_bytes"]
        want=8
        if method in ("fp64","fp32","full"):
            cnt=d-1 if method=="full" else kept
            want=32+cnt*(16+len(x)*(4 if method=="fp32" else 8))
        if method=="projection":
            want=8+len(p.project(lib,xx,full,d))
        assert want==prev,(want,prev)
    inc("banks")
f=np.float32
r=np.random.default_rng(36211)
for d in (3,4,5,8):
    for n in (1,2):
        x=r.integers(-9,10,(n,d)).astype(f)/8
        raw=r.integers(-13,14,(8,d)).astype(f)
        raw[0]=0
        raw[1,0]=2.**-60; raw[1,-1]=2.**60
        raw[3,:]=0; raw[3,-1]=3; raw[3,0]=.5
        weak=np.full((n,d-1),2.**-80,dtype=float)
        huge=np.full((n,d-1),2.**80,dtype=float)
        tie=np.full_like(weak,1.+2.**-24)
        check_bank(x,raw,[weak,huge,tie,-tie])
# Exact ties, clipped cells and uneven packet lengths.
x=np.eye(2,3,dtype=f)
raw=np.array([[.5,-1.5,3],[-.5,1.5,3],[.5,1.5,3],[0,0,3],[0,0,0],[2.5,-2.5,3]],f)
check_bank(x,raw,[[[0,0],[2.**80,0]]])
for scale in [2.**-60,1.,2.**60]:
    x=np.array([[1,1,0]],f)*f(scale)
    raw=np.array([[0,0,3],[3,-3,0],[.25,.375,3],[.25,-.375,3],[-.25,-.375,3],[.5,1.5,3]],f)
    check_bank(x,raw,[[[v/scale,0]] for v in (16.,-16.,15.99999,16.00001)])
# An actual nearest-FP32 conversion causes a retry on a nontie at the first compressed key.
x=np.array([[np.nextafter(f(3.),f(4.)),np.nextafter(f(1.),f(2.)),0.]],f)
raw=np.array([[127,135,0],[-127,-135,0]],f)
xx,ww=p.packet.resident(x),p.packet.resident(raw)
X=arr(x); lam=dot(X[0],X[0])/150
truth,t=independent_dense(X,arr(raw)[0],lam)
keys=p.solve(lib,xx,1,float(lam))
fp32=p.keep(keys,1,True)
result=p.one_call(lib,x,raw,xx,ww,float(lam),"fp32",fp32,2,1,0)
print("compressed retry",x.tolist(),str(t[1]),"true gap",float(abs(t[1]-Q(5,2))),"codes",result[1].tolist(),"first_stop",result[3]["first_stop"],"retry",result[3]["retry_keys"],"exact_solves",result[3]["exact_solves"])
assert result[3]["retry_keys"]==2 and result[3]["exact_solves"]==0 and result[1].tolist()[0]==truth and t[1]!=Q(5,2)
# If a true tie survives a conversion retry, two rows cost exactly 12 estimated units.
x=np.array([[3,1,0]],f)
xx=p.packet.resident(x)
fresh=p.solve(lib,xx,1,1/15)
args=(lib,x,raw,xx,ww,1/15,"fp32",p.keep(fresh,1,True),2,1)
try: p.one_call(*args,11)
except RuntimeError as exc: assert "exceeds budget" in str(exc)
else: raise AssertionError("cap ignored")
res=p.one_call(*args,12)
assert res[1].tolist()==[[3,2,0],[-3,-2,0]]
assert res[3]["retry_keys"]==2 and res[3]["exact_solves"]==4
print("retry+repair tie",res[3],res[1].tolist())
print(json.dumps(counters,sort_keys=True))
