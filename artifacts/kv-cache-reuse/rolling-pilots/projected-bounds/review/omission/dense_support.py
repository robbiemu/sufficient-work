"""Full original BF16 data verification, using independent MPFR weights and Python integers."""
import ctypes as c
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np

ROOT = Path(__file__).parent
lib = c.CDLL(str(ROOT / "weights.dylib"))
lib.weights.argtypes = [np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS"), c.c_size_t, c.c_int, c.c_int,
                        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
                        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")]
lib.weights.restype = None
W = 1 << 47


def bf(u):
    return (u.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def grid_for(arrays):
    exp = min(int(np.frexp(x[x != 0])[1].min()) for x in arrays)
    grid = 2.0 ** (24-exp)  # Exact for stored FP32, including our BF16 values.
    for x in arrays:
        assert np.max(np.abs(x))*grid < 2**63
        assert np.array_equal(np.rint(x*grid).astype(np.int64)/grid, x)
    return int(grid)


def min_bf_scale(u):
    e = int((((u & 0x7fff)[(u & 0x7fff) != 0]) >> 7).min())
    assert e > 0
    return 2**(127+7-e)


def mark_tape(row):
    tags = [row[s] for s in ("model","workload","nominal","layer","group","position")] + [0]
    pre = hashlib.sha256(json.dumps(tags, separators=(",",":")).encode()).digest()[:16]
    key = np.random.SeedSequence([0x4b3307, *struct.unpack("<4I", pre)]).generate_state(4, dtype=np.uint32).astype("<u4").tobytes()
    def u(pos, length, tag):
        x = int.from_bytes(hashlib.blake2b(struct.pack("<QQB",pos,length,tag),key=key,digest_size=8).digest(),"little")
        return ((x >> 12) + .5) * 2**-52
    def ex(pos,length,tag):
        return -math.log1p(-u(pos,length,tag))
    m = row["m"]
    tape = np.zeros(m)
    def branch(s,t,v):
        if t == 1:
            tape[s] = -math.expm1(-v)
            return
        half = t//2
        values = (v,v+ex(s,t,2)/half)
        if u(s,t,1) >= .5:
            values = values[::-1]
        branch(s,half,values[0])
        branch(s+half,half,values[1])
    pos=0
    while pos < m:
        width = 1<<((m-pos).bit_length()-1)
        branch(pos,width,ex(pos,width,0)/width)
        pos+=width
    assert hashlib.sha256(tape.astype("<f8").tobytes()).hexdigest() == row["replicas"][0]["shared_mark_sha256"]
    return tape


def dense_moments(V,L,U):
    h,n = L.shape
    dlow = [sum(map(int, r)) for r in L]
    dhigh = [sum(map(int, r)) for r in U]
    numerator = np.zeros((h,V.shape[1]),dtype=object)
    energy = np.zeros(h,dtype=object)
    for s in range(0,n,1024):
        slab = V[s:s+1024].astype(object)
        mass = L[:,s:s+1024].astype(object)
        energy += mass @ (slab*slab).sum(1)
        numerator += mass @ slab
    return dlow,dhigh,numerator,energy


def checks(head, group, row, V, vunit, x, Wlo, Whi, L, U, Dlow, Dhigh, N, Q, tape):
    m,n=row['m'],row['n']
    vbound=np.max(np.abs(V),axis=0).astype(object)
    vbound_x=np.max(np.abs(V-x),axis=0).astype(object)
    resid=(np.abs(N-Dlow*x.astype(object))+(Dhigh-Dlow)*vbound_x)
    dense_ratio2=F(sum(resid*resid),Dlow*Q)
    ppm=math.isqrt((dense_ratio2.numerator*10**18)//dense_ratio2.denominator)
    if F(ppm*ppm,10**18)<dense_ratio2:
        ppm+=1
    # Each integer upper is in billionths of RMS.
    x_int=np.asarray(x,dtype=np.int64)
    assert np.array_equal(x_int,x)
    wrows=np.arange(m,n)
    ulo=np.maximum(0,np.nextafter(tape,-np.inf))
    uhi=np.minimum(1,np.nextafter(tape,np.inf))
    anchor=None
    outcomes=[]
    for j,rec in enumerate(group["head_checks"][head]):
        tl,tu=rec["tau"]
        assert F(tl)**4<=F(1,2**j)<=F(tu)**4
        possible = Whi[:m] >= np.nextafter(tl*ulo, -np.inf)
        certain = Wlo[:m] >= np.nextafter(tu*uhi, np.inf)
        assert np.array_equal(possible,certain)
        hot = Wlo[:m] >= tu
        assert np.array_equal(hot,Whi[:m] >= tl)
        assert np.all(~hot | certain)
        def digest(mask):
            return hashlib.sha256(np.flatnonzero(mask).astype("<u4").tobytes()).hexdigest()
        assert digest(certain)==rec["hits_sha256"] and digest(hot)==rec["heavy_ids_sha256"]
        known=np.r_[np.flatnonzero(hot),wrows]
        light=np.flatnonzero(certain & ~hot)
        assert len(light)==rec["light_rows"] and len(known)==rec["known_rows"]
        HL,HU=sum(map(int,L[known])),sum(map(int,U[known]))
        HL_exact,HU_exact=sum(map(F,Wlo[known])),sum(map(F,Whi[known]))
        assert F(rec["D_H"][0])<=HL_exact<=HU_exact<=F(rec["D_H"][1])
        if anchor is None:
            if HL_exact>=20*F(tu):
                anchor=j
            else:
                assert HU_exact<20*F(tl)
        assert anchor==rec["anchor"]
        # Exact interval proof on THIS mark tape of the population and fixed-level vector conditions.
        count_ok=F(rec["endpoints"][0]["D"])<=F(Dlow,W) and F(Dhigh,W)<=F(rec["endpoints"][1]["D"])
        q_ok=F(rec["Q_lower"])<=F(Q,W*vunit*vunit)
        heavy_N=L[known].astype(object) @ V[known].astype(object)
        cnu_l=heavy_N-(HU-HL)*vbound
        cnu_u=heavy_N+(HU-HL)*vbound
        cl=[F(n,HL if n<0 else HU) for n in cnu_l]
        cu=[F(n,HU if n<0 else HL) for n in cnu_u]
        weight_l,weight_u=W*F(tl),W*F(tu)
        coeff_l=Dlow-weight_u*len(light)
        coeff_u=Dhigh-weight_l*len(light)
        vs=V[light].sum(0,dtype=np.int64)
        z2=F(0)
        for col,s in enumerate(vs):
            cs=(coeff_l*cl[col],coeff_l*cu[col],coeff_u*cl[col],coeff_u*cu[col])
            nr=(Dhigh-Dlow)*vbound[col]
            zl=min(weight_l*int(s),weight_u*int(s))-N[col]-nr+min(cs)
            zu=max(weight_l*int(s),weight_u*int(s))-N[col]+nr+max(cs)
            z2+=max(abs(zl),abs(zu))**2
        z_ok=z2<=(F(rec["bennett_radius_upper"])*W*vunit)**2
        outcomes.append((count_ok,q_ok,z_ok))
    numeric_bound=max(e["ratio_upper"] for e in group["head_checks"][head][-1]["endpoints"])
    assert F(ppm,10**9)<F(numeric_bound)
    return {"head":head,"stop":len(outcomes)-1,"dense_ratio_billionths_upper":ppm,
            "frozen_levels_verified":[sum(x[k] for x in outcomes) for k in range(3)],"checks":len(outcomes)}


def main():
    receipt=json.loads(Path(sys.argv[1]).read_text())
    with gzip.open('artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz') as f:
        rows=json.load(f)["rows"]
    with np.load(sys.argv[2]) as z:
        qraw=z["q"][[0,-1],:4]
        kraw=z["k"][:,0]
        vraw=z["v"][:,0]
        v=bf(vraw)
    kg=min_bf_scale(kraw)
    ki=(bf(kraw)*kg).astype(np.int64)
    qr=min_bf_scale(qraw)
    qi=(bf(qraw)*qr).astype(np.int64)
    assert np.array_equal(ki/kg,bf(kraw)) and np.array_equal(qi/qr,bf(qraw))
    assert 2*128*int(np.abs(ki).max())*int(np.abs(qi).max()) < 2**63
    groups=[]
    for hidx,(g,row) in enumerate(zip(receipt["queries"],rows)):
        n=row["n"]
        words=np.stack([np.frombuffer(bytes.fromhex(x),dtype="<f4") for x in g["output_words_little_endian_hex"]]).astype(np.float64)
        sv=max(grid_for((words,)),min_bf_scale(vraw))
        V=(v[:n]*sv).astype(np.int64)
        X=(words*sv).astype(np.int64)
        assert np.array_equal(V/sv,v[:n]) and np.array_equal(X/sv,words)
        assert int(np.abs(V).max())*n < 2**63
        raw=qi[hidx]@ki[:n].T
        assert np.all(raw[np.arange(4),g["pivot"]]==raw.max(1))
        delta=np.ascontiguousarray(raw-raw.max(1)[:,None])
        wl,wu=np.empty_like(delta,dtype=float),np.empty_like(delta,dtype=float)
        lib.weights(delta,delta.size,-((kg*qr).bit_length()-1),128,wl,wu)
        assert np.all((0<=wl)&(wl<=wu)&(wu<=1))
        L=np.floor(W*wl).astype(np.int64)
        U=np.ceil(W*wu).astype(np.int64)
        DL,DU,N,Q=dense_moments(V,L,U)
        tape=mark_tape(row)
        result=[checks(h,g,row,V,sv,X[h],wl[h],wu[h],L[h],U[h],DL[h],DU[h],N[h],int(Q[h]),tape) for h in range(4)]
        print("offset",g["offset"],result,flush=True)
        groups.append(dict(offset=g["offset"],heads=result))
    Path(sys.argv[3]).write_text(json.dumps(groups,indent=2)+"\n")

if __name__=="__main__":
    main()
