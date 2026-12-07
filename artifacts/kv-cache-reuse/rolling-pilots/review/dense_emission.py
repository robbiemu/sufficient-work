"""A direct raw-BF16 check for all six emitted native pilot vectors.

Independently enclose the error / raw weighted RMS. The protocol and
derivation of the slack constants are given in the accompanying audit.
"""
import argparse
from decimal import Decimal, localcontext
import gzip
import hashlib
import json
import os
from pathlib import Path
for name in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np

def json_bytes(path):
    data=path.read_bytes()
    return gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data

def bf(words):
    assert words.dtype==np.dtype("<u2")
    return (words.astype("<u4")<<16).view("<f4").astype("f8")

def exp_grid():
    with localcontext() as c:
        c.prec=64
        def parts(ids,den):
            return np.array([float((Decimal(i)/den).exp()) for i in ids])
        return parts(range(-128,129),1),parts(range(256),256),parts(range(256),65536)

def replay(capture,timing):
    result=[]
    table,coarse,fine=exp_grid()
    with np.load(capture,allow_pickle=False) as z:
        keys,values,q,pos=bf(z["k"][:,0]),bf(z["v"][:,0]),bf(z["q"][:,:4]),z["query_positions"]
    device=json.loads(json_bytes(timing))
    assert all(np.max(abs(a))<=256 and np.isfinite(a).all() for a in (keys,values,q))
    assert keys.shape==values.shape and keys.shape[1]==128
    for off in (0,382,383):
        n=int(pos[off])+1
        assert n<=65536
        score=np.einsum("hd,nd->hn",q[off],keys[:n],optimize=False)/np.sqrt(128.)
        assert np.isfinite(score).all() and np.max(abs(score))<127.
        j=np.floor(score*65536).astype("i8")
        w=table[128+(j//65536)]*coarse[(j//256)%256]*fine[j%256]
        mass=w.sum(axis=1)
        norm_sq=np.einsum("nd,nd->n",values[:n],values[:n],optimize=False)
        rms=np.sqrt(np.einsum("hn,n->h",w,norm_sq,optimize=False)/mass)
        mean=np.einsum("hn,nd->hd",w,values[:n],optimize=False)/mass[:,None]
        for arm in ("spectral-rolling","complete"):
            rec=device["outputs"][f"{off}-{arm}"]
            words=bytes.fromhex(rec["words_hex"])
            if rec["dtype"]=="bf16":
                x=bf(np.frombuffer(words,"<u2")).reshape(4,128)
            else:
                assert rec["dtype"]=="fp32"
                x=np.frombuffer(words,"<f4").astype("f8").reshape(4,128)
            assert abs(x).max()<=256 and np.isfinite(x).all()
            err=np.linalg.norm(mean-x,axis=1)+0.000001
            rms_low=rms*(1-1e-9)
            xnorm=np.linalg.norm(x,axis=1)*(1+1e-12)
            d=0.000017
            upper=(err/rms_low+d*(1+xnorm/rms_low))/(1-d)*np.sqrt((1+d)/(1-d))*(1+1e-12)
            assert np.all(upper<np.array(rec["emitted_upper"])) and max(rec["emitted_upper"])<=.05
            result.append(dict(offset=off,arm=arm,emitted_sha256=hashlib.sha256(words).hexdigest(),
                               dtype=rec["dtype"],direct_raw_ratio_upper=upper.tolist(),
                               reported_upper=rec["emitted_upper"]))
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("capture",type=Path)
    p.add_argument("timing",type=Path)
    print(json.dumps(replay(**vars(p.parse_args())),indent=2))
