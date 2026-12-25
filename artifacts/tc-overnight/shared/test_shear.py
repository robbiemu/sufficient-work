"""Offline small shear and encoder tests. Only synthetic inputs."""
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import torch
from safetensors import safe_open
from safetensors.torch import save_file

import dyadic
import measure_shear as live
import shear_bound as sb
import shear_rank as sr
from capture_shared import raw_hash


def check_minors():
    p = sr.PRIMES[0]
    r = np.random.default_rng(742)
    cases = 0
    for n in (1,7,13,24,25,49,112,181,281):
        a = r.integers(0,p,(n,n),dtype=np.int64)
        full = sr.eliminate(a,p,True)
        assert full is not None
        det = full[1]
        for block in (11,73,96,384):
            checked = sr.minor(a,p,lambda:None,block=block)
            assert checked is not None and checked["det"] == det
            cases += 1
        if n > 1:
            a[:, -1] = a[:, 0]
            assert sr.minor(a,p,lambda:None,block=73) is None
    print("Schur determinants", cases, "singular rejections", 8)
    a = np.array([0.,-0.,np.nextafter(0.,1.),2.**-133,255.*2**-7,65504.,
                  -(2.**120),np.finfo(float).max],float)
    for p in sr.PRIMES:
        for x,y in zip(a,sr.residues(a,p)):
            f = F(x)
            assert int(y) == (f.numerator*pow(f.denominator,-1,p)) % p
    print("exact dyadic reductions", len(a)*len(sr.PRIMES))
    assert [sr.minimum(m,k,64) for m,k in ((128,896),(896,896),(896,4864),(4864,896))]==[1,2,1,6]


def check_frame():
    p = sr.PRIMES[0]
    b = np.array([[1.,2.,-1.,0.,1.],[1.,1.,1.,0.,2.]]).T
    b = np.column_stack([b,b[:,0],np.zeros(len(b))])
    frame,v = sr.directions(b,2,p)
    assert frame["keep"] == [0,1] and frame["pivots"] == [0,1]
    exact = np.empty((5,2),float)
    # First column must send rows 2,3,4 all to one. Verify the RREF directly.
    free = np.array([[1,1],[1,2],[1,3]],np.int64)
    exact[2:] = free
    for j in range(2):
        # Top coefficient matrix [[1,2],[1,1]], determinant -1.
        a0,a1 = -(b[2:,:2].T @ free[:,j])
        exact[:2,j] = [2*a1-a0,a0-a1]
    assert np.array_equal(b.T @ exact, np.zeros((4,2)))
    assert np.array_equal(exact.astype(np.int64) % p,v)
    # A rank defect on distinct scaled inputs is deliberately left unknown.
    assert sr.directions(np.column_stack([b,2*b[:,0]]),1,p) is None
    n = np.zeros((6,3),float)
    frame,v = sr.directions(n,3,p)
    assert frame["pivots"] == [] and not np.any(n.T @ v)
    print("null frame exact, duplicated and zero columns, dependent columns refused")


def exact_two():
    """Direct scalar formula for the norm, including singular query blocks."""
    a = np.array([[8,1,1,-1],[16,4,4,-4]],float)
    b = np.array([[127,0,1,1],[0,127,2,2]],float).T
    (u,v), _ = live.candidates(a)
    assert np.array_equal(u[:,2],-u[:,3]) and np.array_equal(v[:,2],-v[:,3])
    # Exercise the same free rectangle without the driver's 64-column split.
    # The suffix columns are proportional here. Supply one independent one.
    core = b[2:,:1]
    meta,q = sb.projector(core)
    h = v-u
    d = (((u+v)*.5-a)*h).sum(1)
    left,right = a[:,:2],h[:,2:]
    z = right @ q
    gram = (left @ left.T)*(right @ right.T-z @ z.T)
    blocks = gram,d,left,right,h
    s2 = F(1154959353,536870912)
    n = 0
    for mask in range(4):
        box = sb.evaluate(blocks,a,b[:,:1],u,v,1,meta["error"],mask)
        assert box["certified"] and F(box["squared_lower"]) <= s2 <= F(box["squared_upper"])
        assert 1 in box["no"] and 2 in box["yes"]
        assert box["witness"]["wrong"] == 0 and box["witness"]["measured_norm"] < 2
        n += 1
    print("W4A8 exact squared threshold",s2,"enclosures and strict masks",n)


def zero_and_bad():
    n = 4
    a = np.eye(n,dtype=float)
    b = np.zeros((n,2))
    meta,blocks = sb.inputs(a,b,a,a)
    assert meta["projection"]["error"] == 0
    assert not sb.evaluate(blocks,a,b,a,a,2,0)["certified"]
    k = np.eye(6)
    rhs = np.zeros(6)
    box,_ = sb.certify(k,rhs,0,0)
    assert box["lower"] == 0 and box["upper"] < 1.e-50
    refused = 0
    for name,proposal in [("cholesky",np.eye(6)*.1),("solve",np.full(6,np.inf))]:
        with patch.object(np.linalg,name,return_value=proposal):
            try:
                sb.certify(k,rhs,0,0)
            except ValueError:
                refused += 1
    assert refused == 2
    with patch.object(np.linalg,"solve",return_value=np.ones(6)):
        # An inaccurate but finite answer may yield a much wider enclosure.
        bounds,_ = sb.certify(k,rhs,0,0)
        assert bounds["lower"] == 0 and bounds["upper"] > 1
    with patch.object(np.linalg,"inv",return_value=np.zeros_like(k)):
        try:
            sb.projector(k)
        except ValueError:
            refused += 1
    assert refused == 3
    print("degenerate normal, zero target, three rejected proposals and one wider bound")


def cancellation():
    a = np.zeros((1,66))
    a[0,0] = 2.**60
    b = np.eye(66)[:,[0]*64]
    v = np.eye(66)[1:2]
    u = -v
    meta,blocks = sb.inputs(a,b,u,v)
    result = sb.evaluate(blocks,a,b,u,v,1,meta["projection"]["error"],1)
    assert result["certified"] and result["upper"] < .25
    assert result["witness"]["wrong"] == 1
    assert result["witness"]["factored_wrong"] == 0
    with patch.object(np.linalg,"solve",side_effect=[np.zeros(1),np.array([np.nan])]):
        trial = sb.evaluate(blocks,a,b,u,v,1,meta["projection"]["error"],1)
        assert trial["certified"] and "witness" not in trial
        assert trial["witness_unknown"] == "unsafe witness coefficients"
    print("equal rounded squared distances, positive factored margin")
    print("injected nonfinite witness rejected separately from radius proof")


def tiny_io():
    r = np.random.default_rng(404)
    m,d = 128,184
    a = r.integers(-128,128,(m,d)).astype(float)/64
    b = r.integers(-128,128,(d,64)).astype(float)/64
    b[:,10] = b[:,12]
    b[:,24] = 0
    key = "model.layers.0.self_attn.q_proj.weight"
    raw = torch.from_numpy(b.T.copy()).to(torch.bfloat16).view(torch.uint16).numpy()
    bank = live.bank_id(0,"qkv")
    cap = {"banks":{bank:raw_hash(raw)}}
    old = dict(pos=0, bank=bank, tensor=key, costs=dyadic.costs(a,b[:,:32].T,b[:,32:].T),
               run={"source":{k:k for k in live.SOURCES}})
    with TemporaryDirectory() as temp:
        path = Path(temp)/"small.safetensors"
        save_file({key:torch.from_numpy(a).to(torch.bfloat16)},str(path))
        with (safe_open(str(path),framework="pt",device="cpu") as f,
              patch.dict(live.PROJECTION,{"q_proj":("self_attn","qkv",m,d)}),
              patch.object(live,"poll",lambda:None),
              patch.object(live.budget,"load",return_value=old),
              patch.object(live.budget,"receipts",return_value={0:{"sha256":"test"}}),
              patch.object(live,"get_mask",return_value=1)):
            for phase in live.PHASES:
                item = live.run(f,{bank:raw},cap,[],phase,0,Path(temp),old["run"]["source"])
                assert json.loads(json.dumps(item,allow_nan=False)) == item and item["codes_checked"] == 2
                if phase != "thin":
                    test = item["test"]
                    assert "unknown" not in test and test["certified"]
                    assert test["witness"]["wrong"] == 0 and test["witness"]["fixed_residual"] < 1.e-7
                if phase != "row":
                    assert item["sparse"]["certified"]
    print("synthetic input and code identities, tile and row construction, rank 1 and 2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check_minors()
    check_frame()
    exact_two()
    zero_and_bad()
    cancellation()
    tiny_io()
