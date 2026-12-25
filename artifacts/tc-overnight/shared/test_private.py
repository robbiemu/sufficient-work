"""Independent small checks for the two private A8 policies."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import torch
from safetensors import safe_open
from safetensors.torch import save_file

import dyadic as dy
from frontier import curve_digest,grouped,evaluate
import joint_menu as menu
import measure_private as mp
from capture_shared import raw_hash


def rounding():
    data = np.array([[0,0,0],[2**-19,2**-18,2**-17],[2**-130,2**-133,0],
                     [2**30,2**12,-2**30], [1,1/256,-3/256], [2**120,1,-2**120],
                     [2**-18+2**-19,0,0], [5*2**-18,0,0],[1,-1,127/128]], float)
    scales = np.arange(1,31744,dtype=np.uint16).view(np.float16).astype(np.float64)
    z,units,info = mp.alt(data)
    for x,s,c in zip(data,units,z,strict=True):
        target = max(map(abs,map(F,x)))/128 or F(1)
        near = np.searchsorted(scales, float(target))
        valid = range(max(near-2,0),min(near+2,len(scales)))
        j = min(valid,key=lambda j:(abs(target-F(scales[j])),(j+1)%2))
        assert F(int(s),2**24)==F(scales[j])
        assert [min(127,max(-127,round(F(y)/F(scales[j])))) for y in x]==list(c)
    print("new activation clipping",len(data),"scale and code checks",info["zeros"],"zero vectors")


def count_cases():
    x = np.zeros((64,5),float)
    inputs = ([0]*64,[1]*64,[1]*32+[0]*32,[0]*32+[1]*32,
              [1,2]*32,[1,2]*16+[2]*32,[1,2]*16+[1,2]*8+[0]*16)
    want = [("00",), menu.UNIFORM, ("00","10"),("00","01"),menu.UNIFORM,menu.ARMS,menu.UNIFORM]
    for ids,policy in zip(inputs,want,strict=True):
        x[:,0] = [i==1 for i in ids]
        x[:,1] = [i==2 for i in ids]
        record = mp.classes(x,*dy.quantize(x,127,127)[:2],*mp.alt(x)[:2],lambda:None)
        assert record["proof"] is not None
        assert tuple(record["predicted"]) == policy
        actual = set()
        # Exact integer gap per class. Ties go to zero.
        for a,b in product(range(-4,5),repeat=2):
            v = [0,a,b]
            actual.add("".join(str(int(sum(v[i] for i in ids[s:s+32])>0)) for s in (0,32)))
        assert sorted(actual)==list(policy)
    x[:2] = [x[0],2*x[0]]
    record = mp.classes(x,*dy.quantize(x,127,127)[:2],*mp.alt(x)[:2],lambda:None)
    assert record["proof"] is None
    print("active counts, repeated classes and zero columns",len(inputs),"dependent class refused")


def all_masks(table):
    return [evaluate(table,m) for m in range(1 << len(table))]


def pareto(all_points):
    points = []
    for p in sorted(all_points):
        if not points or p[1] < points[-1][1]:
            points.append(p)
    return points


def arms():
    rng = np.random.default_rng(185)
    n,strict,mixed,holes,ties = 0,0,0,0,0
    for g in range(1,8):
        for _ in range(10):
            fees = rng.integers(0,10,size=(g,2,2,2)).tolist()
            tables = {k:[[(f[j][0][int(k[0])],f[j][1][int(k[1])]) for j in range(2)] for f in fees]
                      for k in menu.ARMS}
            exact = {k:all_masks(tables[k]) for k in menu.ARMS}
            base = pareto(exact["00"])
            for allowed in (menu.UNIFORM,menu.ARMS,("00","01"),("00","10"),("00",)):
                got = menu.solve(tables,base,allowed)
                assert got["complete"] and all(menu.decode(x)==pareto(exact[k]) for k,x in got["arms"].items())
                want = [(s,f,k,m) for k in allowed for s,f,m in exact[k]]
                assert [[s,f,k,format(m,"x")] for s,f,k,m in pareto(want)]==got["steps"]
                thin = {k:menu.decode(v) for k,v in got["arms"].items()}
                for s,f,k,m in pareto(want):
                    best = sorted(set(j for z,c,j,_ in want if z<=s and c==f))
                    assert best==menu.optima(thin,allowed,s)
                    strict += int("00" not in best)
                    mixed += int(not set(menu.UNIFORM).intersection(best))
                    ties += int(len(best)>1)
                for cap in (0,1,3):
                    stop = menu.solve(tables,base,allowed,expansions=cap)
                    assert not stop["complete"] and stop["expanded"]<=cap
                    holes += 1
                n += 1
    assert min(strict,mixed,ties) > 0
    print("exhaustive batch cases",n,"baseline beaten",strict,"mixed required",mixed,
          "ties",ties,"capped",holes)


def synthetic():
    rng = np.random.default_rng(501)
    m,d = 192,85
    key = "model.layers.0.self_attn.q_proj.weight"
    bank = mp.bank_id(0,"qkv")
    a = rng.integers(-127,128,size=(m,d)).astype(float)/128
    x = rng.integers(-127,128,size=(64,d)).astype(float)/16
    raw = torch.from_numpy(x).to(torch.bfloat16).view(torch.uint16).numpy()
    cap = {"banks":{bank:raw_hash(raw)}}
    old = dict(pos=0,layer=0,name="q_proj",tensor=key,bank=bank,w_bits=m*(4*d+16),x_bits=64*(8*d+16),
               run={"source":{k:k for k in mp.SOURCES}}, costs=dy.costs(a,x[:32],x[32:]))
    points = pareto(all_masks(grouped(old["costs"]["rows"],64)))
    old["results"] = {"tiled":{"deterministic":menu.encode(points),"deterministic_sha256":curve_digest(points)}}
    prior = {"pos":0,"tensor":key,"phase":"tile","sparse":{"certified":True},"table":"pin",
             "run":{"sources":{k:k for k in mp.ms.SOURCE}}}
    with TemporaryDirectory() as temp:
        root = Path(temp)
        (root/"shear-tile-000.json").write_text(json.dumps(prior))
        save_file({key:torch.from_numpy(a).to(torch.bfloat16)},str(root/"weight"))
        with (safe_open(str(root/"weight"),framework="pt",device="cpu") as f,
              patch.dict(mp.PROJECTION,{"q_proj":("self_attn","qkv",m,d)}),
              patch.object(mp,"poll",lambda **kw:None),
              patch.object(mp.budget,"load",return_value=old),
              patch.object(mp.budget,"receipts",return_value={0:{"sha256":"pin"}})):
            rec = mp.one(0,f,{bank:raw},cap,root,{k:k for k in mp.SOURCE})
            data = json.loads(json.dumps(rec,allow_nan=False))
            assert data==rec and data["covered"] and tuple(data["allowed"])==menu.ARMS
            assert menu.query(old,data,"below")["status"]=="infeasible"
            first=menu.query(old,data,"first")
            assert first["status"]=="optimal"
            assert menu.query(old,data,first["budget"])==first
            for k in ["last","middle"]:
                assert menu.query(old,data,k)["status"]=="optimal"
            assert menu.query(old,dict(data,covered=False),"middle")["status"]=="lower bound"
    # Independent integer residual computation on all 3 groups and both weight settings.
    # Input units 1/128,1/16, both represented words in units 2^-24.
    z,u,_ = mp.alt(x)
    wx = np.ldexp(a,7).astype(np.int64) @ np.ldexp(x,4).astype(np.int64).T
    t = rec["extra"]
    for w,prescription in enumerate((7,8)):
        qw, units, _ = dy.quantize(a,7,prescription)
        raw = qw.astype(np.int64) @ z.astype(np.int64).T
        real = raw.astype(object)*units.astype(object)[:,None]*u.astype(object)[None,:]
        y = (wx.astype(object)*(2**37)-real)**2
        loss = y.reshape(3,64,2,32).sum(axis=(1,3))
        for g,j in product(range(3),range(2)):
            assert F(loss[g,j],2**96)==t["tiles"][g][w][j]*menu.rational_unit(t)
    print("synthetic receipt, physical requests and 12 integer losses matched")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rounding()
    count_cases()
    arms()
    synthetic()
