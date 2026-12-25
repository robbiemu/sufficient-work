"""Independent driver-only checks. Synthetic matrices and integer cost tables."""
import contextlib
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import io
import itertools
import json
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(sys.argv[1]).resolve()
paths = {}
for line in Path(__file__).with_name("INPUTS.sha256").read_text().splitlines():
    digest, rel = line.split()
    path = root / rel
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, rel
    paths[path.name] = path
sys.path[:0] = [str(root / part) for part in ("shared", "t", "checks")]

import numpy as np
import torch
from safetensors.torch import save_file
import capture_shared as c
import measure_shared as m
import measurement as a
import frontier

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
for name in ("measurement", "measure_shared", "capture_shared", "dyadic", "frontier",
             "night_data", "night_guard"):
    assert Path(sys.modules[name].__file__).resolve() == paths[name + ".py"]
print("input pins and import locations verified")


def census():
    names = ["q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj"]
    dims = [(896,896), (128,896), (128,896), (896,896), (4864,896), (4864,896), (896,4864)]
    assert [(k, v[2:]) for k,v in c.PROJECTION.items()] == list(zip(names,dims))
    order = [0,12] + [i for i in range(24) if i not in (0,12)]
    assert m.TASKS == list(itertools.product(order,names))
    counts = Counter((c.PROJECTION[k][2]+63)//64 for i,k in m.TASKS)
    assert counts == {2:48,14:72,76:48}
    print("tile census", sorted(counts.items()), "eligible", counts[2]+counts[14])


def oracle(rows, width, record):
    # Zero rows add nothing, so eliminate only these before enumerating.
    active = [(i//width,r) for i,r in enumerate(rows) if r != [(0,0),(0,0)]]
    blocks = sorted(set(i for i,r in active))
    def loss(mask):
        options = [r[(mask >> i) & 1] for i,r in active]
        return sum(b for a,b in options), sum(a for a,b in options), mask
    pairs = [loss(sum(1 << i for i in s)) for n in range(len(blocks)+1)
             for s in itertools.combinations(blocks,n)]
    det = []
    for p in sorted(pairs):
        if not det or p[1] < det[-1][1]:
            det.append(p)
    mix = []
    for z in det:
        while len(mix) >= 2:
            x,y = mix[-2:]
            if (y[0]-x[0])*(z[1]-y[1]) > (y[1]-x[1])*(z[0]-y[0]):
                break
            mix.pop()
        mix.append(z)
    assert record["completed"] and record["first"] == det[0][:2] and record["last"] == det[-1][:2]
    assert record["absmax"] == loss(0)[:2] and record["clipped"] == loss(-1)[:2]
    assert (record["mixed_count"],record["count"]) == (len(mix),len(det))
    for key, curve in [("mixed",mix),("deterministic",det)]:
        raw = "".join(f"{b} {x} {mask:x}\n" for b,x,mask in curve).encode()
        assert record[key+"_sha256"] == hashlib.sha256(raw).hexdigest()
        if width == 64:
            saved = record["expected" if key == "mixed" else key]
            assert [(b,x,int(s,16)) for b,x,s in saved] == curve
    lo,hi = det[0][0], det[-1][0]
    probes = []
    for u in [lo-1,lo,Fraction(lo+hi,2),hi,loss(0)[0],loss(-1)[0]]:
        singles = [x for b,x,_ in det if b <= u]
        chords = [x + Fraction(u-b,t-b)*(y-x) for b,x,_ in det for t,y,_ in det
                  if b < u < t]
        probes.append([str(u), str(min(singles+chords)) if singles else None,
                       str(min(singles)) if singles else None])
    assert record["probes"] == probes


def small():
    rng = Random(20261224)
    trials = 0
    for n in (1,64,65,127,128,129,192,193,447,448,449,513):
        for _ in range(5):
            rows = [[(0,0),(0,0)]]*n
            for i in rng.sample(range(n),min(n,8)):
                rows[i] = [(rng.randrange(8), rng.randrange(8)) for _ in range(2)]
            result = a.compare(rows)
            oracle(rows,64,result["tiled"])
            oracle(rows,1,result["row"])
            trials += 1
    print("sparse tables",trials,"two policies, masks, digests, hulls, six probes each")


def guarded(rows,work,memory=a.RESIDENT):
    # Observe only transitions actually entered. Assert the pre-call bounds,
    # including the row's net allowance and any earlier refusal.
    seen = []
    def wrap(base,shifts,slots,budget,tick):
        seen.append([slots,budget,0])
        def merge(states,*args):
            assert 3*len(states) <= slots
            seen[-1][2] += 2*len(states)
            assert seen[-1][2] <= budget
            return real(states,*args)
        real = frontier.transition
        with patch.object(frontier,"transition",merge):
            return frontier.deterministic(base,shifts,slots,budget,tick)
    with patch.object(a,"deterministic",wrap):
        ans = a.compare(rows,work=work,memory=memory)
    t,r = ans["tiled"], ans["row"]
    k = (len(rows)+63)//64
    ctl = (2 << k)-1 if k <= 16 else 0
    assert t["control_expanded"] == ctl
    assert seen == [[memory-t["reserve"], work-ctl, t["expanded"]],
                    [memory-t["output_points"]-64-r["reserve"],
                     work-ctl-t["expanded"],r["expanded"]]]
    assert ans["expanded"] == ctl + t["expanded"] + r["expanded"] <= work
    return t,r


def budgets():
    # Powers of two give a maximal staircase. The last tile is one row.
    rows = [[(0,0),(0,0)]]*961
    for j in range(16):
        rows[64*j] = [(1<<j,0),(0,1<<j)]
    t,r = guarded(rows,262141,196689)
    assert [t[k] for k in ("count","high_pair","expanded","control_expanded")] == [
        65536,98304,131070,131071]
    assert not r["completed"] and r["start_work"] == 0
    print("16 tiles",t["count"],"points",t["expanded"],"+",t["control_expanded"])
    t,r = guarded([[(1,0),(0,1)]]*1088,15)
    assert [t["completed"],r["completed"],t["expanded"],r["expanded"]] == [False,False,12,2]
    print("double refusal",t["expanded"],"+",r["expanded"],"of 15")
    rows += [[(0,0),(0,0)]]*64
    rows[1024] = [(65536,0),(0,65536)]
    t,r = guarded(rows,a.EXPANSIONS,300)
    assert not t["completed"] and not r["completed"]
    assert [v["refusal"]["worst_resident"] for v in (t,r)] == [384,192]
    print("double slot refusal",t["refusal"]["before"],r["refusal"]["before"],"parents")
    # Prior example. Count prefix sizes analytically for unit or four-unit trades.
    v = [4 if 3 <= i <= 1009 or i == 2922 else 1 for i in range(4864)]
    s,charges = 1,[]
    for x in v:
        assert x <= s
        charges.append(2*s)
        s += x
    assert sum(charges) == 50_000_000 and s == 7889
    rows = [[(x,5329*x),(262144*x,0)] for x in v]
    t,r = guarded(rows,65210+59)
    assert t["completed"] and t["expanded"] == 65210
    assert not r["completed"] and r["expanded"] == 36 and r["start_work"] == 59
    used = t["expanded"]
    for i,x in enumerate(charges):
        if used+x > a.EXPANSIONS:
            break
        used += x
    print("prior example, charged",t["expanded"],"+",r["expanded"],"of 65269")
    print("production bound by prefix sums",i,"row merges,",used,"used, next",x)
    # A custom work limit can make the mandatory small control impossible.
    try:
        a.compare([[(1,0),(0,1)]],work=3)
    except AssertionError:
        print("custom work=3, one conflict raises AssertionError")
    else:
        raise AssertionError("expected the custom-budget limitation")


def receipt(folder):
    """Use real measurement I/O with only synthetic weights and activations."""
    class Staged:
        def __truediv__(self,name):
            return paths[name]
    w = torch.zeros(128,896,dtype=torch.bfloat16)
    w[0,:2] = torch.tensor([8.,1.])
    weights = folder/"model.safetensors"
    save_file({f"model.layers.0.self_attn.{p}_proj.weight": w.clone() for p in "kv"},str(weights))
    x = torch.zeros(64,896)
    x[:32,0], x[32:,1] = 127.,127.
    bits = c.bits(x)
    data = folder/"activations.npz"
    np.savez(data,b00_qkv=bits)
    meta = dict(checkpoint={weights.name:m.digest(weights)},panels_sha256="synthetic",
                data_sha256=m.digest(paths["night_data.py"]),guard_sha256=m.digest(paths["night_guard.py"]))
    m.dump(folder/"capture.json",dict(meta,activation_sha256=m.digest(data),
           capture_sha256=m.digest(paths["capture_shared.py"]),banks={"b00_qkv":c.raw_hash(bits)}))
    def point(s):
        return data if s == "data/activations.npz" else Path(s)
    def run(i):
        args = ["measure_shared.py","--first",str(i),"--count","1","--output",str(folder)]
        output = io.StringIO()
        with patch.object(m,"SCRIPTS",Staged()), patch.object(m,"Path",point), \
             patch.object(m,"prepare",return_value=(folder,None,None,None,meta.copy())), \
             patch.object(sys,"argv",args), patch.object(m,"poll") as tick, \
             contextlib.redirect_stdout(output):
            m.main()
        assert sum(t.kwargs.get("force",False) for t in tick.call_args_list) == 2
        return json.loads(output.getvalue())
    info = run(1)
    file = folder/info["file"]
    record = json.loads(gzip.decompress(file.read_bytes()))
    assert info["sha256"] == m.digest(file) and info["compressed_bytes"] == file.stat().st_size
    assert record["costs"]["rows"][0] == [[1,5329],[262144,0]]
    assert record["results"]["expanded"] == 11 and record["zero_weight"] == 127
    assert (folder/"reserved-001.json").exists()
    def interrupted(rows,tick):
        assert (folder/"reserved-002.json").exists()
        raise SystemExit(75)
    try:
        with patch.object(m,"compare",interrupted):
            run(2)
    except SystemExit as e:
        assert e.code == 75 and not (folder/"projection-002.json.gz").exists()
    else:
        raise AssertionError("missing simulated guard exit")
    for i in (1,2):
        with patch.object(m,"project",side_effect=AssertionError("duplicate project")):
            try:
                run(i)
            except FileExistsError:
                continue
            raise AssertionError("retry was accepted")
    print("synthetic .npz / safetensors / gzip, reservations and duplicate rejection")


census()
small()
budgets()
with TemporaryDirectory() as t:
    receipt(Path(t))

