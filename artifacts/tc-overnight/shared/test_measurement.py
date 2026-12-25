"""Local synthetic integration checks. No parameter checkpoint or public inputs."""
import gzip
import json
from pathlib import Path
from random import Random
import tempfile
from types import SimpleNamespace as Obj
from unittest.mock import patch

import numpy as np
import torch
from safetensors import safe_open
from safetensors.torch import save_file

import capture_shared as capture
import measure_shared as measure
from frontier import evaluate, summarize, reduce_choices, deterministic
from measurement import compare, all_assignments, lower_hull_check


def compare_solvers():
    rng = Random(391)
    trials = 0
    for n in range(1,10):
        for _ in range(25):
            rows = [tuple((rng.randrange(15),rng.randrange(15)) for _ in range(2)) for i in range(n)]
            stats = compare(rows)
            for label,w in [("tiled",64),("row",1)]:
                old = summarize(rows,w)
                for k in ("probes","count","expanded","mixed_sha256","deterministic_sha256"):
                    assert old[k] == stats[label][k]
            det,_ = deterministic(*reduce_choices(rows))
            brute = all_assignments(rows, lambda:None)
            assert [p[:2] for p in det] == [p[:2] for p in brute]
            assert all(evaluate(rows,p[2]) == p for p in det)
            trials += 1
    print("two policies",trials,"seeded comparisons and exhaustive controls")
    rows = [[(1,0),(0,1)]]*8
    # One tile control pays three nodes, the tile merge two. Eight unit
    # row trades have 1 through 8 parents. Neither alone exhausts 76.
    passes = compare(rows,work=77)
    limited = compare(rows,work=76)
    assert passes["expanded"] == 77 and passes["row"]["completed"]
    assert limited["expanded"] == 61 and limited["row"]["refusal"]["before"] == 8
    assert limited["row"]["start_work"] == 71 and not limited["row"]["completed"]
    assert limited["row"]["mixed_count"] == 2
    assert all(len(p) == 2 for p in limited["row"]["probes"])
    # Reserve for the tile's output and checks, then the expected row
    # curve, then 3*8 states. Stop one slot below the last expansion.
    required = passes["tiled"]["output_points"] + 64 + passes["row"]["reserve"] + 24
    assert compare(rows,memory=required)["row"]["completed"]
    cap = compare(rows,memory=required-1)["row"]
    assert not cap["completed"] and cap["refusal"]["worst_resident"] == 24
    print("aggregate expansion equality and one below",77,76,"slots",required,required-1)
    try:
        lower_hull_check([(0,4,0),(1,1,1),(2,0,3)],[(0,4,0),(2,0,3)])
    except AssertionError:
        pass
    else:
        raise AssertionError("bad segment survived")
    # Two equal-cost assignments do not require the same mask.
    assert compare([[(0,0),(0,0)]])["row"]["count"] == 1


class Fake(torch.nn.Module):
    def __init__(self,m,d):
        super().__init__()
        self.weight = torch.empty(m,d,device="meta")

    def forward(self,x):
        return x


class Synthetic:
    def __init__(self):
        self.layers = []
        for _ in range(24):
            block = Obj(mlp=Obj(),self_attn=Obj())
            for name,(path,group,m,d) in capture.PROJECTION.items():
                setattr(getattr(block,path),name,Fake(m,d))
            self.layers.append(block)

    def __call__(self,input_ids,use_cache):
        assert not use_cache and input_ids.shape == (4,64)
        x = input_ids.float()[:,:,None]
        for block in self.layers:
            for name,(path,group,m,d) in capture.PROJECTION.items():
                getattr(getattr(block,path),name)(x.expand(-1,-1,d))
        return Obj(last_hidden_state=x.expand(-1,-1,896))


def synthetic():
    data = [([0]*i+[i+1],0,0,[]) for i in range(64)]
    model = Synthetic()
    with patch.object(capture,"poll",return_value=None):
        banks = capture.capture(Obj(model=model),data)
    assert len(banks) == 96
    for raw in banks.values():
        assert np.all(capture.as_float(raw) == np.arange(1,65)[:,None])
    print("96 banks from 168 synthetic pre-hooks, 64 different final positions")
    assert len(measure.TASKS) == len(set(measure.TASKS)) == 168
    assert {x for x,y in measure.TASKS[:14]} == {0,12}
    # A two-row W4A8 conflict inside a tensor with a real k_proj shape.
    w = torch.zeros(128,896,dtype=torch.bfloat16)
    w[0,:2] = torch.tensor([8.,1.])
    w[64,:2] = torch.tensor([16.,4.])
    x = torch.zeros(64,896)
    x[:32,0],x[32:,1] = 127.,127.
    raw = capture.bits(x)
    bank = {"b00_qkv":raw}
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"control.safetensors"
        save_file({"model.layers.0.self_attn.k_proj.weight":w},str(path))
        with safe_open(str(path), framework="pt",device="cpu") as src, patch.object(measure,"poll"):
            row = measure.project(src,bank,dict(banks={"b00_qkv":capture.raw_hash(raw)}),0,"k_proj")
        rows = row["costs"]["rows"]
        assert rows[0] == [[1,5329],[262144,0]] and rows[64] == [[4,85264],[1048576,0]]
        row["results"] = compare(rows)
        c = row["results"]["tiled"]
        assert c["count"] == 4 and c["mixed_count"] == 3
        assert c["deterministic"] == [[0,1310720,"3"],[5329,1048577,"2"],
                                      [85264,262148,"1"],[90593,5,"0"]]
        assert row["results"]["row"]["count"] == 4
        assert row["w_bits"] == 128*(4*896+16) and row["x_bits"] == 64*(8*896+16)
        file = Path(folder)/"output.gz"
        size,zipped,h = measure.commit_gzip(file,row)
        back = json.loads(gzip.decompress(file.read_bytes()))
        assert measure.data_bytes(back) == measure.data_bytes(row)
        assert zipped == file.stat().st_size and h == measure.digest(file)
        print("128x896, 32+32, short support",c["deterministic"],"mixed",c["mixed_count"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    compare_solvers()
    synthetic()
