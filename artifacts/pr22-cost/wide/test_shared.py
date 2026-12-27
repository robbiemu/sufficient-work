"""Run the Lean package's shared signed rows through the two native reductions."""
from collections import Counter
from pathlib import Path
import json
import sys

import numpy as np

from norm_split import CheckedEngine
from test_products import _reference, _compare


def source(f,key):
    v = np.zeros((1,f["width"]),np.float32)
    i = 0
    for run in f["runs"]:
        n = run["count"]
        v[0,i:i+n] = run[key]
        assert i+n<=v.shape[1] and int(v[0,i])==run[key]
        i += n
    return v


def run(lib):
    items = json.loads((Path(__file__).resolve().parent/"lean/fixtures.json").read_bytes())
    assert len(items)==5 and items[-1]["name"]=="signed-nonzero"
    for f in items:
        w,x = source(f,"weight"),source(f,"activation")
        true = _reference(w,x)[0,:,0]
        table = [[[v*2048]*2 for v in true]]
        h = f["expectedShift"]
        digits = Counter()
        for route in ("repair","compact"):
            e = CheckedEngine(lib,None,route)
            a,b = e.weights(np.repeat(w,64,0)),e.inputs(np.repeat(x,64,0))
            stats = _compare(e,a,b,table,"both",None,("exact",))["exact"]
            if f["name"] in ("signed-outlier","signed-nonzero"):
                target = sum(z["count"]*z["weight"]*z["activation"] for z in f["runs"])
                assert target<0
                for recipe in (0,1):
                    code = int(a.words[recipe,0].astype(np.int32) @ b.words[0,0].astype(np.int32))
                    assert code==(0 if f["name"]=="signed-outlier" else -14)
                    # Decoded product is in units of 2^-48. Compare
                    # signed and deliberately sign-flipped loss ticks.
                    decoded = code*int(a.units[recipe,0])*int(b.units[0,0])
                    assert true[recipe]==(((target<<48)-decoded)**2)<<436
                    flipped = (((-target<<48)-decoded)**2)<<436
                    assert (flipped==true[recipe])==(code==0)
            assert (a.info[:,0]==0).all() and (a.info[:,1]==f["weightShift"]).all()
            assert len(stats["recuts"])==2
            for half,part in enumerate(stats["recuts"]):
                assert part["success"]==(h is not None)
                if h is None:
                    assert not part["cuts"] and stats["reason"]=="digits"
                    continue
                assert stats["route"]==route and len(part["cuts"])==32
                assert (b.info[:,0]==0).all() and (b.info[:,1]==h).all()
                for j,_,cut,p,q in part["cuts"]:
                    assert cut==h
                    assert (p,q)==tuple(int(np.abs(v[32*half+j]).sum()) for v in (b.hi,b.lo))
                    digits[p,q] += 1
        assert sum(digits.values())==(128 if h is not None else 0)
        print(f["name"], "native cut", h, "and independent loss cells agree")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(sys.argv[1])
