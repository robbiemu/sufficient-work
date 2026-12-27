"""Two synthetic maps share a bank. Repeat by verified journal recovery only."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if (HERE.parent/"tc-overnight").is_dir():
    sys.path[:0] = [str(HERE.parent / d) for d in
                    ("tc-overnight/checks", "tc-overnight/shared", "tc-followup/calibration")]
import decisions as d
import paired
import reference
from test_study import Tiny
from unittest.mock import patch
from oracle import pin
from transcript import replay


class Layer:
    layout = {name:("attn","qkv",128,32) for name in ("q","k")}
    model = "qwen"

    def __init__(self):
        rand = np.random.default_rng(4417)
        self.x = rand.integers(-32,32,size=(64,32)).astype(np.float32)
        self.x[:,0] = 2.**-24
        self.w = {m:rand.integers(-20,21,size=(128,32)).astype(np.float32) for m in self.layout}
        self.w["q"][1,0] = 2.**-133
        self.w["k"][:,1] = 2.**-27

    def inputs(self,i):
        return {"qkv":self.x},1

    def weight(self,i,name):
        return self.w[name],{"ns":1}


def check(lib,joint):
    from hashlib import sha256
    sample = Layer()
    ref = {"maps":{}}
    for name in sample.layout:
        t = reference.evaluate(sample.w[name],sample.x)
        curve = d.checked(d.exact_curve(t),t)
        v = d.loss_sketch.pack(128,32,*d.loss_sketch.grouped_coefficients(t,1))
        ref["maps"][name] = dict(table=t,curve=curve,floor=curve[0][0],
                                load={},cap=None,packet=sha256(v).hexdigest())
    engines = dict(direct=paired.p.Engine(lib,None),fused=paired.Paired(joint,None),
                   endpoint=paired.Paired(joint,None,endpoint=True))
    with TemporaryDirectory() as tmp, patch.object(paired, "Guard", Tiny):
        def simulate():
            logs = {k:paired.Journal(Path(tmp)/k,{"key":k}) for k in paired.OPTIONS}
            return paired.evaluate(sample,0,engines,ref,ref,Tiny(),logs)
        first, resumed = simulate(), simulate()
        assert first["resumed"] == 0 and resumed["resumed"] == 80
        assert pin(first["rows"]) == pin(resumed["rows"])
    for name, row in resumed["rows"].items():
        target = ref["maps"][name]
        stress = [b+e for b,_,_ in target["curve"] for e in (-1,0,1)]
        for trial in row["passes"]:
            for outcome in trial:
                replay(outcome,row["bounded"],target,128,32,False,paired.budgets(target["floor"]),
                       stress,paired=outcome["variant"] in paired.PAIRS)
    print("80 paired method visits recovered and replayed with a shared bank")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(sys.argv[1],sys.argv[2])
