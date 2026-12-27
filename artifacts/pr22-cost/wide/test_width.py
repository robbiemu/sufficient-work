"""Check the two dispatchers, disposal and restart on three synthetic maps."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import sys

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
from test_study import Tiny
from test_products import _table
import decisions as d
import wide_trial as trial
from transcript import replay, pin
from wide_rules import OPTIONS, schedule, rule


class Inputs:
    model = "qwen7"
    layout = {"q":("a","qkv",128,16), "v":("a","qkv",64,16),
              "down":("b","down",64,8208)}

    def __init__(self):
        rng = np.random.default_rng(811)
        self.w, self.x = {}, {}
        for name, (_,group,m,k) in self.layout.items():
            self.w[name] = np.zeros((m,k),np.float32)
            self.w[name][:,:16] = rng.integers(-7,8,size=(m,16))
            if group not in self.x:
                self.x[group] = np.zeros((64,k),np.float32)
                self.x[group][:,:16] = rng.integers(-15,16,size=(64,16))
        self.x["down"][0,2] = 2.**-34

    def inputs(self,i):
        return {name:x.copy() for name,x in self.x.items()},1

    def weight(self,i,name):
        return self.w[name].copy(),{"ns":1}


def check(lib):
    data = Inputs()
    ref = dict(maps={})
    for name, (_,group,m,k) in data.layout.items():
        # The unused columns are zero on both sides.
        cells = _table(data.w[name][:,:16].copy(),data.x[group][:,:16].copy())
        curve = d.checked(d.exact_curve(cells),cells)
        _,packet = d.transmit(cells,m,k)
        ref["maps"][name] = dict(table=cells,curve=curve,floor=curve[0][0],
                                load={},cap=None,packet=sha256(packet).hexdigest())
    engine = trial.CheckedEngine(lib,None,"repair")
    with TemporaryDirectory() as tmp, patch.object(trial,"Guard",Tiny):
        def simulate(restart=False):
            logs = {v:trial.Journal(Path(tmp)/(v+("-new" if restart and j%2 else "")),{"key":v})
                    for j,v in enumerate(OPTIONS)}
            return trial.evaluate(data,1,engine,ref,ref,logs)
        a,b = simulate(),simulate()
        # A full recovery never runs a product. Restoration traces must
        # neither modify a measured list nor wait for the next arm to free them.
        assert engine.lib.events is None
        before = pin(a["rows"])
        c = simulate(True)
        assert before==pin(a["rows"]) and c["resumed"]==4*len(data.layout)*7
        assert engine.lib.events is None
    count = 4*len(data.layout)*len(OPTIONS)
    assert not a["resumed"] and b["resumed"]==count
    assert pin(a["rows"])==pin(b["rows"]) and a["x_bytes"]==b["x_bytes"]
    for name,row in a["rows"].items():
        gold = ref["maps"][name]
        m,k = data.w[name].shape
        for r,seq in enumerate(row["passes"]):
            for orig,other in zip(seq,c["rows"][name]["passes"][r],strict=True):
                def trace(v):
                    return [p["recuts"] for call in v["calls"] for p in call["pieces"]]
                assert trace(orig)==trace(other)
            assert tuple(v["variant"] for v in seq)==schedule(row["pos"],r)
            for v in seq:
                assert v["method"]==rule(v["variant"],k)
                assert v["cache_miss"]==(name!="v")
                assert v["release_ns"]>=0 and v["dispatch_ns"]>=0
                assert replay(v,row["bounded"],gold,m,k,True,trial.budgets(gold["floor"]),[])>0
                if name=="down" and v["method"]=="direct":
                    assert v["calls"][0]["pieces"][0]["recuts"][0]["success"]
    from service import Service
    ask = Service.ask
    def capped(service,ceiling):
        if service.index==1:
            service.index += 1
            raise d.frontier.ResourceLimit({"expanded":15})
        return ask(service,ceiling)
    with TemporaryDirectory() as tmp, patch.object(trial,"Guard",Tiny):
        with patch.object(Service,"ask",capped):
            failure = simulate()
        assert failure["unknown"] and failure["rotation"]==0
        record = failure["rows"]["q"]["passes"][0][0]
        assert record["unknown"] and record["partial"]=={"expanded":15}
        assert record["request"]==2 and len(record["prefix_replies"])==1
        assert record["elapsed_ns"]>=record["prefix_ns"][0]>0
        # Removing the injected failure must not cause a retrial.
        assert pin(simulate()["rows"])==pin(failure["rows"])
    print(count,"width visits, release, interruption and terminal cap verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(sys.argv[1])
