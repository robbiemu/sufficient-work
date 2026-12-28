"""Stop before each kind of stage. Test the original conditional guard separately."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as Obj
from unittest.mock import patch
import json

import torch
import night_chunks as j
import night_direction as direct
from night_score import Block, Embedding, Full, Head


def run(root, first):
    m = j.engine
    def lin(h,k):
        return torch.nn.Linear(h,k,bias=False).requires_grad_(False)
    mlp = Obj(gate_proj=lin(3,5),up_proj=lin(3,5),down_proj=lin(5,3),act_fn=torch.nn.functional.silu)
    model = Obj(model=Obj(layers=[Obj(mlp=mlp)]*24))
    x = torch.randn(65,4,3)
    y = torch.randn_like(x)
    ids = torch.randint(11,(65,4))
    small = torch.randn(65,9)
    h,err = torch.randn(65,3),torch.randn(65,11)
    rows = list(range(65))
    counts = Counter()
    def evaluate(_model, ix, full):
        counts[full,tuple(ix)] += 1
        head = Head(h[ix],err[ix])
        if not full:
            return head,dict(count=len(ix))
        u,dv = x[ix],y[ix]
        du,v = direct.recover(mlp,u,dv)
        blocks = [Block(u*(a+1)/24,dv,u,dv*(24-a)/24,u,dv,du,v) for a in range(24)]
        return Full(Embedding(ids[ix],dv,head),small[ix],blocks),dict(count=len(ix))
    with patch.object(m,"evaluate",evaluate):
        ref,h0,f0 = m.measure(model,rows,first)
        assert len(counts)==34 and max(counts.values())==1
        counts.clear()
        for until in (3,19,34,41,58):
            tick = 0
            def stop():
                nonlocal tick
                if until==tick:
                    raise SystemExit(75)
                tick += 1
            with patch.object(j,"poll",stop):
                try:
                    j.measure(model,rows,first)
                except SystemExit as exc:
                    assert exc.code==75
                else:
                    raise AssertionError("did not stop")
            if until==3:
                journal = j.Journal(rows,first)
                path = journal.root
                assert j.Journal(rows[::-1],first).key != journal.key
                ptr = json.loads((path/(first+"-query")).read_bytes())
                q = path/ptr["area"]/"query.npz"
                good = q.read_bytes()
                q.write_bytes(good[:-1])
                try:
                    j.measure(model,rows,first)
                except AssertionError:
                    pass
                else:
                    raise AssertionError("missed corruption")
                q.write_bytes(good)
        result,h1,f1 = j.measure(model,rows,first)
        assert len(counts)==34 and max(counts.values())==1
        assert h0==h1 and f0==f1
        for k in ("full","head"):
            assert all(ref[k][a]==result[k][a] for a in ("rows","order"))
        for k in ("centered","raw","stored_bytes","parts","gram","fingerprints"):
            assert ref["direction"][k]==result["direction"][k], k
        pieces = result["chunks"]["parts"]
        assert len(pieces)==59 and sum(x["earlier"] for x in pieces.values())==58
        assert result["chunks"]["carried_s"] > 0
        j.complete(root/(first+".json"),result)
        assert not path.exists()
        print(first,"first. 5 stops, 59 segments, 34 calls, no duplicate, corruption refused, exact scores and Grams")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    torch.manual_seed(781)
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    with TemporaryDirectory() as dd:
        folder = Path(dd).resolve()
        (folder/"partial").mkdir()
        src = Path(__file__).resolve().parent
        for name in j.engine.SOURCE:
            p = src/name
            if not p.exists():
                p = src.parent/"checks"/name
            (folder/name).write_bytes(p.read_bytes())
        with (patch.object(j,"FOLDER",folder/"partial"),patch.object(j.engine,"SCRIPTS",folder),
              patch.object(j.engine,"poll",return_value=None),patch.object(j,"poll",return_value=None),
              patch.object(direct,"poll",return_value=None)):
            for mode in ("head","full"):
                run(folder,mode)
