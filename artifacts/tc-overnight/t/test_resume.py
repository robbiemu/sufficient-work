"""Exercise a load stop, same-task restart and corruption detection on tiny tensors."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace as Obj
from unittest.mock import patch

import torch

import night_direction as direct
from night_score import Embedding, Head
import night_resume as r


def run(where):
    torch.manual_seed(47)
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    def linear(m,n):
        return torch.nn.Linear(m,n,bias=False).requires_grad_(False)
    m = Obj(gate_proj=linear(2,4), up_proj=linear(2,4), down_proj=linear(4,2),
            act_fn=torch.nn.functional.silu)
    model = Obj(model=Obj(layers=[Obj(mlp=m)]*24))
    tape = direct.Tape(24)
    samples = []
    for _ in range(16):
        ids = torch.randint(9, size=(4,3))
        emb = Embedding(ids, torch.randn(4,3,2), Head(torch.randn(4,2),torch.randn(4,9)))
        u, dv = torch.randn(4,3,2), torch.randn(4,3,2)
        du,v = direct.recover(m,u,dv)
        b = Obj(u=u,dv=dv,du=du,v=v,q=u,dq=dv,o=u,do=dv)
        samples.append(Obj(emb=emb,small=torch.randn(4,2),blocks=[b]*24))
    first, second = list(range(64)), list(reversed(range(64)))
    with tape:
        for x in samples:
            tape.store(x)
        ref = tape.finish(model,first[:16],second[:16])
    head = [1/(i+1) for i in first]
    def score(_model,_enc,full,tape=None):
        if full:
            for x in samples:
                tape.store(x)
        values = head[::-1] if full else head
        return dict(rows=[[1.,1.,z] for z in values], order=second if full else first), values, head
    enc = ["synthetic"]
    with patch.object(r, "FOLDER",where), patch.object(r.engine,"pass_scores",score):
        with patch.object(r.FileTape, "finish", side_effect=SystemExit(75)):
            try:
                r.measure(model,enc,"head")
            except SystemExit as stop:
                assert stop.code == 75
            else:
                raise AssertionError("test failed to interrupt")
        key = r.snapshot(enc,"head")
        assert (where/key).exists() and not (where/r.snapshot(["other"],"head")).exists()
        with patch.object(r.engine,"pass_scores",side_effect=AssertionError("duplicate scoring")):
            pointer = json.loads((where/key).read_bytes())
            path = where/pointer["folder"]/"block-00"
            data = path.read_bytes()
            path.write_bytes(data[:-1])
            try:
                r.measure(model,enc,"head")
            except AssertionError as surprise:
                assert not str(surprise)
            else:
                raise AssertionError("bad digest undetected")
            path.write_bytes(data)
            trial,h,f = r.measure(model,enc,"head")
        assert trial["checkpoint"]["resumed"] and h == head and f == h[::-1]
        for k in ("raw","centered","parts","gram","stored_bytes","fingerprints"):
            assert trial["direction"][k] == ref[k]
        r.complete(where/"result.json",trial)
        assert [p.name for p in where.iterdir()] == ["result.json"]
        print("mock load stop, corruption refusal, same-task reuse, 24 block Grams and cleanup passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    with tempfile.TemporaryDirectory() as folder:
        # Only the local synthetic unit test replaces host telemetry.
        root = Path(folder).resolve()
        (root/"partial").mkdir()
        checkout = Path(__file__).resolve().parent
        for name in r.engine.SOURCE:
            path = checkout/name
            if not path.exists():
                path = checkout.parent/"checks"/name
            (root/name).write_bytes(path.read_bytes())
        with (patch.object(r,"poll",return_value=None), patch.object(direct,"poll",return_value=None),
              patch.object(r.engine,"SCRIPTS",root)):
            run(root/"partial")
