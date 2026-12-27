"""Actual forward and backward check of the four algebraic reparameterizations."""
from time import perf_counter
START = perf_counter()
from hashlib import sha256
import json
from pathlib import Path
import resource

import features as ft
from features import torch, poll
import collect as c
import numpy as np
import paths
from contrasts import MODULE_DIGEST, TARGET

DEST = Path("receipts/gauge-check.json")


@torch.no_grad()
def scale(model, method, j):
    t = 2.**j
    if method == "readout":
        model.lm_head.weight.div_(t)
        module = model.gpt_neox.final_layer_norm
        module.weight.mul_(t)
        module.bias.mul_(t)
        return
    for i, layer in enumerate(model.gpt_neox.layers):
        if method == "late_qk" and i < 4:
            continue
        module = layer.attention.query_key_value
        for value in (module.weight, module.bias):
            x = value.view(8, 3, 64, *value.shape[1:])
            if method == "vo":
                x[:, 2].mul_(t)
            else:
                assert method in ("all_qk", "late_qk")
                x[:, 0].mul_(t)
                x[:, 1].div_(t)
        if method == "vo":
            layer.attention.dense.weight.div_(t)


def fingerprint(model):
    h = sha256()
    for v in model.parameters():
        poll()
        h.update(memoryview(v.detach().contiguous().numpy()).cast("B"))
    return h.digest()


def run(model, rows, loss):
    logits = []
    handle = model.lm_head.register_forward_hook(lambda m, args, y: logits.append(y.detach()))
    try:
        factors, losses = ft.factors(model, rows, loss, ft.AUDIT)
    finally:
        handle.remove()
    assert len(logits) == len(ft.AUDIT)
    grams = ft.full_grams(model, factors)
    x, d = factors[ft.HEAD]
    return grams, dict(logits=torch.stack(logits), losses=losses, input=x, cotangent=d)


def compare(model, rows, loss, stamp):
    ref_path = TARGET / ("easy0-"+loss+"-intact.json.gz")
    rec, g = paths.p.read(ref_path)
    z = paths.pieces(rec)
    g0, raw = run(model, rows, loss)
    assert raw["losses"].tolist() == [rec["losses"][i] for i in ft.AUDIT]
    trials = [(m, j) for m in paths.BLOCKS for j in (-4, 4)]
    data = []
    for method, j in [("readout", 0), *trials, ("all_qk", -3), ("readout", 5)]:
        t = perf_counter()
        poll(force=True)
        prediction = paths.change(g, z, method, j)[:, ft.AUDIT, :][:, :, ft.AUDIT]
        if j:
            scale(model, method, j)
            try:
                actual, fresh = run(model, rows, loss)
            finally:
                scale(model, method, -j)
            assert fingerprint(model) == stamp
        else:
            actual, fresh = g0, raw
        checks = {}
        for k, u in raw.items():
            v = fresh[k]
            if method == "readout" and k == "input":
                u = u*2.**j
            assert torch.isfinite(v).all()
            checks[k] = dict(bitwise=torch.equal(u.contiguous().view(torch.int32),
                                                 v.contiguous().view(torch.int32)),
                             max_abs=float((u-v).abs().max()), values=u.numel())
        dd = np.diagonal(prediction, axis1=1, axis2=2)
        assert np.all(dd > 0)
        errors = np.max(abs(actual-prediction)/np.sqrt(dd[:, :, None]*dd[:, None, :]), axis=(1, 2))
        data.append(dict(method=method, j=j, preregistered=(method, j) in trials,
                         restored=True, raw=checks, group_errors=errors.tolist(),
                         full_error=c.err(prediction, actual), measured=c.pack(actual),
                         elapsed=perf_counter()-t))
    return dict(trials=data, ref=sha256(ref_path.read_bytes()).hexdigest())


def main():
    assert not DEST.exists()
    model = ft.checkpoint()
    import transformers.models.gpt_neox.modeling_gpt_neox as impl
    assert sha256(Path(impl.__file__).read_bytes()).hexdigest() == MODULE_DIGEST
    stamp = fingerprint(model)
    rows = ft.panel("easy0")
    code = {n: sha256(Path(__file__).with_name(n).read_bytes()).hexdigest()
            for n in ("check_gauge.py", "contrasts.py", "collect.py", "paths.py", "features.py",
                      "policy.py", "prepare.py", "evaluate.py", "attention.py")}
    data = dict(code=code, indices=ft.AUDIT, groups=ft.GROUPS,
                results={loss: compare(model, rows, loss, stamp) for loss in paths.p.LOSSES})
    trials = sum((v["trials"] for v in data["results"].values()), [])
    wire = (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
    with DEST.open("xb") as f:
        f.write(wire)
    c.log(sha256=sha256(wire).hexdigest(), name=DEST.name, seconds=perf_counter()-START,
          peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
          mismatches=sum(not z["bitwise"] for r in trials for z in r["raw"].values()),
          max_group=max(max(r["group_errors"]) for r in trials),
          max_full=max(r["full_error"]["full"]["all"] for r in trials))


if __name__ == "__main__":
    assert __debug__
    main()
