"""Timed full, attention-only diagnostic, and multiplicity-adjusted depth choice."""
from time import perf_counter
START = perf_counter()

import argparse
import json
from hashlib import sha256
from math import sqrt
from pathlib import Path
import resource

from night_guard import poll
import transfer as tr
from transfer import c, ft, torch, p, tp
from features import F
from timed import pair, parts, priority_cost
from transfer_inputs import record

DEST = Path("receipts/transfer-clock")
METHODS = ("full", "pilot", "adaptive")


def groups(mode):
    names = ft.GROUPS
    if mode == "full":
        return set(names)
    return {names[j] for j in tp.indices(ft.DEPTH)[mode]}


def extract(model, row, mode, active):
    poll()
    ids, ix, target = ft.inputs(row, "response")
    inp, adj, mods, hooks = {}, {}, {}, []

    def begin(module, args, out):
        if isinstance(out, tuple):
            return (out[0].detach().requires_grad_(),)+out[1:]
        return out.detach().requires_grad_()

    def track(key):
        def capture(m, args, y):
            assert key not in inp
            inp[key], mods[key] = args[0].detach()[0], m
            y.register_hook(lambda v: adj.__setitem__(key, v.detach()[0]))
        return capture

    try:
        if mode == "attention":
            hooks.append(model.gpt_neox.layers[-3].register_forward_hook(begin))
        elif mode == "suffix":
            hooks.append(model.gpt_neox.layers[ft.DEPTH*2//3-1].register_forward_hook(begin))
        if mode != "head":
            for name, layer in model.named_modules():
                if name == ft.HEAD or not isinstance(layer, (torch.nn.Linear, torch.nn.LayerNorm)):
                    continue
                if ft.block(name) in active:
                    hooks.append(layer.register_forward_hook(track(name)))
        x = model.gpt_neox.embed_in(ids).detach().requires_grad_(mode == "full")
        h = model.gpt_neox(inputs_embeds=x, use_cache=False).last_hidden_state[0].index_select(0, ix)
        scores = model.lm_head(h)
        if mode == "head":
            scores.requires_grad_()
        dz, = torch.autograd.grad(F.cross_entropy(scores, target, reduction="mean"), scores)
        if mode != "head":
            scores.backward(dz)
    finally:
        for handle in hooks:
            handle.remove()
    assert inp.keys() == adj.keys()
    assert len(inp) == dict(head=0, attention=6, suffix=2*ft.DEPTH+1, full=6*ft.DEPTH+1)[mode]
    data = {k: {} for k in active}
    data["head"][ft.HEAD] = h.detach().double(), dz.double(), False
    if mode == "full":
        data["embedding"][ft.EMBED] = ids[0], x.grad[0].double(), False
    for k, v in inp.items():
        m = mods[k]
        g = adj[k].double()
        if isinstance(m, torch.nn.LayerNorm):
            u = F.layer_norm(v, m.normalized_shape, eps=m.eps).double()
            item = (None, torch.cat(((u*g).sum(0), g.sum(0))), False)
        else:
            item = (v.double(), g, m.bias is not None)
        data[ft.block(k)][k] = item
    assert all(data.values())
    return data


def request(model, rows, policy, draw):
    begin = perf_counter()
    charge = priority_cost(policy)
    # One canonical summation order per metric, also in the direct baseline.
    masks = ["full"] if policy == "full" else ["full", "attention"] if policy == "pilot" else [
        "full", *tp.CUTS]
    active = {k: groups(k) for k in masks}
    names = {k: [item for item in ft.GROUPS if item in v] for k, v in active.items()}
    q = extract(model, rows[64], "full", active["full"])
    qpart = {k: parts(q[k], None)[0] for k in names["full"]}
    qn = {method: sum(qpart[k] for k in names[method]) for method in masks}
    assert min(qn.values()) > 0
    query = perf_counter()-begin-charge
    scores = {name: {} for name in masks}

    def score(i, mode, all_scores):
        g = extract(model, rows[i], mode, active[mode])
        dots = {name: parts(g[name], q[name]) for name in names[mode]}
        for key in masks if all_scores else [mode]:
            n = sum(dots[name][0] for name in names[key])
            d = sum(dots[name][1] for name in names[key])
            assert n > 0
            scores[key][i] = d/sqrt(n*qn[key])

    sample, method, pairs = [], "full", {}
    if policy != "full":
        sample = draw["kendall"][:32]
        for i in sample:
            score(i, "full", True)
        method, pairs = tp.decide(scores["full"], scores, sample, policy)
    for i in range(64):
        if i not in scores["full"]:
            score(i, method, False)
    ranking = p.order(scores[method])
    seconds = perf_counter()-begin
    return dict(policy=policy, seconds=seconds, draw_s=charge, query_s=query, sample=sample,
                method=method, pairs=pairs, result=ranking, scores=scores,
                peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=tp.MODELS)
    ap.add_argument("rotation", type=int, choices=[0, 1, 2])
    a = ap.parse_args()
    DEST.mkdir(exist_ok=True)
    code = tr.provenance(("transfer_clock.py", "timed.py"))
    draws = tr.priorities()
    c.log(imports=perf_counter()-START, code=code)
    model = tr.load(a.model)
    dev = ft.panel("dev0")
    test = [request(model, dev, name, draws["dev0-single"])["seconds"] for name in ("full", "pilot")]
    c.log(warmup=test)
    for j, key in enumerate(tp.keys(2) if a.rotation else ["dev0"]):
        priorities = draws[key+"-single"]
        rows = dev if key == "dev0" else record(key)
        m = j % len(METHODS)
        rotation = METHODS[m:]+METHODS[:m]
        if a.rotation == 2:
            rotation = rotation[::-1]
        for policy in rotation:
            poll(force=True)
            name = f"{a.model}-{a.rotation}-{key}-{policy}.json"
            dest = DEST/name
            if dest.exists():
                prev = json.loads(dest.read_bytes())
                assert prev["code"] == code and prev["key"] == key and prev["policy"] == policy
                assert prev["model"] == a.model and prev["rotation"] == a.rotation
                continue
            data = request(model, rows, policy, priorities)
            payload = tr.wire(dict(model=a.model, key=key, rotation=a.rotation, code=code, **data))
            tmp = dest.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(payload)
            tmp.rename(dest)
            c.log(name=name, sha256=sha256(payload).hexdigest(), seconds=data["seconds"],
                  depth=data["method"], peak=data["peak"])


if __name__ == "__main__":
    assert __debug__
    run()
