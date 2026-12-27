"""Prospective, depth selected from the query alone. All other decisions use the locked pilot."""
from time import perf_counter
START = perf_counter()
import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import resource

from night_guard import poll
import transfer as tr
from transfer import ft, p, c, tp, torch
from transfer_clock import extract, parts, priority_cost
from fresh_prepare import OUTPUT, KINDS, record
import energy_policy as ep

DEST = Path("receipts/fresh")


def partial(model, row, active, depth):
    if depth == 0:
        return extract(model, row, "head", active)
    assert 0 < depth < ft.DEPTH
    poll()
    ids, idx, labels = ft.inputs(row, "response")
    data = {k:{} for k in active}
    inputs, grads, hooks = {}, {}, []

    def begin(mod, args, out):
        if isinstance(out, tuple):
            return (out[0].detach().requires_grad_(),)+out[1:]
        return out.detach().requires_grad_()

    def track(key):
        def record(layer,args,y):
            inputs[key] = layer, args[0].detach()[0]
            y.register_hook(lambda dy: grads.__setitem__(key,dy[0].detach()))
        return record

    try:
        hooks.append(model.gpt_neox.layers[-depth-1].register_forward_hook(begin))
        for k, layer in model.named_modules():
            if isinstance(layer, (torch.nn.Linear,torch.nn.LayerNorm)) and ft.block(k) in active and k!=ft.HEAD:
                hooks.append(layer.register_forward_hook(track(k)))
        x = model.gpt_neox.embed_in(ids)
        h = model.gpt_neox(inputs_embeds=x, use_cache=False).last_hidden_state[0].index_select(0,idx)
        scores = model.lm_head(h)
        dz, = torch.autograd.grad(ft.F.cross_entropy(scores,labels,ignore_index=-100), scores)
        scores.backward(dz)
    finally:
        for hdl in hooks:
            hdl.remove()
    assert inputs.keys()==grads.keys() and len(grads)==6*depth+1
    data["head"][ft.HEAD] = h.detach().double(), dz.double(), False
    for key,(layer,u) in inputs.items():
        g = grads[key].double()
        if isinstance(layer,torch.nn.LayerNorm):
            act = ft.F.layer_norm(u,layer.normalized_shape,eps=layer.eps).double()
            item = (None,torch.cat(((act*g).sum(0),g.sum(0))),False)
        else:
            item = (u.double(),g,layer.bias is not None)
        data[ft.block(key)][key] = item
    assert all(data.values())
    return data


def request(model, rows, plan, label):
    t = perf_counter()
    duration = priority_cost(label)
    names = list(ft.GROUPS)
    all_blocks = set(names)
    q = extract(model, rows[64], "full", all_blocks)
    length = {k:parts(q[k],None)[0] for k in names}
    total = sum(length.values())
    assert total > 0
    selected, depth = [], ft.DEPTH
    if label != "full":
        for d in range(ft.DEPTH):
            trial = ["head"] + (["final"]+names[-2*d:] if d else [])
            if sum(length[k] for k in trial)/total >= .9:
                selected, depth = trial, d
                break
    chosen = set(selected)
    qmass = sum(length[k] for k in selected)
    setup = perf_counter()-t
    direct, proxy = {}, {}
    def add(i, use_partial):
        feats = partial(model, rows[i], chosen, depth) if use_partial else extract(
            model, rows[i], "full", all_blocks)
        dots = {key:parts(feats[key],q[key]) for key in (selected if use_partial else names)}
        def value(which, qn):
            n = sum(dots[k][0] for k in which)
            assert n > 0 and qn > 0
            return sum(dots[k][1] for k in which)/sqrt(n*qn)
        if not use_partial:
            direct[i] = value(names,total)
        if selected and (use_partial or len(direct)<=32):
            proxy[i] = value(selected,qmass)

    probe, discord, release = [], None, False
    if selected:
        probe = plan[:32]
        for i in probe:
            add(i,False)
        discord = p.inversions(p.order(direct,probe),p.order(proxy,probe))
        release = discord <= 48
    for i in range(64):
        if i not in direct:
            add(i,release)
    result = p.order(proxy if release else direct)
    seconds = perf_counter()-t
    return dict(depth=depth, selected=selected, cost=seconds, full=direct, proxy=proxy,
                sample=probe, order=result, pilot=release, discord=discord, setup=setup,
                draw=duration, energy=[length[k] for k in names], method=label)


def reference(model, rows, key, plans):
    t = perf_counter()
    g, losses, times = tr.collect(model, rows)
    times["grams"]=perf_counter()-t
    t=perf_counter()
    audit = tr.audit(model, rows,g,losses) if key=="bool" else None
    times["audit"]=perf_counter()-t
    requests = {q:ep.measure(g,q,plans[q][:32],False) for q in p.QUERIES}
    return dict(seconds=times, losses=losses, audit=audit, grams=c.pack(g), requests=requests,
                groups=ft.GROUPS, ids=list(range(68)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model",choices=tp.MODELS)
    ap.add_argument("action",choices=["reference","first","second"])
    a = ap.parse_args()
    poll(force=True)
    DEST.mkdir(exist_ok=True)
    code = tr.provenance(("fresh.py","fresh_prepare.py","energy_policy.py","fresh.json",
                          "fresh-draws.json","transfer_clock.py","timed.py","evaluate.py"))
    code["fresh-inputs.json"] = sha256(OUTPUT.read_bytes()).hexdigest()
    assert code["fresh-draws.json"]=="b893e35b6199fb0a546591b7b23496a722349087a36fd1362256b99af2c48a78"
    plans = json.loads(Path(__file__).with_name("fresh-draws.json").read_bytes())
    assert all(sorted(p)==list(range(64)) for d in plans.values() for p in d.values())
    model = tr.load(a.model)
    c.log(setup=perf_counter()-START, code=code)
    if a.action != "reference":
        dev = ft.panel("dev0")
        c.log(warm=[request(model,dev,list(range(64)),name)["cost"] for name in ("full","policy")])
    for i,key in enumerate(KINDS):
        rows = record(key)
        if a.action == "reference":
            labels = ["reference"]
        else:
            labels = ["full","policy"]
            if (i%2==1) != (a.action=="second"):
                labels.reverse()
        for label in labels:
            poll(force=True)
            filename = DEST/f"{a.model}-{key}-{a.action}-{label}.json.gz"
            if filename.exists():
                prev = json.loads(gzip.decompress(filename.read_bytes()))
                assert prev["code"]==code and prev["model"]==a.model and prev["key"]==key
                assert prev["action"]==a.action and prev["label"]==label
                continue
            t=perf_counter()
            if label=="reference":
                rec = reference(model, rows,key,plans[key])
            else:
                rec = request(model,rows,plans[key]["single"],label)
            rec.update(model=a.model, key=key, action=a.action, label=label, code=code,
                       peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            data = gzip.compress(tr.wire(rec),compresslevel=4,mtime=0)
            tmp = filename.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(filename)
            c.log(name=filename.name, elapsed=perf_counter()-t, sha256=sha256(data).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
