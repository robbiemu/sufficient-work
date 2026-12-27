"""Resident ranking and gate for readout + attention groups 4 and 5 on held panels."""
from time import perf_counter
START = perf_counter()

import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import resource

from night_guard import poll
import timed as tm
from timed import ft, torch, F, p, log, parts, pair, priority_cost

HERE = Path(__file__).parent
DEST = Path("receipts/attention-clock")
ACTIVE = ("attn4", "attn5")


def small(model, row, loss):
    """Stop the reverse sweep below the last two blocks. No read of the outcome table."""
    ids, ix, target = ft.inputs(row, loss)
    x, d, bias, norm, handles = {}, {}, {}, {}, []

    def begin(m, args, result):
        if isinstance(result, tuple):
            return (result[0].detach().requires_grad_(),)+result[1:]
        return result.detach().requires_grad_()

    def capture(k):
        def save(module, args, out):
            x[k] = args[0].detach()[0]
            bias[k] = module.bias is not None
            if isinstance(module, torch.nn.LayerNorm):
                norm[k] = module.normalized_shape, module.eps
            out.register_hook(lambda grad: d.__setitem__(k, grad.detach()[0]))
        return save

    try:
        handles.append(model.gpt_neox.layers[3].register_forward_hook(begin))
        for name, m in model.named_modules():
            if isinstance(m, (torch.nn.Linear, torch.nn.LayerNorm)) and ft.block(name) in ACTIVE:
                handles.append(m.register_forward_hook(capture(name)))
        hidden = model.gpt_neox(input_ids=ids, use_cache=False).last_hidden_state[0].index_select(0, ix)
        scores = model.lm_head(hidden)
        dz, = torch.autograd.grad(F.cross_entropy(scores, target, reduction="mean"), scores)
        scores.backward(dz)
    finally:
        for handle in handles:
            handle.remove()
    assert len(x) == 6 and x.keys() == d.keys()
    groups = {}
    for k, a in x.items():
        b = d[k].double()
        if k in norm:
            dims, eps = norm[k]
            a = F.layer_norm(a, dims, eps=eps).double()
            groups[k] = None, torch.cat(((a*b).sum(0), b.sum(0))), False
        else:
            groups[k] = a.double(), b, bias[k]
    return (hidden.detach().double(), dz.double(), False), groups, {}


def features(model, row, loss, full):
    poll()
    if not full:
        return small(model, row, loss)
    example = tm.Example(model, row, loss, True)
    box = example.body()
    active = {k: box.pop(k) for k in list(box) if ft.block(k) in ACTIVE}
    assert len(active) == 6 and len(box) == 32
    return example.head, active, box


def request(model, rows, loss, name, draw):
    tic = perf_counter()
    charge = priority_cost(name)
    full = name != "head"
    qh, qi, qo = features(model, rows[64], loss, full)
    qn = pair(qh, qh).item()+parts(qi, None)[0]
    qf = qn+parts(qo, None)[0] if full else None
    after_query = perf_counter()
    head, ref = {}, {}

    def score(i, complete, save_proxy):
        h, selected, rest = features(model, rows[i], loss, complete)
        z, w = parts(selected, qi)
        z += pair(h, h).item()
        w += pair(h, qh).item()
        if save_proxy:
            head[i] = w/sqrt(qn*z)
        if complete:
            a, b = parts(rest, qo)
            ref[i] = (w+b)/sqrt(qf*(z+a))

    approved, sample = None, []
    if name == "kendall":
        sample = draw["kendall"][:32]
        for i in sample:
            score(i, True, True)
        approved = p.gate("kendall", sample, ref, head, draw, None)
        for i in range(64):
            if i not in ref:
                score(i, not approved, approved)
        result = p.order(head if approved else ref)
    else:
        for i in range(64):
            score(i, full, not full)
        result = p.order(ref if full else head)
    end = perf_counter()
    return dict(policy=name, seconds=end-tic, query_s=after_query-tic-charge,
                draw_s=charge, result=result, approved=approved, probe=sample,
                head=head, full=ref, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("rotation", type=int, choices=(0, 1, 2))
    a = ap.parse_args()
    poll(force=True)
    DEST.mkdir(exist_ok=True)
    code = {n: sha256((HERE/n).read_bytes()).hexdigest()
            for n in ("timed.py", "timed_attention.py", "features.py", "policy.py", "draws.json")}
    assert code["draws.json"] == "e7e48c887275b1b4942a44acf6c8cabff13e7ce251a4027a7a32706c26340747"
    draws = json.loads((HERE/"draws.json").read_bytes())
    t0 = perf_counter()
    model = ft.checkpoint()
    log(import_s=t0-START, load_s=perf_counter()-t0, code=code, rotation=a.rotation)
    dev = ft.panel("dev0")
    warmup = [request(model, dev, "letter", name, draws["dev0-letter-single"])
              for name in ("full", "head")]
    log(warmup=[z["seconds"] for z in warmup])
    tasks = p.tasks(4)[16:] if a.rotation else [("dev0", l) for l in p.LOSSES]
    for j, (key, loss) in enumerate(tasks):
        poll(force=True)
        name = key+"-"+loss+"-single"
        methods = ["full", "head", "kendall"]
        methods = methods[j % 3:]+methods[:j % 3]
        if a.rotation == 2:
            methods.reverse()
        rows = ft.panel(key)
        saved = {}
        for method in methods:
            tag = f"{a.rotation}-{j:02}-{method}"
            dest = DEST / (tag+".json")
            if dest.exists():
                prev = json.loads(dest.read_bytes())
                assert prev["code"] == code and prev["name"] == name
                assert prev["measurement"]["policy"] == method
                log(tag=tag, resume=True)
                saved[method] = prev["measurement"]
                continue
            measured = request(model, rows, loss, method, draws[name])
            payload = dict(code=code, name=name, order=methods, rotation=a.rotation, measurement=measured)
            data = (json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
            tmp = dest.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(dest)
            saved[method] = json.loads(data)["measurement"]
            log(tag=tag, approval=measured["approved"], seconds=measured["seconds"],
                peak_kib=measured["peak_kib"], sha256=sha256(data).hexdigest())
            poll()
        for method in ("full", "head"):
            baseline = saved[method][method]
            assert all(baseline[i] == v for i, v in saved["kendall"][method].items())


if __name__ == "__main__":
    run()
