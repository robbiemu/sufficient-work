"""Resident CPU request comparisons. Never use archived outcomes to make a decision."""
from time import perf_counter
START = perf_counter()

import argparse
from hashlib import sha256
import json
from math import sqrt, fsum
from pathlib import Path
from random import SystemRandom
import resource

from night_guard import poll
import features as ft
from features import torch, F
import policy as p

HERE = Path(__file__).parent
DEST = Path("receipts/clock")


def log(**z):
    print(json.dumps(z, sort_keys=True, allow_nan=False), flush=True)


def pair(u, v):
    x, d, bias = u
    y, e, _ = v
    if x is None:
        return d @ e
    b = (x[:, None] == y[None, :]) if x.ndim == 1 else x @ y.T
    k = d @ e.T
    if bias:
        b += 1
    return (b*k).sum()


def parts(rows, query):
    self_term = torch.zeros((), dtype=torch.float64)
    cross = torch.zeros_like(self_term)
    assert query is None or query.keys() == rows.keys()
    for key, g in rows.items():
        self_term += pair(g, g)
        if query is not None:
            cross += pair(g, query[key])
    return self_term.item(), cross.item()


class Example:
    """A saved reverse tape can be consumed once after the head decision."""

    def __init__(self, model, row, loss, keep):
        poll()
        ids, ix, labels = ft.inputs(row, loss)
        self.ids = ids[0]
        self.dx = {}
        self.dy = {}
        self.norm = {}
        self.bias = {}
        handles = []

        def hook(key):
            out = self.dy

            def capture(m, args, result):
                self.dx[key] = args[0].detach()[0]
                self.bias[key] = m.bias is not None
                if isinstance(m, torch.nn.LayerNorm):
                    self.norm[key] = (m.normalized_shape, m.eps)
                result.register_hook(lambda grad: out.__setitem__(key, grad.detach()[0]))
            return capture

        try:
            if keep:
                for key, module in model.named_modules():
                    if key != ft.HEAD and isinstance(module, (torch.nn.Linear, torch.nn.LayerNorm)):
                        handles.append(module.register_forward_hook(hook(key)))
            with torch.set_grad_enabled(keep):
                self.x = model.gpt_neox.embed_in(ids).detach().requires_grad_(keep)
                y = model.gpt_neox(inputs_embeds=self.x, use_cache=False).last_hidden_state
                hidden = y[0].index_select(0, ix)
                self.logits = model.lm_head(hidden)
            if not keep:
                self.logits.requires_grad_()
            target = F.cross_entropy(self.logits, labels, ignore_index=-100, reduction="mean")
            self.d, = torch.autograd.grad(target, self.logits)
            self.head = (hidden.detach().double(), self.d.double(), False)
        finally:
            for h in handles:
                h.remove()

    def body(self):
        self.logits.backward(self.d)
        assert self.dx.keys() == self.dy.keys() and len(self.dx) == 37
        out = {ft.EMBED: (self.ids, self.x.grad[0].double(), False)}
        for k, x in self.dx.items():
            d = self.dy[k].double()
            if k in self.norm:
                shape, eps = self.norm[k]
                z = F.layer_norm(x, shape, eps=eps).double()
                out[k] = (None, torch.cat(((z*d).sum(0), d.sum(0))), False)
            else:
                out[k] = x.double(), d, self.bias[k]
        self.dx.clear()
        self.dy.clear()
        return out


def priority_cost(name):
    # A separate like-for-like draw pays the cost of generating priorities.
    # It has no route to the policy, which uses only the archived permutation.
    if name in ("head", "full"):
        return 0.0
    tic = perf_counter()
    SystemRandom().sample(range(64), 64)
    return perf_counter()-tic


def request(model, rows, loss, name, draw):
    tic = perf_counter()
    charge = priority_cost(name)
    full = name != "head"
    charged_head = name in ("direction", "recall")
    q = Example(model, rows[64], loss, full)
    qh = q.head
    qn = pair(qh, qh).item()
    qb = q.body() if full else None
    qf = parts(qb, None)[0]+qn if full else None
    start_rows = perf_counter()
    head, ref = {}, {}
    saved = {}
    coord = {}  # One exact readout component for the nonvanishing test.
    vocab = int(torch.argmax(qh[1][0].abs())) if name == "direction" else 0

    def first(i, keep, rank_head):
        ex = Example(model, rows[i], loss, keep)
        x, d, _ = ex.head
        h2 = pair(ex.head, ex.head).item()
        cross = pair(ex.head, qh).item()
        if rank_head:
            head[i] = cross/sqrt(h2*qn)
        if name == "direction":
            coord[i] = (x[:, 0]*d[:, vocab]).tolist()
        if keep:
            saved[i] = ex, h2, cross

    def finish(i):
        ex, h2, cross = saved.pop(i)
        b2, bc = parts(ex.body(), qb)
        ref[i] = (bc+cross)/sqrt((b2+h2)*qf)

    sample = []
    approved = None
    visible = None
    if name in ("full", "head"):
        for i in range(64):
            first(i, full, not full)
            if full:
                finish(i)
        result = p.order(ref if full else head)
    else:
        if charged_head:
            for i in range(64):
                first(i, True, True)
            a = p.order(head)
            if name == "direction":
                # Input factors are FP32. Each product and factor 3 fit in FP64.
                inside = set(a[:16])
                projected = fsum((3 if i in inside else -1)*r for i in range(64) for r in coord[i])
                visible = projected != 0.0
        else:
            a = None
        sample = p.probes(name, draw, a)
        for i in sample:
            if not charged_head:
                first(i, True, True)
            finish(i)
        approved = p.gate(name, sample, ref, head, draw, visible)
        for i in range(64):
            if i in ref:
                continue
            if not charged_head:
                first(i, not approved, approved)
            if not approved:
                finish(i)
        result = (a if charged_head else p.order(head)) if approved else p.order(ref)
    saved.clear()
    end = perf_counter()
    return dict(policy=name, seconds=end-tic, query_s=start_rows-tic-charge, draw_s=charge,
                result=result, approved=approved, probe=sample, visible=visible,
                head=head, full=ref, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("rotation", type=int, choices=[0, 1, 2])
    ap.add_argument("begin", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=16)
    a = ap.parse_args()
    poll(force=True)
    DEST.mkdir(exist_ok=True)
    code = {n: sha256((HERE/n).read_bytes()).hexdigest()
            for n in ("timed.py", "features.py", "policy.py", "draws.json")}
    assert code["draws.json"] == "e7e48c887275b1b4942a44acf6c8cabff13e7ce251a4027a7a32706c26340747"
    draws = json.loads((HERE/"draws.json").read_bytes())
    t0 = perf_counter()
    model = ft.checkpoint()
    log(import_s=t0-START, load_s=perf_counter()-t0, code=code, rotation=a.rotation)
    # Always warm the new process on development data.
    dev = ft.panel("dev0")
    warmup = [request(model, dev, "letter", name, draws["dev0-letter-single"])
              for name in ("full", "head")]
    log(warmup=[z["seconds"] for z in warmup])
    tasks = p.tasks(2) if a.rotation else [("dev0", l) for l in p.LOSSES]
    for j, (key, loss) in enumerate(tasks):
        if not (a.begin <= j < a.end):
            continue
        name = key+"-"+loss+"-single"
        methods = list(p.METHODS)
        k = j % len(methods)
        methods = methods[k:]+methods[:k]
        if a.rotation == 2:
            methods.reverse()
        poll(force=True)
        rows = ft.panel(key)
        for method in methods:
            tag = f"{a.rotation}-{j:02}-{method}"
            dest = DEST / (tag+".json")
            if dest.exists():
                cached = json.loads(dest.read_bytes())
                assert cached["code"] == code and cached["name"] == name
                assert cached["measurement"]["policy"] == method
                log(tag=tag, resume=True)
                continue
            measured = request(model, rows, loss, method, draws[name])
            payload = dict(code=code, name=name, order=methods, rotation=a.rotation, measurement=measured)
            data = (json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
            tmp = dest.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(dest)
            log(tag=tag, approval=measured["approved"], seconds=measured["seconds"],
                peak_kib=measured["peak_kib"], sha256=sha256(data).hexdigest())
            poll()


if __name__ == "__main__":
    run()
