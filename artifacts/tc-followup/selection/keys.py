"""Key-head, position, rotary, bias and derivative checks with an actual suffix reverse sweep."""
from time import perf_counter
START = perf_counter()
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource

from night_guard import poll
import transfer as tr
from transfer import ft, p, tp, c, torch, np
from features import F
from contrasts import MODULE_DIGEST, TARGET
from paths import pieces

DEST = Path("receipts/keys")
TYPES = ("all", "first", "rest", "rotary", "bias")


def capture(model, rows, loss):
    """The early layers have no trainable parameters. Attach gradients only to the last two."""
    inputs, adj, hooks = defaultdict(list), defaultdict(list), []
    values = []
    heads = model.config.num_attention_heads

    def begin(module, args, out):
        if isinstance(out, tuple):
            return (out[0].detach().requires_grad_(),)+out[1:]
        return out.detach().requires_grad_()

    def track(j):
        def hook(module, args, out):
            assert module.bias is not None
            inputs[j].append(args[0][0].detach())

            def back(d):
                kd = d[0].reshape(-1, heads, 3, 64)[:, :, 1].detach()
                adj[j].append(kd.clone())
            out.register_hook(back)
        return hook

    try:
        layers = model.gpt_neox.layers
        hooks.append(layers[-3].register_forward_hook(begin))
        for j in range(2):
            mod = layers[j-2].attention.query_key_value
            hooks.append(mod.register_forward_hook(track(j)))
        for row in rows:
            poll()
            ids, ix, target = ft.inputs(row, loss)
            x = model.gpt_neox.embed_in(ids)
            h = model.gpt_neox(inputs_embeds=x, use_cache=False).last_hidden_state
            output = model.lm_head(h[0].index_select(0, ix))
            value = F.cross_entropy(output, target, ignore_index=-100, reduction="mean")
            value.backward()
            values.append(float(value.detach()))
    finally:
        for h in hooks:
            h.remove()
    assert all(len(inputs[j]) == len(adj[j]) == 68 for j in range(2))
    return [(torch.stack(inputs[j]), torch.stack(adj[j])) for j in range(2)], values


def grams(x, d, rotary):
    # Appending a constant accounts for the bias gradient, including cross-position terms.
    x, d = x.double(), d.double()
    n, t, dim = x.shape
    feat = torch.cat((x, torch.ones((n, t, 1), dtype=x.dtype)), dim=2)
    tables = []
    for a in range(d.shape[2]):
        poll()
        w = d[:, :, a, :].transpose(1, 2).contiguous()
        delta = torch.bmm(w, feat)
        front = w[:, :, :1]*feat[:, :1]
        rest = torch.bmm(w[:, :, 1:], feat[:, 1:])
        assert torch.allclose(delta, front+rest, rtol=2e-11, atol=1e-11)
        parts = [delta, front, rest, delta[:, :rotary], delta[:, :, -1]]
        tables.append(torch.stack([ft.dense_gram(part) for part in parts]))
    q = torch.stack(tables)
    assert torch.isfinite(q).all()
    stats = dict(inputs_sq=x.square().sum(-1).tolist(),
                 cotangents_sq=d.square().sum(-1).transpose(1, 2).tolist(),
                 distinct_initial=len(torch.unique(x[:, 0], dim=0)))
    return ((q+q.mT)*.5).numpy(), stats


def one(model, key, loss, tag, code):
    poll(force=True)
    t = perf_counter()
    name = f"{key}-{loss}" if tag == "base" else f"{tag}-{key}"
    dest = DEST/(name+".json.gz")
    if dest.exists():
        prev = json.loads(gzip.decompress(dest.read_bytes()))
        assert (prev["key"], prev["loss"], prev["model"]) == (key, loss, tag)
        assert prev["code"] == code
        return
    rows = ft.panel(key) if tag == "base" else tr.record(key)
    inp = [r["prefix"][0] for r in rows]
    path = (c.FOLDER if tag == "base" else tr.FOLDER)/(name+".json.gz")
    ref, _ = p.read(path)
    data, values = capture(model, rows, loss)
    assert ref["losses"] == values
    t1 = perf_counter()
    rot = model.gpt_neox.layers[-1].attention.rotary_ndims
    assert rot == model.gpt_neox.layers[-2].attention.rotary_ndims == 16
    blocks, stats = zip(*(grams(x, d, rot) for x, d in data), strict=True)
    for x, _ in data:
        for i, token in enumerate(inp):
            assert torch.equal(x[i, 0], x[inp.index(token), 0])
    grams_all = np.stack(blocks)
    tests = {}
    if tag == "base" and key.endswith("0"):
        intact, _ = p.read(TARGET/f"{name}-intact.json.gz")
        for j, k in enumerate((4, 5)):
            a = grams_all[j, :, 0].sum(0)
            b = pieces(intact)[k, 1]
            scale = np.diag(b)
            err = float((abs(a-b)/np.sqrt(scale[:, None]*scale[None, :])).max())
            tests[k] = err
            assert err < 1e-11
    raw = dict(model=tag, key=key, loss=loss, code=code, stats=stats, tests=tests,
               initial_groups=[inp.index(v) for v in inp], rotary=rot,
               reference=sha256(path.read_bytes()).hexdigest(), depth=ft.DEPTH, types=TYPES,
               grams=grams_all[..., *np.triu_indices(68)].tolist(), read_capture=t1-t,
               gram_check=perf_counter()-t1)
    blob = gzip.compress(tr.wire(raw), compresslevel=5, mtime=0)
    tmp = dest.with_suffix(".part")
    with tmp.open("wb") as f:
        f.write(blob)
    tmp.rename(dest)
    c.log(name=dest.name, sha256=sha256(blob).hexdigest(), elapsed=perf_counter()-t,
          peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, errors=tests)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag", choices=["base", *tp.MODELS])
    ap.add_argument("start", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=56)
    a = ap.parse_args()
    DEST.mkdir(exist_ok=True)
    code = tr.provenance(("keys.py", "paths.py", "evaluate.py", "attention.py"))
    if a.tag == "base":
        model = ft.checkpoint()
        todo = [task for task in p.tasks() if not task[0].endswith("1")]
    else:
        model = tr.load(a.tag)
        todo = [(k, "response") for k in tp.keys()]
    import transformers.models.gpt_neox.modeling_gpt_neox as impl
    assert sha256(Path(impl.__file__).read_bytes()).hexdigest() == MODULE_DIGEST
    c.log(setup=perf_counter()-START, code=code)
    for key, loss in todo[a.start:a.end]:
        one(model, key, loss, a.tag, code)


if __name__ == "__main__":
    assert __debug__
    main()
