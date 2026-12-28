"""Fresh-task and depth transfer. Reuse factor rules. No original result is changed."""
from time import perf_counter
START = perf_counter()

import argparse
from contextlib import ExitStack
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from tempfile import TemporaryFile

from night_guard import poll
import features as ft
from features import torch
import numpy as np
import collect as c
from contrasts import dense_layer, MODULE_DIGEST
import policy as p
import transfer_policy as tp
from transfer_inputs import record, ensure
import prepare

HERE = Path(__file__).parent
FOLDER = Path("receipts/transfer")


def wire(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def provenance(extra=()):
    files = ("transfer.py", "transfer_inputs.py", "transfer_policy.py", "get_extra.py",
             "transfer.json", "transfer-draws.json", "contrasts.py", "features.py", "policy.py",
             "collect.py", "prepare.py", "night_guard.py", "one_cpu.sh", *extra)
    out = {key: sha256((HERE/key).read_bytes()).hexdigest() for key in files}
    assert out["transfer-draws.json"] == "4b588ac8cec73fb28a2489f05996b7099e1df361a518efa9f1fb0d3aa985c806"
    out["transfer-inputs.json"] = sha256(Path("receipts/transfer-inputs.json").read_bytes()).hexdigest()
    return out


def priorities():
    data = json.loads((HERE/"transfer-draws.json").read_bytes())
    assert len(data) == 34
    for d in data.values():
        for name in ("kendall", "recall", "exact", "thinned"):
            assert sorted(d[name]) == list(range(64))
        assert d["coin"] in range(40)
    return data


def inputs(row, loss):
    assert loss == "response"
    y = row["text"] if "text" in row else row["response"]  # SciQ warm-up or fresh response
    x = row["prefix"]+y[:-1]
    assert 1 <= len(y) <= 12 and len(x) <= 59
    tokens = torch.tensor(x+[0]*(59-len(x)), dtype=torch.long)[None, :]
    positions = torch.arange(12)+len(row["prefix"])-1
    labels = torch.tensor(y+[-100]*(12-len(y)), dtype=torch.long)
    return tokens, positions, labels


def load(tag):
    t = perf_counter()
    poll(force=True)
    prepare.verify()
    ensure("transfer")
    from transformers import GPTNeoXForCausalLM
    import transformers.models.gpt_neox.modeling_gpt_neox as impl
    from transformers.utils import logging
    logging.disable_progress_bar()
    assert sha256(Path(impl.__file__).read_bytes()).hexdigest() == MODULE_DIGEST
    folder = "inputs/checkpoint" if tag == "70" else "inputs/larger"
    model, info = GPTNeoXForCausalLM.from_pretrained(
        folder, local_files_only=True, use_safetensors=True, dtype=torch.float32,
        attn_implementation="eager", output_loading_info=True)
    assert not any(info[k] for k in ("missing_keys", "unexpected_keys", "mismatched_keys", "error_msgs"))
    model.eval().requires_grad_(False)
    cfg = model.config
    depth = tp.MODELS[tag]
    assert cfg.num_hidden_layers == depth and cfg.num_attention_heads == (8 if tag=="70" else 12)
    assert cfg.hidden_size == 64*cfg.num_attention_heads and cfg.vocab_size == 50304
    assert cfg.use_parallel_residual and not cfg.tie_word_embeddings
    assert model.lm_head.weight is not model.gpt_neox.embed_in.weight and model.lm_head.bias is None
    # A process loads only one tag. Bind the existing collector's configuration once.
    ft.DEPTH = depth
    ft.GROUPS = p.GROUPS = tp.labels(depth)
    ft.inputs = inputs
    modules = dict(model.named_modules())
    for key, param in model.named_parameters():
        assert param.device.type == "cpu" and param.dtype == torch.float32
        name, kind = key.rsplit(".", 1)
        assert ft.block(name) in ft.GROUPS and kind in ("bias", "weight")
        assert isinstance(modules[name], (torch.nn.Linear, torch.nn.LayerNorm, torch.nn.Embedding))
    poll()
    c.log(model=tag, verify_load=perf_counter()-t, parameters=sum(v.numel() for v in model.parameters()))
    return model


def collect(model, rows):
    """Spool module by module. Only eight examples and one Gram block need to fit."""
    with ExitStack() as stack:
        files, dims, losses = {}, {}, []
        t = perf_counter()
        for j in range(0, 68, 8):
            poll()
            features, values = ft.factors(model, rows, "response", range(j, min(j+8, 68)))
            losses.extend(values.tolist())
            for name, pair in features.items():
                for k, tensor in enumerate(pair):
                    z = tensor.contiguous().numpy()
                    key = (name, k)
                    if key not in files:
                        files[key] = stack.enter_context(TemporaryFile())
                        dims[key] = z.shape[1:], z.dtype
                    assert dims[key] == (z.shape[1:], z.dtype)
                    assert files[key].write(memoryview(z).cast("B")) == z.nbytes
            del features, values, pair, tensor, z
        assert len(files) == 2*(6*ft.DEPTH+3)
        times = dict(write_factors=perf_counter()-t, bytes=sum(f.tell() for f in files.values()))

        def read(key):
            shape, dtype = dims[key]
            u = np.empty((68, *shape), dtype=dtype)
            f = files[key]
            assert f.tell() == u.nbytes
            f.seek(0)
            assert f.readinto(u) == u.nbytes
            return torch.from_numpy(u)

        t = perf_counter()
        total = {name: torch.zeros((68, 68), dtype=torch.double) for name in ft.GROUPS}
        count = 0
        modules = dict(model.named_modules())
        for name, k in files:
            if k:
                continue
            poll()
            x, d = read((name, 0)), read((name, 1))
            m = modules[name]
            count += sum(v.numel() for v in m.parameters(recurse=False))
            if name == ft.EMBED:
                gram = ft.embedding_gram(x, d)
            elif name == ft.HEAD:
                gram = ft.head_gram(x, d)
            else:
                gram = dense_layer(x, d, m)
            total[ft.block(name)] += gram
            del x, d, gram
        assert count == sum(v.numel() for v in model.parameters())
        g = torch.stack(list(total.values()))
        g = ((g+g.mT)*.5).numpy()
        assert np.isfinite(g).all()
        times["read_grams"] = perf_counter()-t
        return g, losses, times


def audit(model, rows, g, losses):
    explicit, values = ft.explicit_grams(model, rows, "response")
    ref = g[:, ft.AUDIT, :][:, :, ft.AUDIT]
    assert [losses[i] for i in ft.AUDIT] == values
    tests = c.err(ref, explicit)
    for label, idx in tp.indices(ft.DEPTH).items():
        a, b = ref[idx].sum(0), explicit[idx].sum(0)
        tests[label] = c.err(a[None], b[None])["full"]
    return dict(direct=c.pack(explicit), errors=tests, ids=ft.AUDIT, losses=values)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=tp.MODELS)
    ap.add_argument("phase", choices=["development", "final"])
    ap.add_argument("begin", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=16)
    a = ap.parse_args()
    FOLDER.mkdir(exist_ok=True)
    code = provenance()
    draws = priorities()
    c.log(imports=perf_counter()-START, code=code)
    model = load(a.model)
    todo = ["dev0"] if a.phase == "development" else tp.keys()
    for key in todo[a.begin:a.end]:
        dest = FOLDER / f"{a.model}-{key}.json.gz"
        poll(force=True)
        if dest.exists():
            z = json.loads(gzip.decompress(dest.read_bytes()))
            assert z["key"] == key and z["code"] == code and z["model"] == a.model
            continue
        start = perf_counter()
        rows = ft.panel(key) if key == "dev0" else record(key)
        t0 = perf_counter()
        g, losses, times = collect(model, rows)
        times["read_inputs"] = t0-start
        t1 = perf_counter()
        direct = audit(model, rows, g, losses) if key.endswith("0") else None
        times["audit"] = perf_counter()-t1
        decisions = {q: tp.evaluate(g, draws[key+"-"+q], q) for q in p.QUERIES}
        rec = dict(key=key, code=code, model=a.model, ids=list(range(68)), losses=losses,
                   groups=ft.GROUPS, grams=c.pack(g), requests=decisions, audit=direct, seconds=times,
                   peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        data = gzip.compress(wire(rec), compresslevel=5, mtime=0)
        tmp = dest.with_suffix(".part")
        with tmp.open("wb") as f:
            f.write(data)
        tmp.rename(dest)
        c.log(name=dest.name, sha256=sha256(data).hexdigest(), elapsed=perf_counter()-start,
              peak=rec["peak"], times=times)
        if direct:
            c.log(errors=direct["errors"])


if __name__ == "__main__":
    assert __debug__
    run()
