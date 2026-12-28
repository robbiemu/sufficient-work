"""Paired length and backward-path checks on the frozen index-zero panels.

Run in the same private working directory as collect.py. Intermediate factors
are streamed into unnamed files, never archived or retained after a panel.
"""
from time import perf_counter
START = perf_counter()

import argparse
from contextlib import contextmanager, ExitStack
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from tempfile import TemporaryFile

from night_guard import poll
import features as ft
from features import torch
import collect as c
import numpy as np
import policy as p
import prepare
from attention import compare, energy

CAP = 128
TARGET = Path("receipts/contrasts")
QKV = ("query", "key", "value")
COMPONENTS = (*QKV, "output", "inputnorm")
MODULE_DIGEST = "c7eed7832862515325355c58655d265be2dc6ac9de01adae229ea566caa57fbf"


def extended(tok, prompt, letter, cap):
    stem, options, index = prompt
    choices = [options[(j+index-letter) % 4] for j in range(4)]
    assert choices[letter] == options[index]

    def ids(s):
        return tok.encode(s, add_special_tokens=False).ids

    marks = [ids("Q:"), *(ids("\n"+l+".") for l in "ABCD")]
    cue = ids("\nAnswer:")
    content = [ids(" "+s) for s in [stem, *choices]]
    kept, removed = prepare.fit(content, cap-sum(map(len, marks))-len(cue))
    prefix = sum([a+b for a, b in zip(marks, kept, strict=True)], []) + cue
    answer = content[letter+1]
    rec = dict(prefix=prefix, letter=ids(" "+"ABCD"[letter]), text=answer[:6])
    meta = dict(n=len(prefix), truncated=removed, label=letter, answer_tokens=len(answer),
                cropped_choice_tie=len({tuple(s) for s in kept[1:]}) < 4)
    return rec, meta


def longer(key):
    from tokenizers import Tokenizer
    import pyarrow as pa
    import pyarrow.parquet as pq
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    tok = Tokenizer.from_file("inputs/checkpoint/tokenizer.json")
    old = ft.panel(key)
    prior = json.loads(Path("receipts/prepared.json").read_bytes())[key]["rows"]
    assert key.endswith("0") and len(prior) == len(old) == 68
    kind = key[:-1]
    rows, metadata = [], []
    for split, which in [("train", range(64)), ("validation", range(64, 68))]:
        poll()
        source, = Path("inputs", prepare.SOURCES[kind]).glob(split+"-*.parquet")
        data = pq.ParquetFile(source).read(use_threads=False)
        for j in which:
            poll()
            i = prior[j]["index"]
            raw, = data.slice(i, 1).to_pylist()
            prompt = prepare.extract(kind, raw)
            orig, meta = extended(tok, prompt, j % 4, 48)
            assert orig == old[j] and dict(index=i, **meta) == prior[j]
            row, info = extended(tok, prompt, j % 4, CAP)
            assert row["letter"] == old[j]["letter"] and row["text"] == old[j]["text"]
            assert info["truncated"] <= meta["truncated"]
            assert info["n"]-meta["n"] == meta["truncated"]-info["truncated"]
            rows.append(row)
            metadata.append(dict(index=i, prefix_sha256=prepare.digest(
                json.dumps(row["prefix"], separators=(",", ":"))), **info))
    wire = json.dumps(rows, sort_keys=True, separators=(",", ":"))
    return rows, dict(rows=metadata, sha256=prepare.digest(wire))


def long_inputs(row, loss):
    y = row[loss]
    x = row["prefix"]+y[:-1]
    s = 1 if loss == "letter" else 6
    assert 1 <= len(y) <= s and len(x) <= CAP-1+s
    ids = torch.tensor(x+[0]*(CAP-1+s-len(x)), dtype=torch.long)[None, :]
    positions = torch.arange(s)+(len(row["prefix"])-1)
    labels = torch.tensor(y+[-100]*(s-len(y)), dtype=torch.long)
    return ids, positions, labels


def qkv_view(t):
    assert t.shape[-1] == 1536
    return t.reshape(*t.shape[:-1], 8, 3, 64)


@contextmanager
def intervene(model, branch):
    """Install before ft.factors to record cotangents *after* the modification."""
    hooks = []
    old_input = ft.inputs
    if branch == "length":
        ft.inputs = long_inputs

    def block_flow(_, args, out):
        def gradient(d):
            values = qkv_view(d).clone()
            values[..., QKV.index(branch), :] = 0
            return values.reshape_as(d)
        out.register_hook(gradient)

    try:
        if branch in QKV:
            for layer in model.gpt_neox.layers:
                hooks.append(layer.attention.query_key_value.register_forward_hook(block_flow))
        yield
    finally:
        for h in hooks:
            h.remove()
        ft.inputs = old_input


def spooled(model, rows, loss, ids, branch, timing):
    with ExitStack() as contexts:
        files, metadata, losses = {}, {}, []
        t = perf_counter()
        with intervene(model, branch):
            for j in range(0, len(ids), 8):
                poll()
                data, values = ft.factors(model, rows, loss, ids[j:j+8])
                losses.extend(values.tolist())
                for name, pair in data.items():
                    for k, tensor in enumerate(pair):
                        a = tensor.contiguous().numpy()
                        idx = name, k
                        meta = a.dtype, a.shape[1:]
                        if idx not in files:
                            files[idx] = contexts.enter_context(TemporaryFile())
                            metadata[idx] = meta
                        assert metadata[idx] == meta
                        assert files[idx].write(memoryview(a).cast("B")) == a.nbytes
                del data, values, pair, tensor, a
        timing["factors_write"] = perf_counter()-t
        timing["bytes_spooled"] = sum(f.tell() for f in files.values())
        assert len(files) == 2*(ft.DEPTH*6+3)

        def read(key):
            f = files[key]
            dtype, shape = metadata[key]
            array = np.empty((len(ids), *shape), dtype=dtype)
            assert f.tell() == array.nbytes
            f.seek(0)
            assert f.readinto(array) == array.nbytes
            return torch.from_numpy(array)

        t = perf_counter()
        groups = {g: torch.zeros((len(ids), len(ids)), dtype=torch.double) for g in ft.GROUPS}
        pieces = {f"{i}-{k}": torch.zeros_like(groups["head"])
                  for i in range(6) for k in (*COMPONENTS, "output_bias")}
        params = 0
        modules = dict(model.named_modules())
        for name, index in files:
            if index:
                continue
            poll()
            x, d = read((name, 0)), read((name, 1))
            layer, group = modules[name], ft.block(name)
            dst = groups[group]
            params += sum(t.numel() for t in layer.parameters(recurse=False))
            if name == ft.HEAD:
                dst += ft.head_gram(x, d)
            elif name == ft.EMBED:
                dst += ft.embedding_gram(x, d)
            elif name.endswith(".query_key_value"):
                assert layer.bias is not None and group.startswith("attn")
                for k, kind in enumerate(QKV):
                    v = qkv_view(d)[..., k, :].flatten(-2)
                    if kind == branch:
                        assert not torch.count_nonzero(v)
                    part = dense_layer(x, v, layer)
                    dst += part
                    pieces[group[-1]+"-"+kind] += part
            else:
                part = dense_layer(x, d, layer)
                dst += part
                if group.startswith("attn"):
                    assert name.endswith((".dense", ".input_layernorm"))
                    kind = "output" if name.endswith(".dense") else "inputnorm"
                    pieces[group[-1]+"-"+kind] += part
                    if kind == "output" and layer.bias is not None:
                        pieces[group[-1]+"-output_bias"] += ft.dense_gram(d.double().sum(1))
            del x, d
        assert params == sum(q.numel() for q in model.parameters())
        for i in range(6):
            total = sum(pieces[f"{i}-{k}"] for k in COMPONENTS)
            assert torch.allclose(total, groups[f"attn{i}"], rtol=1e-12, atol=1e-12)
        timing["read_grams"] = perf_counter()-t

        def array(data):
            z = torch.stack(list(data.values()))
            assert torch.isfinite(z).all()
            return ((z+z.transpose(-1, -2))*.5).numpy()

        return losses, array(groups), list(pieces), array(pieces)


def dense_layer(x, d, layer):
    g = torch.zeros((len(x), len(x)), dtype=torch.double)
    if layer.bias is not None:
        g += ft.dense_gram(d.double().sum(1))
    if isinstance(layer, torch.nn.LayerNorm):
        return g + ft.dense_gram((x.double()*d.double()).sum(1))
    assert isinstance(layer, torch.nn.Linear)
    u = x.double()
    for piece in d.split(min(128, 65536//x.shape[-1]), dim=-1):
        poll()
        g += ft.dense_gram(torch.bmm(piece.double().transpose(1, 2), u))
    return g


def one(model, key, loss, branch, code, draws):
    poll(force=True)
    dest = TARGET / f"{key}-{loss}-{branch}.json.gz"
    if dest.exists():
        record = json.loads(gzip.decompress(dest.read_bytes()))
        assert record["code"] == code and record["branch"] == branch
        assert (record["key"], record["loss"]) == (key, loss)
        return
    t0 = perf_counter()
    baseline, base = p.read(c.FOLDER / f"{key}-{loss}.json.gz")
    rows, meta = longer(key) if branch == "length" else (ft.panel(key), None)
    ids = list(range(68))
    times = {"input": perf_counter()-t0}
    losses, mats, parts, h = spooled(model, rows, loss, ids, branch, times)
    checks = {}
    if branch != "length":
        assert losses == baseline["losses"]
        assert np.array_equal(mats[0], base[0])
    if branch == "intact":
        for group, a, b in zip(ft.GROUPS, mats, base, strict=True):
            scale = np.max(np.abs(b))
            checks[group] = float(np.max(np.abs(a-b))/max(scale, 1e-300))
            assert checks[group] < 1e-12
    if key == "dev0" and branch in (*QKV, "length"):
        t = perf_counter()
        with intervene(model, branch):
            explicit, values = ft.explicit_grams(model, rows, loss)
        assert values == [losses[i] for i in ft.AUDIT]
        errors = c.err(mats[:, ft.AUDIT, :][:, :, ft.AUDIT], explicit)
        assert max(v["all"] for v in errors.values()) < 1e-5
        checks["explicit"] = dict(ids=ft.AUDIT, grams=c.pack(explicit), errors=errors)
        times["explicit"] = perf_counter()-t
    summaries = {}
    for query in p.QUERIES:
        tag = f"{key}-{loss}-{query}"
        if key == "dev0":
            continue
        current = p.order(p.score(mats.sum(0), query))
        old = p.order(p.score(base.sum(0), query))
        part = compare(mats, query, draws[tag])
        summaries[query] = dict(
            full_order=current, full_change_in_intact=p.compare(current, old, base.sum(0)),
            full_change_in_new=p.compare(current, old, mats.sum(0)),
            head_change_in_intact=p.compare(part["head"]["proxy_order"],
                p.order(p.score(base[0], query)), base.sum(0)),
            head=part["head"], attention45=part["attention45"])
    out = dict(key=key, loss=loss, branch=branch, code=code, groups=ft.GROUPS, ids=ids,
               losses=losses, grams=c.pack(mats), checks=checks, input=meta, seconds=times,
               pieces=parts, component_grams=c.pack(h), requests=summaries, shares=energy(mats))
    raw = json.dumps(out, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    data = gzip.compress(raw+b"\n", compresslevel=5, mtime=0)
    tmp = dest.with_suffix(".part")
    with tmp.open("wb") as f:
        f.write(data)
    tmp.rename(dest)
    c.log(name=dest.name, sha256=sha256(data).hexdigest(), elapsed=perf_counter()-t0,
          peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, seconds=times)


def main():
    poll(force=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["development", "qkv", "length"])
    ap.add_argument("start", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=40)
    a = ap.parse_args()
    TARGET.mkdir(exist_ok=True)
    model = ft.checkpoint()
    import transformers.models.gpt_neox.modeling_gpt_neox as impl
    assert model.config.num_attention_heads == 8
    assert sha256(Path(impl.__file__).read_bytes()).hexdigest() == MODULE_DIGEST
    files = ("contrasts.py", "collect.py", "prepare.py", "features.py", "draws.json",
             "attention.py", "policy.py", "evaluate.py")
    code = {n: sha256(Path(__file__).with_name(n).read_bytes()).hexdigest() for n in files}
    assert code["draws.json"] == "e7e48c887275b1b4942a44acf6c8cabff13e7ce251a4027a7a32706c26340747"
    draws = json.loads(Path(__file__).with_name("draws.json").read_bytes())
    c.log(init=perf_counter()-START, code=code, module=MODULE_DIGEST)
    if a.phase == "development":
        jobs = [("dev0", "text", b) for b in ("intact", *QKV, "length")]
    else:
        jobs = [(k, l, b) for b in (("intact", *QKV) if a.phase == "qkv" else ("length",))
                for k, l in p.tasks(1)]
    for job in jobs[a.start:a.end]:
        one(model, *job, code, draws)


if __name__ == "__main__":
    assert __debug__
    main()
