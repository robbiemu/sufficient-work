"""Run with assertions, one CPU thread and synthetic data only. See review.md."""
from collections import Counter
from copy import deepcopy
from math import fsum, isclose
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from types import SimpleNamespace
from unittest.mock import patch
import json
import os
import sys

import torch
from torch import nn

import night_chunks as chunks
import night_data as data
import night_direction as direct
import night_extra
import night_guard
import night_panel as panel
import selection

A = Path(sys.argv[1]).resolve(strict=True)
D = 4
VOCAB = 17
LENGTH = 5


# Tiny causal residual network with the names and parameter layout Capture expects.
# This exercises the real capture code. The nonlinear map is synthetic.
class Qwen2RMSNorm(nn.Module):
    def __init__(self):
        super().__init__()
        self.variance_epsilon = 1e-5
        self.weight = nn.Parameter(torch.ones(D))

    def forward(self, x):
        return x * torch.rsqrt(x.square().mean(-1, keepdim=True) + self.variance_epsilon) * self.weight


class Layer(nn.Module):
    def __init__(self):
        super().__init__()
        self.a = Qwen2RMSNorm()
        self.b = Qwen2RMSNorm()
        self.self_attn = att = nn.Module()
        att.q_proj = nn.Linear(D, D)
        att.k_proj = nn.Linear(D, 2)
        att.v_proj = nn.Linear(D, 2)
        att.o_proj = nn.Linear(D, D, bias=False)
        self.mlp = m = nn.Module()
        m.gate_proj = nn.Linear(D, 7, bias=False)
        m.up_proj = nn.Linear(D, 7, bias=False)
        m.down_proj = nn.Linear(7, D, bias=False)
        m.act_fn = nn.SiLU()

    def forward(self, x):
        att, m = self.self_attn, self.mlp
        z = self.a(x)
        v = torch.cat([att.k_proj(z), att.v_proj(z)], -1).cumsum(1)
        x = x + 0.12 * att.o_proj(torch.tanh(att.q_proj(z) + v))
        u = self.b(x)
        return x + 0.10 * m.down_proj(m.act_fn(m.gate_proj(u)) * m.up_proj(u))


class Body(nn.Module):
    def __init__(self):
        super().__init__()
        self.embed_tokens = nn.Embedding(VOCAB, D)
        self.layers = nn.ModuleList(Layer() for _ in range(24))
        self.norm = Qwen2RMSNorm()

    def forward(self, inputs_embeds, use_cache):
        assert not use_cache
        x = inputs_embeds
        for layer in self.layers:
            x = layer(x)
        return SimpleNamespace(last_hidden_state=self.norm(x))


class Tiny(nn.Module):
    def __init__(self):
        super().__init__()
        self.model = Body()
        self.eval().requires_grad_(False)

    def get_input_embeddings(self):
        return self.model.embed_tokens

    def get_output_embeddings(self):
        return lambda h: nn.functional.linear(h, self.model.embed_tokens.weight)


def fixtures():
    rows = []
    for i in range(65):
        ids = torch.randint(1, VOCAB, (1 + (3 * i) % LENGTH,)).tolist()
        rows.append((ids, 1 + (i % 4), len(ids), [i]))
    # True duplicates, both within and across physical batches.
    rows[4] = rows[5] = rows[7] = rows[3]
    return rows


def dense(g, full):
    h = g.emb.readout if full else g
    wr = h.residual.double().unsqueeze(-1) * h.h.double().unsqueeze(1)
    if not full:
        return wr.flatten(1)
    wr.scatter_add_(1, g.emb.ids.unsqueeze(-1).expand_as(g.emb.dx), g.emb.dx.double())
    pieces = [wr.flatten(1), g.small.double()]
    for b in g.blocks:
        for a, z in [(b.q,b.dq),(b.o,b.do),(b.u,b.du),(b.v,b.dv)]:
            pieces.append((z.double().transpose(1,2) @ a.double()).flatten(1))
    return torch.cat(pieces, dim=1)


def check_dense(trial, saved):
    kwargs = dict(atol=1e-10, rtol=1e-11)
    for key in ("head","full"):
        x = torch.cat(saved[key == "full"])
        assert x.shape[0] == 65
        norm2 = x.square().sum(1)
        dots = x @ x[0]
        target = torch.stack((norm2, dots, dots / (norm2 * norm2[0]).sqrt()), dim=1)
        assert isclose(norm2[0].item(), trial[key]["query"]["norm2"], rel_tol=1e-11)
        observed = torch.tensor(trial[key]["rows"], dtype=torch.float64)
        torch.testing.assert_close(observed, target[1:], **kwargs)
        ranking = trial[key]["order"]
        # Only exactly tied scores use the index tiebreaker. Slot-dependent
        # arithmetic can make physically identical inputs score differently.
        assert ranking == sorted(range(64), key=lambda i: (-observed[i,2].item(),i))
    dw = x[1:]
    means = torch.stack([dw.mean(0)] +
                        [dw[trial[k]["order"][:16]].mean(0) for k in ("head","full")])
    torch.testing.assert_close(torch.tensor(trial["direction"]["gram"],dtype=torch.float64),
                               means @ means.T, **kwargs)


def assert_matching(ref, resumed, rows):
    trial, h, f = resumed
    baseline, h0, f0 = ref
    assert h == h0 and f == f0
    for k, values in (("head",h),("full",f)):
        a, b = baseline[k], trial[k]
        assert a["query"]["norm2"] == b["query"]["norm2"]
        assert a["rows"] == b["rows"] and a["order"] == b["order"]
        assert selection.scores(b) == values
    for key in ("gram","parts","centered","raw","stored_bytes","fingerprints"):
        assert trial["direction"][key] == baseline["direction"][key], key
    assert trial["direction"]["stored_bytes"] == 64*LENGTH*24*4*(5*D + D + 4)
    assert trial["direction"]["fingerprints"] == 768
    draws = dict(order=list(reversed(range(64))), pairs=[(i,63-i) for i in range(16)])
    labels = [x[1] for x in rows]
    def gates(a, v, w):
        return panel.metrics(v,w,labels,draws,a["direction"]["centered"]), night_extra.checks(v,w,draws)
    assert gates(*ref) == gates(*resumed)


def expect_stop(call):
    try:
        call()
    except SystemExit as stop:
        assert stop.code == 75
    else:
        raise AssertionError("simulated stop did not fire")


def expect_reject(call):
    try:
        call()
    except AssertionError:
        return
    raise AssertionError("accepted broken input")


def check_costs(trial, elapsed, n_old):
    r = dict(**trial, wall_s=elapsed, encode_s=0., verdict_s=0.)
    # As in a saved receipt, journal entries are in sorted JSON order.
    r = json.loads(json.dumps(r,sort_keys=True,allow_nan=False))
    parts = r["chunks"]["parts"]
    assert len(parts) == 59 and sum(p["earlier"] for p in parts.values()) == n_old
    current = fsum(p["current_s"] for p in parts.values())
    prior = fsum(p["seconds"] for p in parts.values() if p["earlier"])
    totals = selection.time_record(r)
    assert elapsed >= current and totals["chunk_journal"] == current
    assert totals["prior_saved"] == prior and totals["combined"] == elapsed + prior
    assert totals["combined"] >= fsum(p["seconds"] for p in parts.values())
    for what in ("source","carried","unknown","duration","overlap","hash","wall"):
        bad = deepcopy(r)
        j = bad["chunks"]
        if what == "source":
            j["source"] = "0"*64
        if what == "carried":
            j["carried_s"] += 1
        if what == "unknown":
            j["parts"]["x"] = j["parts"].pop("base")
        if what == "duration":
            j["parts"]["base"]["current_s"] = -1.
        if what == "overlap":
            bad["checkpoint"] = dict(resumed=True)
        if what == "hash":
            j["parts"]["base"]["digest"] = "ABCD"
        if what == "wall":
            bad["wall_s"] = 0.
        expect_reject(lambda: selection.time_record(bad))
    return r


def check_journal(book, rows, first):
    assert book.root.stat().st_mode & 0o077 == 0
    key = book.key
    assert chunks.Journal(rows[::-1], first).key != key
    assert chunks.Journal(rows, "full" if first=="head" else "head").key != key
    with patch.object(chunks, "DRIVER", "0"*64):
        assert chunks.Journal(rows, first).key != key
    with patch.object(panel, "source", return_value={**panel.source(),"changed": "test"}):
        assert chunks.Journal(rows, first).key != key

    def reject(name):
        def forbid(_):
            raise RuntimeError("unexpected reconstruction")
        expect_reject(lambda: chunks.Journal(rows,first).piece(name,forbid))
    for name,file in [("head-query","query.npz"),("full-query","query.npz"),
                      ("full-02","others.npz"),("full-02","factors"),("gram-01","index")]:
        ptr = json.loads((book.root/name).read_bytes())
        path = book.root / ptr["area"] / file
        original = path.read_bytes()
        corrupt = bytearray(original)
        corrupt[len(original)//2] ^= 1
        path.write_bytes(corrupt)
        reject(name)
        path.write_bytes(original)
    # Point at a different, intact part with its own valid digest.
    p = book.root/"head-00"
    original = p.read_bytes()
    p.write_bytes((book.root/"head-01").read_bytes())
    reject("head-00")
    p.write_bytes(original)


def run(where, first):
    torch.manual_seed(2043)
    model, rows = Tiny(), fixtures()
    saved = {False:[],True:[]}
    evaluate = panel.evaluate
    def capture(m,x,full):
        g,t = evaluate(m,x,full)
        saved[full].append(dense(g,full))
        return g,t
    with patch.object(panel,"evaluate",capture):
        ref = panel.measure(model,rows,first)
    check_dense(ref[0],saved)
    assert set(ref[0]["head"]["order"][:16]) != set(ref[0]["full"]["order"][:16])

    # First try a complete invocation. Exercise the same JSON and NPZ path.
    def measure():
        return chunks.measure(model,rows,first)
    def timed(n_old):
        t0 = perf_counter()
        result = measure()
        elapsed = perf_counter() - t0
        assert_matching(ref,result,rows)
        return check_costs(result[0],elapsed,n_old)
    one = timed(0)
    chunks.complete(where / ("fresh-"+first+".json"),one)
    assert not any(chunks.FOLDER.iterdir())

    # Stop after finishing one batch but immediately before its marker.
    # Stop again after publishing a new marker, then between layer steps.
    book = chunks.Journal(rows,first)
    link = os.link
    def stop_link(name,after):
        def interrupt(src,dst):
            if Path(dst).name == name:
                if after:
                    link(src,dst)
                raise SystemExit(75)
            link(src,dst)
        with patch.object(os,"link",interrupt):
            expect_stop(measure)
        assert (book.root/name).exists() == after
    calls, layers = Counter(), Counter()
    def count_eval(m,x,full):
        calls[full,tuple(r[3][0] for r in x)] += 1
        return evaluate(m,x,full)
    layer = direct.Tape.layer
    def count_layer(tape,i,mod):
        layers[i] += 1
        return layer(tape,i,mod)
    with (patch.object(panel,"evaluate",count_eval),
          patch.object(direct.Tape,"layer",count_layer)):
        stop_link("full-03",False)
        assert any(p.is_dir() and (p/"ready").exists() and
                   json.loads((p/"index").read_bytes())["name"]=="full-03"
                   for p in book.root.iterdir())
        stop_link("gram-02",True)
        check_journal(book,rows,first)
        tick = 0
        def stop_after_38():
            nonlocal tick
            if tick == 38:
                raise SystemExit(75)
            tick += 1
        with patch.object(chunks,"poll",stop_after_38):
            expect_stop(measure)
        receipt = timed(38)
        assert {k for k,x in receipt["chunks"]["parts"].items() if not x["earlier"]} == {
            f"gram-{i:02d}" for i in range(3,24)}
        # Mimic a write error in the middle of the final JSON. The open is
        # exclusive, but publication of the final receipt is not atomic.
        unfinished = where / ("unfinished-"+first+".json")
        def partial_write(_obj, stream, **_kw):
            stream.write("{")
            raise OSError("simulated interrupted receipt")
        with patch.object(json, "dump", partial_write):
            try:
                chunks.complete(unfinished,receipt)
            except OSError as exc:
                assert str(exc) == "simulated interrupted receipt"
            else:
                raise AssertionError("missed partial receipt")
        assert unfinished.read_text() == "{" and book.root.is_dir()
        for existing in (where / ("fresh-"+first+".json"),unfinished):
            try:
                chunks.complete(existing,receipt)
            except FileExistsError:
                assert book.root.is_dir()
            else:
                raise AssertionError("overwrote prior result")
        assert unfinished.read_text() == "{"
        assert json.loads((where / ("fresh-"+first+".json")).read_bytes()) == one
        # A fresh process would have no outstanding in-memory completion map.
        chunks.LIVE.clear()
        final = timed(59)
        assert all(final["chunks"]["parts"][k]["digest"] == v["digest"]
                   for k,v in receipt["chunks"]["parts"].items())
        chunks.complete(where / ("restored-"+first+".json"),final)
    assert not book.root.exists() and not chunks.LIVE
    assert len(calls) == 34 and sum(calls.values()) == 35
    assert calls[True,(13,14,15,16)] == 2
    assert layers == Counter(range(24))
    print(first, "first | exact rows, rankings, gates, 26 Gram terms, cosines and counts")
    print("  dense check passed | 34 distinct evaluations + 1 unpublished repeat | 24 unique layers")
    print("  4 identity changes isolated | 6 corruptions rejected | 0 / 38 / 59 reused parts charged")
    print("  7 invalid ledgers rejected per run | partial receipt blocks retry | separate output and cleanup passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with TemporaryDirectory() as d:
        root = Path(d).resolve()
        for name in panel.SOURCE:
            src = next(p/name for p in (A/"t",A/"checks") if (p/name).is_file())
            (root/name).write_bytes(src.read_bytes())
        # Host telemetry is mocked only for the local synthetic CPU fixture.
        with (patch.object(night_guard,"check",return_value=None),
              patch.object(data,"PAD",0), patch.object(data,"LIMIT",LENGTH),
              patch.object(panel,"SCRIPTS",root)):
            for mode in ("head","full"):
                partial = root / mode
                partial.mkdir(mode=0o700)
                with patch.object(chunks,"FOLDER",partial):
                    run(root,mode)
