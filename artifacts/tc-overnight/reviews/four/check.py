"""Review the final and supplementary entry points on an entirely synthetic CPU graph."""
from collections import Counter
from contextlib import ExitStack, redirect_stdout
from hashlib import sha256
from itertools import combinations
import io
import json
from math import fsum, isclose, sqrt
from pathlib import Path
import runpy
import shutil
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import warnings

import torch
from torch import nn
from torch.nn.functional import cross_entropy, linear, silu

import four_stream as stream
import night_chunks as chunks
import night_current as current
import night_data as data
import night_direction as direction
import night_exact as exact
import night_four as four
import night_keep as keep
import night_layers as layers
import night_panel as panel
import night_score as score
import selection
from negative import boundaries, caps, corruptions


class Qwen2RMSNorm(nn.Module):
    def __init__(self):
        super().__init__()
        self.variance_epsilon = 1e-5
        self.weight = nn.Parameter(torch.tensor([1.0, 0.8, 1.2]))

    def forward(self, x):
        return x * torch.rsqrt(x.square().mean(-1, keepdim=True) + self.variance_epsilon) * self.weight


class TinyBlock(nn.Module):
    def __init__(self):
        super().__init__()
        self.pre, self.post = Qwen2RMSNorm(), Qwen2RMSNorm()
        self.self_attn = a = nn.Module()
        a.q_proj, a.k_proj, a.v_proj = (nn.Linear(3, 3) for _ in range(3))
        a.o_proj = nn.Linear(3, 3, bias=False)
        self.mlp = m = nn.Module()
        m.gate_proj, m.up_proj = (nn.Linear(3, 4, bias=False) for _ in range(2))
        m.down_proj = nn.Linear(4, 3, bias=False)
        m.act_fn = silu

    def forward(self, x):
        a, m = self.self_attn, self.mlp
        z = self.pre(x)
        # Causal token mixing with repeated embedding IDs. This is a toy graph.
        v = a.q_proj(z) + (a.k_proj(z) * a.v_proj(z)).cumsum(1)
        y = x + a.o_proj(v) * 0.1
        u = self.post(y)
        return y + m.down_proj(m.act_fn(m.gate_proj(u)) * m.up_proj(u)) * 0.2


class Body(nn.Module):
    def __init__(self):
        super().__init__()
        self.embed_tokens = nn.Embedding(13, 3)
        self.layers = nn.ModuleList(TinyBlock() for _ in range(24))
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
        self.out = nn.Linear(3, 13, bias=False)
        self.out.weight = self.model.embed_tokens.weight

    def get_input_embeddings(self):
        return self.model.embed_tokens

    def get_output_embeddings(self):
        return self.out


def fixture():
    rows = []
    for i in range(68):
        a = 1 + (7 * i) % 11
        ids = [a, a, 1 + i // 11] + ([11] if i % 2 else []) + [1 + (i * 5 + i // 4) % 12]
        label = [1, 2, 2, 3][i] if i < 4 else [1, 2, 3, 4, 2, 2, 4, 3][(i-4) % 8]
        rows.append((ids, label, len(ids), [i]))
    return rows


def dense(model, rows):
    """Differentiate each cross entropy directly with all tied parameters live."""
    model.requires_grad_(True)
    params = dict(model.named_parameters())
    assert params["model.embed_tokens.weight"] is model.out.weight
    components = [[] for _ in range(26)]
    head = []
    for batch in [rows[:1]] + [rows[j:j+4] for j in range(0, 68, 4)]:
        ids = torch.tensor([r[0] + [0] * (5-len(r[0])) for r in batch])
        labels = torch.tensor([r[1] for r in batch])
        last = torch.tensor([len(r[0])-1 for r in batch])
        state = model.model(model.model.embed_tokens(ids), False).last_hidden_state
        state = state[torch.arange(len(batch)), last]
        loss = cross_entropy(model.out(state), labels, reduction="none")
        copy = model.out.weight.detach().clone().requires_grad_()
        isolated = cross_entropy(linear(state.detach(), copy), labels, reduction="none")
        for j in range(len(batch)):
            more = j+1 < len(batch)
            dh, = torch.autograd.grad(isolated[j], copy, retain_graph=more)
            head.append(dh.flatten().double())
            grads = torch.autograd.grad(loss[j], list(params.values()), retain_graph=more)
            per_group = [[] for _ in components]
            for name, g in zip(params, grads, strict=True):
                if name == "model.embed_tokens.weight":
                    ix = 0
                elif g.ndim == 1:
                    ix = 1
                else:
                    ix = 2 + int(name.split(".")[2])
                per_group[ix].append(g.flatten().double())
            for group, vals in zip(components, per_group, strict=True):
                group.append(torch.cat(vals))
    model.requires_grad_(False)
    parts = [torch.stack(group) for group in components]
    vectors = dict(head=torch.stack(head), full=torch.cat(parts, 1))
    assert vectors["full"].shape == (69, sum(x.numel() for x in params.values()))
    return parts, vectors


def rank(values):
    return sorted(range(64), key=lambda j: (-values[j], j))


errors = []


def close(a, b, atol=1e-6, rtol=1e-6):
    x, y = (torch.as_tensor(z, dtype=torch.float64) for z in (a,b))
    torch.testing.assert_close(x,y,atol=atol,rtol=rtol)
    errors.append(float(((x-y).abs()/y.abs().clamp_min(1)).max()))


def direct_cos(a, b):
    return torch.dot(a, b).item() / sqrt(float((a @ a) * (b @ b)))


def validate(rows, primary, control, independent):
    parts, vec = independent
    orders = {}
    for key, g in vec.items():
        candidates = g[5:]
        q = g[:5]
        close(primary[key]["query"]["norm2"], q[0] @ q[0])
        close([v[0] for v in primary[key]["rows"]], candidates.square().sum(1))
        close([v[1] for v in primary[key]["rows"]], candidates @ q[0])
        close(control["dots"][key], candidates @ q.T)
        for name, query in (("one",q[:1]), ("four",q[1:])):
            close(control["query_grams"][key][name], query @ query.T)
            s = [direct_cos(a, query.mean(0)) for a in candidates]
            close(control["choices"]["scores"][key][name], s, atol=1e-7,rtol=1e-7)
            orders[name+"_"+key] = rank(s)
            if name == "one":
                assert primary[key]["order"] == orders[name+"_"+key]
            else:
                averaged = [fsum(direct_cos(a, b) for b in query)/4 for a in candidates]
                assert rank(averaged) != rank(s)
    labels = [r[1] for r in rows]
    for name, n in (("one",1),("four",4)):
        counts = Counter(labels[:n])
        orders[name+"_label"] = rank([counts[x] for x in labels[4:]])
    assert orders == control["choices"]["order"]
    selected = {key:sorted(order[:16]) for key, order in orders.items()}
    selected["matched"] = [j for j,x in enumerate(labels[4:]) if x == labels[0]]
    selected["pool"] = list(range(64))
    assert len(selected["matched"]) == 8
    assert selected == control["choices"]["sets"]
    groups = ["pool", "one_head", "one_full", "one_label", "four_head", "four_full", "four_label", "matched"]
    assert control["order"] == groups
    def means(g):
        return torch.stack([g[5:][selected[key]].mean(0) for key in groups])
    all_means = means(vec["full"])
    gram = all_means @ all_means.T
    close(gram, control["gram"])
    close(gram[:3,:3], primary["direction"]["gram"])
    for j, v in enumerate(parts):
        z = means(v)
        close(z @ z.T, control["parts"][j])
        close((z @ z.T)[:3,:3], primary["direction"]["parts"][j])
    assert set(control["metrics"]) == {"one_head","one_label","four_head","four_label"}
    for name, metric in control["metrics"].items():
        ref = name.split("_")[0] + "_full"
        positions = {x:j for j,x in enumerate(orders[ref])}
        hits = len(set(selected[name]) & set(selected[ref]))
        inv = sum(positions[a] > positions[b] for a,b in combinations(orders[name],2))
        assert hits == metric["rank"]["overlap"] and inv == metric["rank"]["inversions"]
        assert metric["rank"]["tau"] == 1 - inv/1008
        u, v = (all_means[groups.index(k)] for k in (name, ref))
        c = direct_cos(u-all_means[0], v-all_means[0])
        close(c, metric["centered"], atol=1e-7,rtol=1e-7)
        close(direct_cos(u, v), metric["raw"], atol=1e-7,rtol=1e-7)
        assert metric["passed"] == dict(direction=c>=0.8, top=hits>=12, joint=c>=0.8 and hits>=12, order=inv<=504)
    assert primary["metrics"]["outcomes"] == control["metrics"]["one_head"]["passed"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path,obj):
    path.write_text(json.dumps(obj, sort_keys=True))


def profile_check(p, independent):
    parts, vec = independent
    r = vec["head"]
    a = parts[0]-r
    def correct(left, right):
        terms = [(r,r),(a,a),(a,r),(r,a)] + [(g,g) for g in parts[1:]]
        return torch.stack([(x[left]*y[right]).sum(-1) for x,y in terms],dim=-1)

    query = p["full"]["query"]
    assert query["profile_source"] == layers.DRIVER
    assert 0 <= query["observer_s"] <= query["wall"]
    assert "components" not in p["head"]["query"]
    assert all("components" not in b for b in p["head"]["samples"])
    observed = torch.tensor([query["components"]],dtype=torch.float64)
    close(observed[0], correct(0,0))
    assert observed.sum(1).item() == query["norm2"]
    assert observed[0,0].item() == p["head"]["query"]["norm2"]
    for j,b in enumerate(p["full"]["samples"]):
        assert b["profile_source"] == layers.DRIVER and 0 <= b["observer_s"] <= b["contract"]
        ix = slice(j*4,j*4+4)
        ci = slice(5+j*4,5+j*4+4)
        assert len(b["components"]) == 2
        for n,x in enumerate(b["components"]):
            close(x, correct(ci,ci if n==0 else 0))
            assert [z[0] for z in x] == [v[n] for v in p["head"]["rows"][ix]]
            reduced = torch.tensor(x,dtype=torch.float64).sum(1).tolist()
            assert reduced == [v[n] for v in p["full"]["rows"][ix]]
    print("Profile matches 129 vectors of 29 terms, including both tied cross terms. Every full reduction and head term is exact.")


def stage(area, model, rows, independent, driver):
    scripts, out, private = area/"scripts", area/"out", area/"partial"
    for p in (scripts, out, private):
        p.mkdir(mode=0o700)
    src = Path(panel.__file__).resolve().parent
    for name in set(panel.SOURCE) | set(four.ADD):
        shutil.copyfile(src/name if (src/name).exists() else src.parent/"checks"/name, scripts/name)
    tasks = ["first", "second"]
    draw = dict(audit=["stub"], final=tasks, pilots={t:dict(order=list(range(64)),
        pairs=[[i, i+17] for i in range(16)]) for t in tasks})
    save(scripts/"draws.json", draw)
    save(out/"audit-00.json", {})
    def prepare(*args):
        meta = dict(revision="synthetic", checkpoint={}, panels_sha256="synthetic",
                    label_ids=[1,2,3,4], draw_sha256=digest(scripts/"draws.json"))
        return None, dict(panels={t: rows for t in tasks}), draw, None, meta
    def calls(model, sample, full):
        events.append((full, tuple(r[-1][0] for r in sample)))
        return score.evaluate(model, sample, full)
    real_layer = direction.Tape.layer
    def record_layer(tape, i, layer):
        restored.append(i)
        return real_layer(tape, i, layer)

    with ExitStack() as ctx:
        for module in (panel, four):
            for key, value in (("SCRIPTS",scripts),("prepare",prepare),("load_model",lambda *_:model),
                               ("encode",lambda x,*_:x)):
                ctx.enter_context(patch.object(module,key,value))
        for module in (chunks, panel, four, direction, stream):
            ctx.enter_context(patch.object(module,"poll",return_value=None))
        for module in (panel, stream):
            ctx.enter_context(patch.object(module, "evaluate", calls))
        ctx.enter_context(patch.object(chunks, "FOLDER", private))
        ctx.enter_context(patch.object(direction.Tape, "layer", record_layer))
        ctx.enter_context(patch.object(keep.shutil,"disk_usage",return_value=SimpleNamespace(free=keep.CAP+1)))
        save(out/"authorization.json",dict(source=panel.source(),draw_sha256=digest(scripts/"draws.json"),
                pilots={"stub":digest(out/"audit-00.json")},accept={}))
        def invoke(i, primary, stop=None):
            argv = [driver.__file__, "final"] if primary else ["night_four.py"]
            argv += ["--first", str(i), "--output", str(out)]
            capture = io.StringIO()
            with ExitStack() as stack:
                stack.enter_context(redirect_stdout(capture))
                stack.enter_context(warnings.catch_warnings())
                stack.enter_context(patch.object(sys,"argv",argv))
                for ob, name in ((current,"query"),(chunks,"Journal"),(chunks,"complete"),
                                 (chunks,"fetch_query"),(panel,"measure"),(panel,"dump"),
                                 (panel,"query"),(chunks,"score_batch")):
                    stack.enter_context(patch.object(ob,name,getattr(ob,name)))
                typ = current.Current if primary else chunks.Journal
                orig = typ.piece
                def piece(book, name, make):
                    result = orig(book,name,make)
                    if stop == name:
                        raise SystemExit(75)
                    return result
                stack.enter_context(patch.object(typ, "piece", piece))
                try:
                    if primary:
                        runpy.run_path(driver.__file__, run_name="__main__")
                    else:
                        four.main()
                except SystemExit as exc:
                    assert stop is not None and exc.code == 75
                else:
                    assert stop is None
            return capture.getvalue()
        for i, first in enumerate(("head", "full")):
            other = "full" if first == "head" else "head"
            events, restored = [], []
            log = "".join(invoke(i, True, stop) for stop in (first+"-02", other+"-12", "gram-07", None))
            assert log.count("repeat_query ") == 2 and log.count("private_tape ") == 1
            primary_path = out/f"final-{i:02d}.json"
            p = json.loads(primary_path.read_bytes())
            assert p["first"] == first
            assert restored == list(range(24))
            assert len(events)==36
            for k in ("head", "full"):
                visits = [items for full,items in events if full==(k=="full")]
                assert visits.count((0,))==2
                assert [j for items in visits if len(items)>1 for j in items] == list(range(4,68))
                q = p[k]["query"]
                assert q["query_source"] == exact.DRIVER and len(bytes.fromhex(q["factor_sha256"]))==32
                assert q["query_check_s"] > 0
            assert p["chunks"]["current"]==current.DRIVER and p["chunks"]["source"]==chunks.DRIVER
            assert p["retention"]["kept"] and p["retention"]["source"]==keep.DRIVER
            assert p["retention"]["previous"] == (prior if i else 0)
            prior=p["retention"]["bytes"]
            assert not p["chunks"]["repeated_now"]
            assert sum(a["earlier"] for a in p["chunks"]["parts"].values())==43
            t = selection.time_record(p)
            assert t["combined"]==p["wall_s"]+t["prior_saved"] and t["prior_saved"]>0
            events, restored = [], []
            for step in ("query-4","dot-05","mean-02",None):
                invoke(i, False, step)
            c = json.loads((out/f"four-{i:02d}.json").read_bytes())
            assert c["canonical"] == digest(primary_path)
            assert events == [(True, (0,)), (True, (0,1,2,3))]
            assert restored == list(range(24))*2
            stages = c["journal"]["parts"]
            assert len(stages)==50 and sum(a["earlier"] for a in stages.values())==29
            assert isclose(fsum(a["seconds"] for a in stages.values() if a["earlier"]),
                           c["journal"]["carried_s"], rel_tol=1e-12)
            charged = c["wall_s"] + c["journal"]["carried_s"]
            costs = sum(q[k] for q in c["queries"] for k in ("eval_s","gram_s","write_s"))
            costs += sum(sum(c[k].values()) for k in ("dots_timing","means_timing"))
            costs += sum(c[k] for k in ("components_s","mask_s","select_s","verify_s",
                                        "verify_candidates_s","load_and_encode_s"))
            assert charged + 1e-6 >= costs
            assert c["digests_per_pass"] == p["direction"]["fingerprints"]==768
            assert c["candidate_factor_bytes"] == p["direction"]["stored_bytes"] < prior
            assert c["compare_primary"]["max_scaled"] < 1e-10
            validate(rows,p,c,independent)
            if driver is layers:
                profile_check(p,independent)
            if i==0:
                reference = p, c
            else:
                for k in ("head","full"):
                    assert p[k]["rows"] == reference[0][k]["rows"]
                assert p["direction"]["parts"] == reference[0]["direction"]["parts"]
                for k in ("dots","query_grams","choices","gram","metrics","parts"):
                    assert c[k] == reference[1][k]
            print(first, "first. Three primary stops, two repeated singleton calls, 43 carried pieces.")
            print("Three control stops, 29 carried pieces, two fresh calls and 48 layer recoveries.")
            print("Autograd agrees on both queries, six orders, 26 group Grams, eight directions and all decisions.")
        if driver is layers:
            corruptions(model, rows, *reference)
        return reference


def main():
    if not __debug__:
        raise RuntimeError('assertions required')
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.manual_seed(20261224)
    with TemporaryDirectory() as root, patch.object(data,"PAD",0), patch.object(data,"LIMIT",5):
        area = Path(root).resolve()
        rows = fixture()
        model = Tiny().eval().requires_grad_(False)
        independent = dense(model,rows)
        assert independent[1]["full"].shape == (69,2130)
        outputs = []
        for driver in (exact,layers):
            child = area / Path(driver.__file__).stem
            child.mkdir()
            print("Driver", Path(driver.__file__).name)
            outputs.append(stage(child,model,rows,independent,driver))
        (p,c),(q,d) = outputs
        for key in ("head","full"):
            assert p[key]["rows"] == q[key]["rows"]
            assert p[key]["query"]["factor_sha256"] == q[key]["query"]["factor_sha256"]
        assert p["direction"]["parts"]==q["direction"]["parts"] and p["metrics"]==q["metrics"]
        for k in ("dots","query_grams","choices","gram","metrics","parts"):
            assert c[k] == d[k]
        print("Profile on and off give exactly the same primary and control decisions.")
        print("Largest absolute error divided by max(1, absolute dense value)", format(max(errors),".4g"))
        caps(area / "cap")
        boundaries()


if __name__=="__main__":
    main()
