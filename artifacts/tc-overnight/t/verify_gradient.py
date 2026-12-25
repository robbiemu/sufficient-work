"""Compare against explicit gradients, including the tied weight. Development only."""
import argparse
import gc
from pathlib import Path
import resource
import time

import torch

from night_data import prepare, load_model, encode, describe, tensors, digest, dump
from night_guard import poll
from night_score import evaluate, scores


def norm2(p):
    # A large embedding need never be widened all at once.
    return sum(x.double().square().sum().item() for x in p.reshape(-1).split(1 << 20))


def explicit(model, rows, weights):
    start = time.perf_counter()
    ids, last, labels = tensors(rows)
    model.requires_grad_(True)
    # Separate the two uses of the tied weight only during differentiation.
    # Add their derivatives before squaring, tile by tile to respect the CPU cap.
    model.get_input_embeddings().weight.requires_grad_(False)
    embedded = model.get_input_embeddings()(ids).detach().requires_grad_()
    h = model.model(inputs_embeds=embedded, use_cache=False).last_hidden_state
    end = h[torch.arange(len(rows)), last]
    tiles = [w.detach().requires_grad_() for w in model.get_output_embeddings().weight.split(4096)]
    logits = torch.cat([torch.nn.functional.linear(end, w) for w in tiles], dim=1)
    loss = torch.nn.functional.cross_entropy(logits, labels, reduction="none")
    vals = dict(embedding=0., vectors=0., linear=0.)
    visited = {}
    def measure(name):
        def hook(param):
            assert param.grad is not None and name not in visited
            visited[name] = param.numel()
            if name == "model.embed_tokens.weight":
                vals["embedding"] += norm2(param.grad)
            elif param.ndim == 1:
                vals["vectors"] += norm2(param.grad)
            else:
                vals["linear"] += norm2(param.grad)
            param.grad = None
        return hook
    handles = [p.register_post_accumulate_grad_hook(measure(n))
               for n, p in model.named_parameters() if p.requires_grad]
    def readout(tile):
        def hook(p):
            # Keep only the rows that will also receive an input contribution.
            g = p.grad
            pos = (ids // 4096 == tile).nonzero()
            if len(pos):
                used = torch.unique(ids[pos[:, 0], pos[:, 1]])
                keep.append((used, g[used % 4096].clone()))
                g[used % 4096] = 0
            vals["embedding"] += norm2(g)
            p.grad = None
        return hook
    keep = []
    handles += [w.register_post_accumulate_grad_hook(readout(k)) for k, w in enumerate(tiles)]
    try:
        (loss * torch.tensor(weights)).sum().backward()
    finally:
        for handle in handles:
            handle.remove()
        model.requires_grad_(False)
    assert embedded.grad is not None
    cover = 0
    for used, g in keep:
        for idx, i in enumerate(used):
            where = ids == i
            cover += int(where.sum())
            g[idx] += embedded.grad[where].sum(0)
        vals["embedding"] += norm2(g)
    assert cover == ids.numel()
    visited["model.embed_tokens.weight"] = sum(w.numel() for w in tiles)
    assert set(visited) == set(dict(model.named_parameters()))
    return dict(values=vals, network_and_check_s=time.perf_counter()-start, params=sum(visited.values()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--subject", default="abstract_algebra")
    ap.add_argument("--short", action="store_true")
    a = ap.parse_args()
    root, data, draws, code, meta = prepare("data/panels.json", "scripts/draws.json")
    assert a.subject in draws["development"]
    rows = encode(data["panels"][a.subject][:4], code, meta["label_ids"])
    meta.update(subject=a.subject, inputs=describe(rows), driver=digest(__file__),
                scorer=digest(Path(__file__).with_name("night_score.py")))
    model = load_model(root, meta)
    def memory():
        return [x for x in Path("/proc/self/status").read_text().splitlines()
                if x.startswith(("VmPeak:", "VmRSS:", "VmSize:", "Threads:"))]
    print("loaded", memory(), flush=True)
    poll(force=True)
    b, meta["head"] = evaluate(model, rows, False)
    f, meta["full"] = evaluate(model, rows, True)
    assert torch.equal(f.emb.readout.h, b.h)
    assert torch.equal(f.emb.readout.residual, b.residual)
    started = time.perf_counter()
    q = f.one(0)
    n, d, cos = scores(f, q, q.dot(q))
    meta.update(norms=n.tolist(), dots=d.tolist(), cosines=cos.tolist(),
                component_s=time.perf_counter()-started, tied=f.emb.parts(q.emb).tolist())
    print("factored", meta["full"], meta["component_s"], cos.tolist(), memory(), flush=True)
    pieces = torch.stack([f.parts(f.one(i)) for i in range(4)])
    gram = torch.stack([pieces[:, :, :4].sum(2), pieces[:, :, 4], pieces[:, :, 5:].sum(2)])
    assert torch.allclose(gram, gram.transpose(1, 2), rtol=1e-10, atol=1e-8)
    del f, q, b
    gc.collect()
    meta.update(checks=[], gram=gram.tolist())
    if not a.short:
        for coefs in [[1, 0, 0, 0], [0, 1, 0, 0], [1, 1, 0, 0], [3, -1, -1, -1], [-1, 3, -1, -1]]:
            poll()
            g = explicit(model, rows, coefs)
            v = torch.tensor(coefs, dtype=torch.float64)
            expected = v @ gram @ v
            actual = torch.tensor(list(g["values"].values()), dtype=torch.float64)
            error = ((actual - expected).abs() / expected.clamp(min=1e-30)).tolist()
            meta["checks"].append(dict(weights=coefs, actual=g, relative_errors=error))
            print("explicit", coefs, error, flush=True)
            assert max(error) < 2e-5 and g["params"] == meta["num_params"]
    meta["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    dump(a.output, meta)
    print(a.subject, "peak KiB", meta["peak_kib"], digest(a.output))


if __name__ == "__main__":
    main()
