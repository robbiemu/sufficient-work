#!/usr/bin/env python3
"""Fixed-cutoff decisions across nearby checkpoints. Run beside replay_tc_t3.py."""
import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import platform
from statistics import median

import numpy as np
import torch

import replay_tc_t3 as base


@dataclass
class Trunk:
    factors: list
    masks: list
    feature: torch.Tensor


def trunk(model, x, margins=None):
    weights, biases = model
    factors, masks = [], []
    for weight, bias in zip(weights[:-1], biases[:-1], strict=True):
        factors.append(x.square().sum(1) + 1)
        z = torch.addmm(bias, x, weight.T)
        if margins is not None:
            margins.append(z.abs().amin(1))
        masks.append(z > 0)
        x = z.relu()
    factors.append(x.square().sum(1) + 1)
    return Trunk(factors, masks, x)


def output_state(model, t, labels):
    weights, biases = model
    logits = torch.addmm(biases[-1], t.feature, weights[-1].T)
    r = logits.softmax(1)
    target = labels[:, None]
    r.scatter_(1, target, r.gather(1, target) - 1)
    return base.Forward(t.factors, t.masks, r)


def scores(model, part):
    return base.full_squared_norms(model[0], base.forward(*model, *part))


def snapshot(model, device, dtype=torch.float32):
    return tuple(tuple(t.to(device=device, dtype=dtype) for t in block) for block in model)


def digest(tensors):
    h = sha256()
    for tensor in tensors:
        h.update(tensor.detach().cpu().contiguous().numpy().tobytes())
    return h.hexdigest()


def nbytes(tensors):
    return sum(t.numel() * t.element_size() for t in tensors)


def op_bound(w):
    # ||W||_2 <= (sum sigma_i^8)^(1/8). Pick the smaller Gram matrix.
    w = w.double()
    gram = w.T @ w if w.shape[1] < w.shape[0] else w @ w.T
    return torch.linalg.vector_norm(gram @ gram).sqrt().sqrt() * (1 + 1e-12)


@dataclass
class Cache:
    factors: list
    delta_norms: list
    margins: list
    score: torch.Tensor
    trunk_gain: torch.Tensor

    def tensors(self):
        return [*self.factors, *self.delta_norms, *self.margins, self.score, self.trunk_gain]


def build_cache(model, part, gains):
    x, labels = part
    margins = []
    t = trunk(model, x, margins)
    state = output_state(model, t, labels)
    r = state.residual
    norms = []
    score = torch.zeros_like(t.factors[0])
    for l in reversed(range(len(model[0]))):
        d2 = r.square().sum(1)
        norms.append(d2.sqrt())
        score.addcmul_(t.factors[l], d2)
        if l:
            r = (r @ model[0][l]) * t.masks[l - 1]
    # Maps a last hidden cotangent to the entire trunk parameter gradient.
    gain2 = t.factors[0]
    for l in range(1, len(t.factors) - 1):
        gain2 = t.factors[l] + gains[l].square() * gain2
    return Cache([v.sqrt() for v in t.factors], list(reversed(norms)), margins, score.sqrt(), gain2.sqrt())


@dataclass
class Drift:
    weight: list
    bias: list
    center_radius: torch.Tensor
    trunk_same: bool


def parameter_drift(anchor, model):
    # Verify the readout-only condition on the actual frozen tensors once per
    # checkpoint. No previously supplied optimizer metadata is trusted.
    dw = [w.double() - old.double() for w, old in zip(model[0], anchor[0], strict=True)]
    db = [b.double() - old.double() for b, old in zip(model[1], anchor[1], strict=True)]
    weight = [w.norm() * (1 + 1e-12) for w in dw]
    bias = [b.norm() * (1 + 1e-12) for b in db]
    same = bool(torch.stack([*weight[:-1], *bias[:-1]]).amax() == 0)
    # Ignoring a common output-logit shift preserves softmax.
    h = torch.cat((dw[-1], db[-1][:, None]), dim=1)
    radius = (h - h.mean(0)).norm(dim=1).amax() * (1 + 1e-12)
    return Drift(weight, bias, radius, same)


def intervals(c, gains, change):
    d = change
    if d.trunk_same:
        alpha = torch.expm1(2 * d.center_radius * c.factors[-1])
        r = c.delta_norms[-1]
        t = torch.minimum(alpha * r, torch.full_like(r, 2**0.5))
        dq = (gains[-1] + d.weight[-1]) * t + d.weight[-1] * r
        e = torch.hypot(c.factors[-1] * t, c.trunk_gain * dq)
        return (c.score - e).clamp_min(0).square(), (c.score + e).square(), None
    radii = [torch.zeros_like(c.score)]
    stable = torch.ones_like(c.score, dtype=torch.bool)
    for l, margin in enumerate(c.margins):
        u = (gains[l] + d.weight[l]) * radii[-1] + d.weight[l] * c.factors[l] + d.bias[l]
        stable &= margin > u + base.GUARD * c.factors[l].clamp_min(1)
        radii.append(u)
    # The softmax Jacobian has spectral norm at most 1/2.
    h = (gains[-1] + d.weight[-1]) * radii[-1] + d.weight[-1] * c.factors[-1] + d.bias[-1]
    t = torch.minimum(0.5 * h, torch.full_like(h, 2**0.5))
    lo, hi = torch.zeros_like(h), torch.zeros_like(h)
    for l in reversed(range(len(gains))):
        a, v, u = c.factors[l], c.delta_norms[l], radii[l]
        lo += ((a - u).clamp_min(1) * (v - t).clamp_min(0)).square()
        hi += ((a + u) * (v + t)).square()
        if l:
            t = (gains[l] + d.weight[l]) * t + d.weight[l] * v
    return lo, hi, stable


def apply_cut(model, part, cache, gains, change, cutoff, diagnostics=False):
    lo, hi, stable = intervals(cache, gains, change)
    guard = base.GUARD * max(1, abs(cutoff))
    yes, no = lo > cutoff + guard, hi <= cutoff - guard
    if stable is not None:
        yes &= stable
        no &= stable
    unresolved = torch.nonzero(~(yes | no), as_tuple=True)[0]
    if len(unresolved) == len(yes):
        decision = scores(model, part) > cutoff
    else:
        decision = yes.clone()
        if len(unresolved):
            subset = tuple(t.index_select(0, unresolved) for t in part)
            decision.index_copy_(0, unresolved, scores(model, subset) > cutoff)
    if diagnostics:
        return decision, lo, hi, stable, yes, no
    return decision


def continuation(model, train, steps, lr, readout):
    # These are real mean-cross-entropy updates from the stored T3 anchor.
    weights, biases = ([x.double().clone() for x in group] for group in model)
    x, labels = train[0].double(), train[1]
    for step in range(1, max(steps) + 1):
        a = [x]
        for w, b in zip(weights[:-1], biases[:-1], strict=True):
            a.append(torch.addmm(b, a[-1], w.T).relu())
        r = torch.addmm(biases[-1], a[-1], weights[-1].T).softmax(1)
        r[torch.arange(len(r)), labels] -= 1
        r /= len(r)
        for l in reversed(range(len(weights))):
            if l and not readout:
                prev = (r @ weights[l]) * (a[l] > 0)
            weights[l].addmm_(r.T, a[l], alpha=-lr)
            biases[l].sub_(lr * r.sum(0))
            if readout:
                break
            if l:
                r = prev
        if step in steps:
            yield step, tuple(tuple(t.float() for t in group) for group in (weights, biases))


def fixtures(args):
    if args.suite != "wide":
        if not args.digits or sha256(args.digits.read_bytes()).hexdigest() != base.DIGITS_SHA256:
            raise ValueError("supply the pinned digits.csv.gz via --digits")
        data = np.loadtxt(args.digits, delimiter=",")
        for seed in args.seeds:
            train, val, pool = np.split(np.random.default_rng(seed).permutation(len(data)), (900, 1200))
            x = data[:, :-1] / 16
            x -= x[train].mean(0)
            labels = data[:, -1].astype("int64")
            anchor = base.fit_digits(x[train], labels[train], seed)
            yield f"digits_{seed}", anchor, [base.data_tensors(x[ix], labels[ix]) for ix in (train, val, pool)], 0.2
    if args.suite != "digits":
        rng = np.random.default_rng(619)
        width = args.width
        layers = (width,) * 4 + (10,)
        weights = [rng.normal(size=(b, a)) * np.sqrt((1 if b == 10 else 2) / a)
                   for a, b in zip(layers[:-1], layers[1:], strict=True)]
        biases = [rng.normal(scale=0.15, size=b) for b in layers[1:]]
        def draw(n):
            x = np.exp(rng.normal(scale=0.45, size=(n, 1))) * rng.normal(size=(n, width))
            return base.data_tensors(x, rng.integers(10, size=n))
        yield f"synthetic_{width}", base.model_tensors(weights, biases), [draw(n) for n in (128, 384, 1024)], 0.02


def stats(samples):
    return {"median_ms": median(samples), "samples_ms": samples}


def wall(fn, device, repeats):
    _, first = base.measure(fn, device)
    values = [base.measure(fn, device)[1] for _ in range(repeats)]
    return first, stats(values)


def timed(ops, truths, device, args):
    samples = {key: [] for key in ops}
    keys = list(ops)
    for i in range(args.warmup + args.repeats):
        order = keys[i % len(keys):] + keys[:i % len(keys)]
        if i % 2:
            order.reverse()
        for key in order:
            decisions, elapsed = base.measure(ops[key], device)
            base.audit_decisions(decisions, truths)
            if i >= args.warmup:
                samples[key].append(elapsed)
    return {key: stats(samples[key]) for key in keys}


def gate_control(device):
    # First neuron moves from -1/8 to +1/8, crossing a ReLU; strict cutoff
    # lies between old/new scores. An unguarded stale mask is incorrect.
    old = base.model_tensors(([[1.]], [[1.], [-1.]]), ([-1.125], [0., 0.]))
    new = base.model_tensors(([[1.]], [[1.], [-1.]]), ([-0.875], [0., 0.]))
    x, y = base.data_tensors([[1.]], [1])
    old, new = snapshot(old, device), snapshot(new, device)
    part = x.to(device), y.to(device)
    gains = [op_bound(w) for w in old[0]]
    c = build_cache(old, part, gains)
    res = apply_cut(new, part, c, gains, parameter_drift(old, new), 1, True)
    assert not bool(res[3].item()) and not bool((res[4] | res[5]).item()) and bool(res[0].item())
    return {"old_squared": c.score.square().item(), "current_squared": scores(new, part).item(),
            "cutoff": 1.0, "certified": False, "fallback_accepted": True}


def run(name, anchor_cpu, datasets, lr, args, device):
    train, val, pool = datasets
    anchor = snapshot(anchor_cpu, device)
    ref_anchor = snapshot(anchor_cpu, 'cpu', torch.float64)
    v = scores(ref_anchor, (val[0].double(), val[1])).numpy()
    qs = (0.1, 0.5, 0.9)
    cutoffs = [float(np.float32(np.quantile(v, q))) for q in qs]
    parts = base.batch_data(tuple(t.to(device) for t in pool), args.batch)
    host = base.batch_data(pool, args.batch)
    def build():
        gains = [op_bound(w) for w in anchor[0]]
        return gains, [build_cache(anchor, part, gains) for part in parts]
    (gains, caches), first_cache = base.measure(build, device)
    _, cache_cost = wall(build, device, args.repeats)
    def prep_features():
        return [trunk(anchor, x) for x, _ in parts]
    preps, first_features = base.measure(prep_features, device)
    _, feature_cost = wall(prep_features, device, args.repeats)
    _, anchor_cost = wall(lambda: [scores(anchor, part) for part in parts], device, args.repeats)
    cache_bytes = sum(nbytes(c.tensors()) for c in caches) + nbytes(gains)
    feat_bytes = sum(nbytes([*p.factors, *p.masks, p.feature]) for p in preps)
    param_bytes = nbytes([*anchor[0], *anchor[1]])
    def reference(model):
        m = snapshot(model, 'cpu', torch.float64)
        states = [base.forward(*m, x.double(), y) for x, y in host]
        return [(base.full_squared_norms(m[0], s), s.masks) for s in states]
    anchor_reference = reference(anchor_cpu)
    scenarios = []
    for readout in (True, False):
        for step, current_cpu in continuation(anchor_cpu, train, args.steps, lr, readout):
            current = snapshot(current_cpu, device)
            current_ref = reference(current_cpu)
            change, first_refresh = base.measure(lambda: parameter_drift(anchor, current), device)
            _, refresh_cost = wall(lambda: parameter_drift(anchor, current), device, args.repeats)
            flips = [torch.stack([(a != b).any(1) for a, b in zip(old[1], new[1], strict=True)]).any(0)
                     for old, new in zip(anchor_reference, current_ref, strict=True)]
            cross_precision = []
            for (x, y), (_, mask64) in zip(parts, current_ref, strict=True):
                mask32 = base.forward(*current, x, y).masks
                cross_precision.append(torch.stack([(a.cpu() != b).any(1)
                                       for a, b in zip(mask32, mask64, strict=True)]).any(0))
            cases = []
            for q, cutoff in zip(qs, cutoffs, strict=True):
                truths = [s > cutoff for s, _ in current_ref]
                diag = [apply_cut(current, p, c, gains, change, cutoff, True)
                        for p, c in zip(parts, caches, strict=True)]
                base.audit_decisions([entry[0] for entry in diag], truths)
                certs, yes_count, stable_count, violation, missed_flip = 0, 0, 0, 0., 0
                for entry, (s, _), flipped in zip(diag, current_ref, flips, strict=True):
                    _, lo, hi, stable, yes, no = entry
                    stable = torch.ones_like(yes) if stable is None else stable
                    stable_count += int(stable.sum())
                    certs += int((yes | no).sum())
                    yes_count += int(yes.sum())
                    missed_flip += int((stable.cpu() & flipped).sum())
                    if bool(stable.any()):
                        ids = stable.cpu()
                        violation = max(violation, base.relative_excursion(lo.cpu().double()[ids], hi.cpu().double()[ids], s[ids]))
                if missed_flip or violation > base.GUARD:
                    raise ArithmeticError(f"gate/interval audit failed {missed_flip} {violation}")
                ops = {
                    "full": lambda: [scores(current, p) > cutoff for p in parts],
                    "reuse": lambda: [apply_cut(current, p, c, gains, change, cutoff)
                                      for p, c in zip(parts, caches, strict=True)]}
                if readout:
                    ops["feature_cached_full"] = lambda: [
                        base.full_squared_norms(current[0], output_state(current, t, y)) > cutoff
                        for t, (_, y) in zip(preps, parts, strict=True)]
                times = timed(ops, truths, device, args)
                n = len(pool[0])
                full_macs = n * (sum(w.numel() for w in current[0]) + sum(w.numel() for w in current[0][1:]))
                cases.append(dict(quantile=q, cutoff=cutoff, certified_yes=yes_count,
                                  certified_no=certs-yes_count, exact_fallback=n-certs, gate_stable=stable_count,
                                  unexpected_actual_flips_in_certified_gate_set=missed_flip,
                                  max_relative_interval_excursion=violation, decisions_sha256=digest(truths),
                                  current_accepted=sum(int(t.sum()) for t in truths),
                                  stale_decision_errors=sum(int(((s > cutoff) != t).sum())
                                                            for (s, _), t in zip(anchor_reference, truths, strict=True)),
                                  full_inference_macs=full_macs, reuse_inference_macs=(full_macs//n)*(n-certs),
                                  times=times))
            scenarios.append(dict(update="readout" if readout else "all", steps=step,
                                  current_sha256=digest([*current_cpu[0], *current_cpu[1]]),
                                  first_refresh_ms=first_refresh, refresh=refresh_cost,
                                  actual_gate_flip_rows=sum(int(t.sum()) for t in flips),
                                  current_fp32_fp64_gate_disagreement_rows=sum(int(t.sum()) for t in cross_precision),
                                  cases=cases))
            print(f"{name} {'readout' if readout else 'all'} +{step}: "
                  f"fallback {[c['exact_fallback'] for c in cases]}", flush=True)
    return dict(name=name, pool_rows=len(pool[0]), pool_sha256=digest(pool), anchor_sha256=digest([*anchor_cpu[0], *anchor_cpu[1]]),
                lr=lr, cache_build=cache_cost, first_cache_build_ms=first_cache, cache_bytes=cache_bytes,
                anchor_snapshot_bytes=param_bytes, feature_cache_bytes=feat_bytes, feature_cache_build=feature_cost,
                first_feature_cache_build_ms=first_features, anchor_full=anchor_cost, scenarios=scenarios)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=Path)
    p.add_argument("--device", choices=("cpu","cuda"), default="cpu")
    p.add_argument("--suite", choices=("all","digits","wide"), default="all")
    p.add_argument("--seeds", type=int, nargs="+", default=[19,37,83])
    p.add_argument("--steps", type=int, nargs="+", default=[1,4,16])
    p.add_argument("--batch", type=int, default=512)
    p.add_argument("--width", type=int, default=384)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--warmup", type=int, default=2)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    if min(a.batch, a.width, a.threads, a.repeats, *a.steps) < 1 or a.warmup < 0:
        p.error("sizes, steps and repeats must be positive and warmup nonnegative")
    torch.set_num_threads(a.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    dev = torch.device(a.device)
    with torch.inference_mode():
        report = dict(schema=1, platform=platform.platform(), torch=torch.__version__, numpy=np.__version__,
                      device=str(dev), cuda_name=torch.cuda.get_device_name(dev) if dev.type == "cuda" else None,
                      digits_sha256=base.DIGITS_SHA256 if a.suite != "wide" else None,
                      args={k: str(v) if isinstance(v, Path) else v for k,v in vars(a).items()},
                      gate_control=gate_control(dev), fixtures=[run(*f,a,dev) for f in fixtures(a)])
    a.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
