"""Screen exact-cap weighted retrieval and a common profile across a dyadic forest."""
import argparse
import gzip
import hashlib
import heapq
import json
import math
from pathlib import Path

import numpy as np


LEAF = 8
SIGNED_METHOD = "row/signed/0-1-2-3-7"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as source:
        return json.load(source)


def decode(words):
    return (words.astype("<u4") << 16).view("<f4").astype("<f8")


def index(rows):
    keys = ("prompt", "layer", "group", "position")
    out = {tuple(row[key] for key in keys): row for row in rows}
    assert len(out) == len(rows)
    return out


def dyadic_roots(n):
    roots = []
    left = 0
    while left < n:
        m = 1 << (n - left).bit_length() - 1
        assert m >= LEAF and left % m == 0
        roots.append((m, left // m))
        left += m
    return roots


def constraints(weights):
    n = weights.shape[1]
    levels = {}
    for e in range(LEAF.bit_length() - 1, n.bit_length()):
        width = 1 << e
        end = n // width * width
        blocks = weights[:, :end].reshape(len(weights), -1, width)
        levels[width] = (blocks / blocks.sum(axis=2, keepdims=True)).max(axis=0)
    return levels


def apply_operator(profile, levels):
    y = profile.copy()
    for width, a in levels.items():
        end = a.size
        total = profile[:end].reshape(-1, width).sum(axis=1, keepdims=True)
        np.maximum(y[:end], (a * total).ravel(), out=y[:end])
    return y


def envelopes(roots, ratios):
    floors = [ratios[j*m:(j+1)*m].min() for m, j in roots]
    return [float(max(floors)), float(ratios.max())]


def fit(weights, roots, levels, steps):
    # Local-optimal distributions at the roots give the deterministic start.
    start = np.empty(weights.shape[1])
    for m, j in roots:
        x = levels[m][j]
        start[j*m:(j+1)*m] = x / x.sum()
    rates = start.copy()
    for _ in range(steps):
        out = apply_operator(rates, levels)
        rates = (out + rates) * 0.5
        for m, j in roots:
            block = rates[j*m:(j+1)*m]
            block /= block.sum()
    return start, rates


def replay_profile(weights, window_best, tau, marks, sampled, signed_key_bytes, n,
                   profile, levels, roots, retain_masks=False, sum_only=False):
    pool = len(marks)
    ratios = apply_operator(profile, levels) / profile
    clocks = -np.log1p(-marks) / profile
    demand = np.max(weights / tau[:, None], axis=0)
    raw_ratio = weights / profile
    pivot_caps, triggered = {}, {}
    for width in levels:
        end = pool // width * width
        rates = profile[:end].reshape(-1, width)
        maximum = rates.sum(axis=1) if sum_only else rates.max(axis=1)
        quot = raw_ratio[:, :end].reshape(len(weights), -1, width).max(axis=2)
        # Maximum with the dense max only guards an ulp in this offline screen.
        exact_max = weights[:, :end].reshape(len(weights), -1, width).max(axis=2)
        pivot_caps[width] = np.maximum(quot * maximum, exact_max)
        gamma = (demand[:end] / profile[:end]).reshape(-1, width).max(axis=1)
        product = gamma * maximum
        cut = np.full(product.shape, np.inf)
        active = product < 1
        cut[active] = -np.log1p(-product[active]) / maximum[active]
        triggered[width] = clocks[:end].reshape(-1, width).min(axis=1) <= cut
    # The query knows the direction and may use scale-free unnormalized caps
    # for the pivot. Dividing each head by its dense pivot merely preserves the
    # comparison order in this offline ledger.
    pivot_split = {m: np.zeros(len(mask), dtype=bool) for m, mask in triggered.items()}
    best = window_best.copy()
    for head in range(len(weights)):
        heap = [(-pivot_caps[m][head, j], m, j) for m, j in roots]
        heapq.heapify(heap)
        while heap and -heap[0][0] > best[head]:
            _, m, j = heapq.heappop(heap)
            pivot_split[m][j] = True
            if m == LEAF:
                best = np.maximum(best, weights[:, j*m:(j+1)*m].max(axis=1))
            else:
                child = m // 2
                for k in (2*j, 2*j + 1):
                    heapq.heappush(heap, (-pivot_caps[child][head, k], child, k))
    assert np.all(best == 1)
    split = {m: triggered[m] | pivot_split[m] for m in triggered}
    for m, mask in triggered.items():
        if m > LEAF:
            child = triggered[m // 2][:2 * len(mask)].reshape(-1, 2)
            assert np.all(~child.any(axis=1) | mask)
    header_count = len(roots) + 2 * sum(mask.sum() for m, mask in split.items() if m > LEAF)
    opened = np.repeat(split[LEAF], LEAF)
    leaf_ratio = (demand / profile).reshape(-1, LEAF).max(axis=1)
    proposed = np.repeat(leaf_ratio, LEAF) * profile >= marks
    assert np.all(~sampled | proposed)
    assert np.all(~proposed | np.repeat(triggered[LEAF], LEAF))
    forced = np.repeat(pivot_split[LEAF], LEAF)
    raw = proposed | forced
    tail = n - pool
    selective_bytes = 256 * (int(raw.sum()) + tail)
    whole_bytes = 256 * (int(opened.sum()) + tail)
    assert np.all(~raw | opened)
    result = dict(kappa=envelopes(roots, ratios), headers=int(header_count),
                sample_leaf_rows=int(np.repeat(triggered[LEAF], LEAF).sum()),
                opened_leaf_rows=int(opened.sum()), proposed=int(proposed.sum()),
                pivot_rows=int(forced.sum()), charged_pool_keys=int(raw.sum()),
                selective_key_bytes=selective_bytes, whole_key_bytes=whole_bytes,
                selective_margin_per_pool=(signed_key_bytes - selective_bytes) / pool,
                whole_margin_per_pool=(signed_key_bytes - whole_bytes) / pool,
                selective_margin_per_header=(signed_key_bytes - selective_bytes) / header_count)
    if retain_masks:
        headers = {m: np.zeros(len(x), dtype=bool) for m, x in split.items()}
        for m, j in roots:
            headers[m][j] = True
        for m, mask in split.items():
            if m > LEAF:
                headers[m // 2][:2*len(mask)] |= np.repeat(mask, 2)
        assert sum(mask.sum() for mask in headers.values()) == header_count
        return result, raw, opened, headers
    return result


def go(repo, captures, limit, steps, sum_only=False):
    path = repo / "artifacts"
    manifest_file = path / "rekv-engineering/panel/pins/manifest.json"
    stops_file = path / "kv-bridge/stops_first_entry.json.gz"
    signed_file = path / "kv-key-discovery/signed-panel.json.gz"
    manifest = read_json(manifest_file)
    stops, signed = read_json(stops_file), read_json(signed_file)
    assert sha(manifest_file) == stops["manifest_sha256"] == signed["sha256"]["manifest"]
    stops, signed = index(stops["rows"]), index(signed["rows"])
    assert stops.keys() == signed.keys() and len(stops) == 256
    outputs = []
    for prompt_id, prompt in enumerate(manifest["prompts"]):
        if limit and prompt_id >= limit:
            break
        for name, expected in prompt["layer_file_sha256"].items():
            source = captures / prompt["id"] / name
            assert sha(source) == expected
            layer = int(Path(name).stem.split("_")[1])
            with np.load(source) as f:
                queries, keys = decode(f["q"]), f["k"]
                assert f["query_positions"].tolist() == prompt["query_positions"]
            for group in range(2):
                k = decode(keys[:, group])
                donor = None
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    identity = prompt["id"], layer, group, pos
                    frozen = stops[identity]["methods"]["first_entry"]
                    control = signed[identity]
                    n, pool = control["n"], control["pool"]
                    assert n == pos + 1 and pool == (n - 64) // 128 * 128
                    assert frozen["levels"] == control["levels"] and not frozen["fallback"]
                    q = queries[offset, group*6:(group+1)*6]
                    logits = q @ k[:n].T / math.sqrt(k.shape[1])
                    w = np.exp(logits - logits.max(axis=1, keepdims=True))
                    lo, win = w[:, :pool], w[:, pool:].max(axis=1)
                    tau = np.exp2(-np.array(frozen["levels"]) / 4)
                    seed = np.random.SeedSequence([7, prompt_id, layer, group, pos])
                    marks = 1 - np.random.Generator(np.random.PCG64(seed)).random(pool)
                    sampled = np.any(lo >= tau[:, None] * marks, axis=0)
                    assert hashlib.sha256(sampled.tobytes()).hexdigest() == control["exact_sample_sha256"]
                    assert sampled.sum() == frozen["sampled_rows"] == control["samples"]
                    paid = control["methods"][SIGNED_METHOD]["paid_key_bytes"]
                    roots = dyadic_roots(pool)
                    levels = constraints(lo)
                    start, fitted = fit(lo, roots, levels, steps)
                    if donor is None:
                        assert offset == 0 and pos + 1 >= pool
                        donor = fitted.copy()
                    elif len(donor) < pool:
                        cold_q = queries[0, group*6:(group+1)*6]
                        late = cold_q @ k[len(donor):pool].T / math.sqrt(k.shape[1])
                        late_weights = np.exp(late - late.max(axis=1, keepdims=True))
                        late_roots = dyadic_roots(late_weights.shape[1])
                        _, appended = fit(late_weights, late_roots, constraints(late_weights), steps)
                        donor = np.r_[donor, appended]
                    assert len(donor) == pool
                    profiles = {"flat": np.ones(pool), "current_root": start,
                                "current_tree": fitted, "cold_tree": donor}
                    arms = {arm: replay_profile(lo, win, tau, marks, sampled, paid, n, rates,
                                                levels, roots, sum_only=sum_only)
                            for arm, rates in profiles.items()}
                    outputs.append(dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                                        group=group, offset=offset, position=pos, n=n, pool=pool,
                                        signed_bytes=paid, samples=int(sampled.sum()),
                                        first_level_expected=float(lo.max(axis=0).sum()), arms=arms))
            print(prompt["id"], layer, flush=True)
    assert limit or len(outputs) == len(stops)
    return dict(sha256={p.name: sha(p) for p in [manifest_file, stops_file, signed_file]},
                leaf=LEAF, steps=steps, sum_only=sum_only, numpy=np.__version__, rows=outputs)


def rank(values, p):
    return float(sorted(values)[math.ceil(p * len(values)) - 1])


def summary(rows):
    table = {}
    for wl in sorted({r["workload"] for r in rows}):
        rr = [r for r in rows if r["workload"] == wl]
        fields = {}
        for mode in rr[0]["arms"]:
            ar = [r["arms"][mode] for r in rr]
            fields[mode] = dict(kappa_p95=[rank([a["kappa"][j] for a in ar], .95) for j in range(2)],
                 headers_p95=rank([a["headers"] for a in ar], .95),
                 selective_margin_per_pool_p05=rank([a["selective_margin_per_pool"] for a in ar], .05),
                 whole_margin_per_pool_p05=rank([a["whole_margin_per_pool"] for a in ar], .05),
                 selective_margin_per_header_p05=rank([a["selective_margin_per_header"] for a in ar], .05),
                 selective_wins=sum(a["selective_margin_per_pool"] > 0 for a in ar),
                 whole_wins=sum(a["whole_margin_per_pool"] > 0 for a in ar),
                 selective_key_frac_p95=rank([a["selective_key_bytes"] / (256*r["n"]) for a,r in zip(ar,rr)], .95),
                 whole_key_frac_p95=rank([a["whole_key_bytes"] / (256*r["n"]) for a,r in zip(ar,rr)], .95))
        table[wl] = dict(n=len(rr), samples_p95=rank([r["samples"] for r in rr], .95), arms=fields)
    return table


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("repo", type=Path)
    p.add_argument("captures", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--limit", type=int)
    p.add_argument("--steps", type=int, default=40)
    p.add_argument("--sum-only", action="store_true")
    args = p.parse_args()
    result = go(args.repo, args.captures, args.limit, args.steps, args.sum_only)
    result["summary"] = summary(result["rows"])
    args.out.write_text(json.dumps(result, sort_keys=True))
    print(json.dumps(result["summary"], indent=1))
