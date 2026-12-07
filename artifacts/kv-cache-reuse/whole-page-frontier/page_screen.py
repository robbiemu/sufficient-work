"""Screen whole key pages against staged keys on the same native attention calls."""
import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np


def partition(features, width):
    def split(rows):
        if len(rows) <= width:
            return np.sort(rows)
        direction = np.argmax(np.var(features[rows], axis=0))
        order = rows[np.argsort(features[rows, direction], kind="stable")]
        cut = ((len(rows) + width - 1) // width // 2) * width
        return np.concatenate((split(order[:cut]), split(order[cut:])))

    return split(np.arange(len(features)))


class Pages:
    def __init__(self, words, values, ids, width, layout, packed, rg):
        keys = rg.decode(words)
        if layout == "id":
            order = np.arange(len(keys))
        else:
            order = partition(keys if layout == "keys" else rg.decode(values), width)
        self.width = width
        self.order = order
        self.packet = packed.Packed(words[order], page=width)
        self.classes = [order[i:i + width] for i in range(0, len(order), width)]
        self.prices = np.array([len(page) for page in self.packet.encoded])
        self.map_cost = 0 if layout == "id" else rg.align(2 * len(order))
        page_class = np.empty(len(words), dtype=int)
        page_class[order] = np.arange(len(order)) // width
        self.page_class = page_class
        self.pages_by_row = page_class[ids]
        self.rows = np.argsort(self.pages_by_row, kind="stable")
        ordered = self.pages_by_row[self.rows]
        self.row_cuts = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1]
        first = np.arange(len(self.classes)) * width
        endpoints = [np.minimum.reduceat(keys[order], first, axis=0),
                     np.maximum.reduceat(keys[order], first, axis=0)]
        wire = np.concatenate([rg.physical.round_bf16(x.astype(np.float32)) for x in endpoints], axis=1)
        self.synopsis = packed.Packed(wire)
        low, high = np.split(rg.decode(self.synopsis.decode()), 2, axis=1)
        assert np.array_equal(low, endpoints[0]) and np.array_equal(high, endpoints[1])
        self.low, self.high = low, high
        self.packed = packed

    def decode(self, page):
        record = self.packet.encoded[page]
        mode = record[0]
        shape = len(self.classes[page]), self.packet.shape[1]
        dtype = self.packet.dtype
        if mode:
            import zlib

            payload = zlib.decompress(record[1:])
        else:
            payload = record[1:1 + shape[0] * shape[1] * dtype.itemsize]
        return self.packed.from_transform(payload, shape, dtype, max(mode - 1, 0))

    def caps(self, fn, x):
        return fn.reduceat(x[:, self.rows], self.row_cuts, axis=1)[:, self.pages_by_row]


def rotated_box(low, high, pos, physical):
    low0, low1 = np.split(low.astype(np.float32), 2, axis=1)
    high0, high1 = np.split(high.astype(np.float32), 2, axis=1)

    def native(x):
        return physical.unpack(physical.round_bf16(x))

    def lanes(l0, h0, factor0, l1, h1, factor1):
        a = native(np.where(factor0 < 0, h0, l0) * factor0)
        b = native(np.where(factor1 < 0, h1, l1) * factor1)
        c = native(np.where(factor0 < 0, l0, h0) * factor0)
        d = native(np.where(factor1 < 0, l1, h1) * factor1)
        return native(a + b), native(c + d)

    a = lanes(low0, high0, pos.cos, low1, high1, -pos.sin)
    b = lanes(low1, high1, pos.cos, low0, high0, pos.sin)
    return tuple(np.concatenate((a[i], b[i]), axis=1).astype(float) for i in (0, 1))


def paid_pages(kp, pages, pos, q, shift, masses, exact, tw, tn, norms, budget, batch):
    rg = kp.rg
    ci = rg.ci
    lo, hi = (x.copy() for x in masses)
    energy = rg.lower_product(norms[0], norms[0])
    ztail = rg.pl(tw[0])
    qtail = rg.pl(rg.lower_product(tw[0], rg.lower_product(tn[0], tn[0])))
    weight = rg.add(norms[1], max(float(norms[1].max()), float(tn[1].max())))
    spans = rg.multiply(ci.up(hi - lo), weight)
    risks = np.add.reduceat(spans[:, pages.order], np.arange(len(pages.classes)) * pages.width, axis=1)
    priority = np.max(risks / ztail[:, None], axis=0) / pages.prices
    order = np.argsort(-priority, kind="stable")
    paid = []
    pressure = kp.key_pressure(qtail, ztail, lo, hi, energy, weight)
    while np.max(pressure) > budget and len(paid) < len(order):
        chosen = order[len(paid):len(paid) + batch]
        classes = np.concatenate([pages.classes[i] for i in chosen])
        native = np.concatenate([pages.decode(i) for i in chosen])
        a, b = pos.refine(q, shift, classes, native)
        # The exact reduction can differ by an outward rounding step.
        assert np.all(a <= exact[1][:, classes]) and np.all(b >= exact[0][:, classes])
        lo[:, classes], hi[:, classes] = a, b
        paid.extend(map(int, chosen))
        pressure = kp.key_pressure(qtail, ztail, lo, hi, energy, weight)
    return (lo, hi), np.array(paid, dtype=int), pressure


def score_to_mass(kp, pair, shift, ids):
    ci = kp.ci
    lo, hi = ci.exp_bounds(ci.down(pair[0] - shift[:, None]), ci.up(pair[1] - shift[:, None]))
    return kp.sparse.mass_per_class(lo, hi, ids)


def previous_query_boxes(kp, row, off, g, m, qw, tail, pos, native, q, score, shift, norm_cap):
    rg, ci = kp.rg, kp.ci
    if off == 0:
        raise ValueError("temporal replay needs a preceding captured query")
    old = rg.decode(qw[off-1, 6*g:6*(g+1)])
    end = row["query_positions"][off-1] + 1
    old_tail = rg.decode(tail[:end-m, 0, g])
    old_shift = ci.scores(old, old_tail)[1].max(axis=1)
    old_score = ci.scores(old, native)
    old_mass = score_to_mass(kp, old_score, old_shift, pos.ids)
    previous = tuple(f(x).astype(float) for f, x in zip((rg.lower32, rg.upper32), old_mass))
    shift_diff = old_shift - shift
    ranges = (ci.down(score[0] - old_score[1]), ci.up(score[1] - old_score[0]))
    low = np.minimum.reduceat(ranges[0][:, pos.order], pos.cut[:-1], axis=1)
    high = np.maximum.reduceat(ranges[1][:, pos.order], pos.cut[:-1], axis=1)
    abs_query = np.maximum(np.abs(ci.down(q-old)), np.abs(ci.up(q-old)))
    delta_norm = ci.norm_bounds(abs_query)[1]
    gamma = ci.up(rg.multiply(delta_norm[:, None], norm_cap[None, :]) / ci.down(np.sqrt(128.)))
    results = {}
    for mode, lo, hi in (("temporal-extrema", low, high), ("temporal-norm", -gamma, gamma)):
        shift_lo = ci.down(lo + ci.down(shift_diff)[:, None])
        shift_hi = ci.up(hi + ci.up(shift_diff)[:, None])
        a, b = ci.exp_bounds(shift_lo, shift_hi)
        results[mode] = rg.lower_product(previous[0], a), rg.multiply(previous[1], b)
    return results


def run(args):
    artifact = args.repo / "artifacts/kv-cache-reuse"
    center = artifact / "centered-regions"
    sys.path[:0] = [str(artifact / "key-planes"), str(center)]
    import key_planes as kp
    import replay_joint as joint

    kp.load_modules(args.repo)
    import certificate
    rg = joint.rg = kp.rg
    joint.cert = certificate
    joint.sparse = kp.sparse
    args.initial_allowance, args.scalar, args.key_weight = .08, False, .8
    args.batch, args.adapt_batch = 24, True
    rg.ci = kp.ci
    manifest = json.loads(args.manifest.read_bytes())
    baseline = json.loads(gzip.decompress(args.baseline.read_bytes()))
    assert baseline["manifest_sha256"] == rg.sha(args.manifest)
    receipts = {h["id"]: h for h in baseline["histories"]}
    out = dict(manifest_sha256=rg.sha(args.manifest), source_sha256=rg.sha(__file__),
               baseline_sha256=rg.sha(args.baseline), group=args.group,
               budget=args.budget, batch_pages=args.page_batch, histories=[])
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        m, ids, bank, tail, qw, kw, vw, hashes = rg.load_inputs(args.repo, row, args.captures, args.stores)
        assert hashes == receipts[row["id"]]["store_sha256"]
        prior = {c["offset"]: c for c in receipts[row["id"]]["calls"]}
        g = args.group
        words, values = bank[:, 0, g], bank[:, 1, g]
        pos = kp.Positions(ids)
        norms = kp.ci.norm_bounds(rg.decode(values))
        ids_wire = kp.packed.Packed(ids[:, None])
        vp = kp.packed.Packed(values)
        kp_full = kp.packed.Packed(words)
        native = rg.decode(kw[:m, g])
        norm_cap = None
        if any(mode.startswith("temporal") for mode in args.mode):
            norm_cap = np.maximum.reduceat(kp.ci.norm_bounds(native)[1][pos.order], pos.cut[:-1])
            norm_cap = rg.upper32(norm_cap).astype(float)
        layouts = {(width, label): Pages(words, values, ids, width, label, kp.packed, rg)
                   for width in args.width for label in args.layout}
        pre_boxes = {}
        if "box" in args.mode:
            for setup, pages in layouts.items():
                bounds = rotated_box(pages.low[pages.pages_by_row], pages.high[pages.pages_by_row], pos, kp.physical)
                assert np.all(bounds[0] <= native) and np.all(native <= bounds[1])
                pre_boxes[setup] = bounds
        history = dict(id=row["id"], workload=row["workload"], store_sha256=hashes,
                       key_pages={}, calls=[])
        for (width, layout), pages in layouts.items():
            history["key_pages"][f"{layout}-{width}"] = dict(pages=len(pages.classes),
                full_payload=int(pages.prices.sum()), directory=len(pages.packet.directory),
                permutation=pages.map_cost, synopsis=pages.synopsis.bill(),
                key_sha256=pages.packet.fingerprint(), synopsis_sha256=pages.synopsis.fingerprint())
        for off in (args.offset or manifest["primary_offsets"]):
            call = prior[off]
            n = call["n"]
            q = rg.decode(qw[off, 6*g:6*(g+1)])
            tk, tv = (rg.decode(tail[:n-m, i, g]) for i in (0, 1))
            score_tail = kp.ci.scores(q, tk)
            shift = score_tail[1].max(axis=1)
            tw = rg.score_weights(q, tk, shift)
            tn = kp.ci.norm_bounds(tv)
            score = kp.ci.scores(q, native)
            exact = score_to_mass(kp, score, shift, ids)
            temporal = {} if norm_cap is None else previous_query_boxes(
                kp, row, off, g, m, qw, tail, pos, native, q, score, shift, norm_cap)
            truth, rms, ordinary = rg.truth(q, rg.decode(kw[:n, g]), rg.decode(vw[:n, g]))
            accounting = {method: call["methods"][method]["groups"][g]["components"]
                          for method in ("full", "staged")}
            control = min(call["old_full"], call["methods"]["full"]["layer_bytes"])
            total_staged = call["methods"]["staged"]["layer_bytes"]
            stage_key = sum(accounting["staged"].get(x, 0) for x in ("keys", "coarse_keys", "residual_keys"))
            stage_v = accounting["staged"]["values"]
            variants = {}
            for setup, pages in layouts.items():
                width, layout = setup
                for mode in args.mode:
                    state_read = state_write = 0
                    if mode == "box":
                        zbox = kp.ci.box_scores(q, *pre_boxes[setup])
                        masses = score_to_mass(kp, (zbox[0][0], zbox[1][1]), shift, ids)
                        synopsis = pages.synopsis.bill()
                    elif mode == "extrema":
                        pair = pages.caps(np.minimum, score[0]), pages.caps(np.maximum, score[1])
                        masses = score_to_mass(kp, pair, shift, ids)
                        synopsis = 0
                    elif mode in temporal:
                        masses = temporal[mode]
                        synopsis = rg.align(4 * len(values)) if mode == "temporal-norm" else 0
                        # Two Float32 endpoints per head and class, plus six exact previous queries and shifts.
                        state_read = state_write = 2 * rg.align(4 * 6 * len(values)) + rg.align(6 * 264)
                    else:
                        slack = float(mode)
                        masses = (rg.lower_product(exact[0], kp.ci.exp_bounds(-slack, -slack)[0]),
                                  rg.multiply(exact[1], kp.ci.exp_bounds(slack, slack)[1]))
                        synopsis = 0
                    assert np.all(masses[0] <= exact[1]) and np.all(exact[0] <= masses[1])
                    boxes, selected, pressure = paid_pages(kp, pages, pos, q, shift, masses, exact,
                        tw, tn, norms, args.budget, args.page_batch)
                    x, detail = joint.group_read(q, tk, tv, ids, vp, kp_full, ids_wire, values, norms,
                                                None, "full", args, paid_masses=boxes)
                    observed = np.linalg.norm(x - truth, axis=1) / rms
                    assert np.all(observed <= np.asarray(detail["bound"]) + 1e-13)
                    page_reads = int(pages.prices[selected].sum())
                    fee = len(pages.packet.directory) + pages.map_cost + synopsis
                    key_side = page_reads + fee
                    val = detail["components"]["values"]
                    total = total_staged - stage_key - stage_v + key_side + val + detail["components"]["fallback"]
                    closed = np.ones(len(pages.classes), dtype=bool)
                    closed[selected] = False
                    variants[f"{layout}-{width}/{mode}"] = dict(layer_bytes=total, delta=total-total_staged,
                        page_reads=page_reads, synopsis=synopsis, key_bytes=key_side, value_bytes=val,
                        fallback_bytes=detail["components"]["fallback"], pressure=pressure.tolist(),
                        closed_pages=int(closed.sum()), closed_classes=int(closed[pages.page_class].sum()),
                        closed_rows=int(closed[pages.pages_by_row].sum()),
                        closed_ordinary_mass=ordinary[:, :m][:, closed[pages.pages_by_row]].sum(axis=1).tolist(),
                        mask=rg.mask_hex(closed), max_bound=max(detail["bound"]), observed=observed.tolist(),
                        output_sha256=detail["output_sha256"])
                    if mode in temporal:
                        variants[f"{layout}-{width}/{mode}"].update(state_read=state_read, state_write=state_write,
                            delta_with_read=total + state_read - total_staged,
                            delta_with_refresh=total + state_read + state_write - total_staged)
            history["calls"].append(dict(offset=off, n=n, staged_layer_bytes=total_staged,
                                         exact_layer_bytes=control, staged_key_bytes=stage_key,
                                         staged_value_bytes=stage_v, variants=variants))
            print(row["id"], off, flush=True)
        out["histories"].append(history)
        rg.write(args.output, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "manifest", "captures", "stores", "baseline", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--width", type=int, nargs="+", default=[16])
    p.add_argument("--layout", nargs="+", choices=("id", "keys", "values"), default=["keys"])
    p.add_argument("--mode", nargs="+", default=[".05", ".15", "extrema", "box"])
    p.add_argument("--group", type=int, choices=(0, 1), default=1)
    p.add_argument("--budget", type=float, default=.005)
    p.add_argument("--page-batch", type=int, default=8)
    p.add_argument("--prompt", nargs="+")
    p.add_argument("--offset", type=int, nargs="+")
    run(p.parse_args())
