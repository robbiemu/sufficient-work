"""Grant exact page mass to measure headroom for value-center summaries."""
import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from page_screen import Pages, rotated_box, score_to_mass


class Summaries:
    def __init__(self, rg, pages, values, native_norms):
        ci = rg.ci
        self.arrays = pages
        medium = np.stack([values[classes].mean(0) for classes in pages.classes])
        bits = rg.physical.round_bf16(medium.astype(np.float32))
        self.centers = rg.decode(bits)
        diff = values - self.centers[pages.page_class]
        abs_error = np.where(diff == 0, 0., np.maximum(np.abs(ci.down(diff)), np.abs(ci.up(diff))))
        reach = ci.norm_bounds(abs_error)[1]
        first = np.arange(len(pages.classes)) * pages.width
        self.value_floor = np.minimum.reduceat(native_norms[0][pages.order], first)
        cap = np.maximum.reduceat(native_norms[1][pages.order], first)
        cap = np.maximum(cap, ci.norm_bounds(self.centers)[1])
        self.value_cap = rg.upper32(cap).astype(float)
        self.reach = rg.upper32(np.maximum.reduceat(reach[pages.order], first)).astype(float)
        self.floor = rg.lower32(self.value_floor).astype(float)
        assert np.all(self.reach[pages.page_class] >= reach)
        self.norm_bytes = 3 * rg.align(4 * len(first))
        self.center_sha256 = rg.digest(bits)

    def masses(self, rg, box):
        cuts = np.arange(len(self.arrays.classes)) * self.arrays.width
        grouped = [rg.reduce_regions(bound[:, self.arrays.order], cuts, high)
                   for high, bound in zip((False, True), box)]
        return tuple(grouped)


def test_close(rg, cert, pages, synopsis, closed, masses, pm, v, norms, tw, tn, tv, start, gate):
    keep = np.flatnonzero(~closed[pages.page_class])
    use = np.flatnonzero(closed)
    visible_values = np.concatenate((v[keep], synopsis.centers[use]), axis=0)
    paid_norms = tuple(np.r_[real[keep], group[use]]
                       for real, group in zip(norms, (synopsis.floor, synopsis.value_cap)))
    boxes = tuple(np.concatenate((individual[:, keep], regional[:, use]), axis=1)
                  for individual, regional in zip(masses, pm))
    uncertainty = rg.ps(rg.multiply(pm[1][:, use], synopsis.reach[use]))
    known = np.r_[start[keep], np.ones(len(use), dtype=bool)]
    risk = np.max(rg.multiply(boxes[0], paid_norms[1]), axis=0)
    order = np.argsort(-risk, kind="stable")
    ordered = order[~known[order]]
    rounds = 0
    while True:
        report = cert.certify(*boxes, *tw, known, visible_values[known], tv, paid_norms, tn)
        bound = rg.ci.up(report.bound + rg.ci.up(uncertainty / report.scale))
        if np.max(bound) <= gate:
            return report.output, bound, 256 * int(known[:len(keep)].sum()), rounds
        if len(ordered) == 0:
            return None, bound, None, rounds
        batch = 8 if np.max(bound) < gate + .002 else 32
        known[ordered[:batch]] = True
        ordered = ordered[batch:]
        rounds += 1


def earlier_page_bounds(kp, synopsis, row, off, g, m, qw, tail, q, native, score, shift, ids):
    rg, ci = kp.rg, kp.ci
    last_query = rg.decode(qw[off-1, 6*g:6*(g+1)])
    last_end = row["query_positions"][off-1] + 1
    last_tail = rg.decode(tail[:last_end-m, 0, g])
    anchor_shift = ci.scores(last_query, last_tail)[1].max(axis=1)
    last_score = ci.scores(last_query, native)
    exact = score_to_mass(kp, last_score, anchor_shift, ids)
    old_low, old_high = synopsis.masses(rg, exact)
    old_low = rg.lower32(old_low).astype(float)
    old_high = rg.upper32(old_high).astype(float)
    pages = synopsis.arrays
    lower = ci.down(score[0] - last_score[1])[:, pages.rows]
    upper = ci.up(score[1] - last_score[0])[:, pages.rows]
    lower = np.minimum.reduceat(lower, pages.row_cuts, axis=1)
    upper = np.maximum.reduceat(upper, pages.row_cuts, axis=1)
    change = anchor_shift - shift
    low, high = ci.exp_bounds(ci.down(lower + ci.down(change)[:, None]),
                              ci.up(upper + ci.up(change)[:, None]))
    return rg.lower_product(old_low, low), rg.multiply(old_high, high)


def run(args):
    root = args.repo / "artifacts/kv-cache-reuse"
    sys.path[:0] = [str(root / "key-planes"), str(root / "centered-regions")]
    import key_planes as kp

    kp.load_modules(args.repo)
    import certificate as cert

    rg, ci = kp.rg, kp.ci
    manifest = json.loads(args.manifest.read_bytes())
    baseline = json.loads(gzip.decompress(args.baseline.read_bytes()))
    assert baseline["manifest_sha256"] == rg.sha(args.manifest)
    receipts = {h["id"]: h for h in baseline["histories"]}
    gate = ci.down(.05)
    g = args.group
    out = dict(manifest_sha256=rg.sha(args.manifest), source_sha256=rg.sha(__file__),
               pages_sha256=rg.sha(Path(sys.modules[Pages.__module__].__file__)),
               baseline_sha256=rg.sha(args.baseline), group=g, limits=args.limit, mass_source=args.mode,
               histories=[])
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        m, ids, bank, tail, qw, kw, vw, hashes = rg.load_inputs(args.repo, row, args.captures, args.stores)
        reference = receipts[row["id"]]
        assert reference["store_sha256"] == hashes
        calls = {c["offset"]: c for c in reference["calls"]}
        words, value_words = bank[:, 0, g], bank[:, 1, g]
        v = rg.decode(value_words)
        pos = kp.Positions(ids)
        norms = ci.norm_bounds(v)
        native = rg.decode(kw[:m, g])
        layouts = {}
        history = dict(id=row["id"], workload=row["workload"], store_sha256=hashes, layouts={}, calls=[])
        for width in args.width:
            for label in args.layout:
                pages = Pages(words, value_words, ids, width, label, kp.packed, rg)
                summary = Summaries(rg, pages, v, norms)
                intervals = None
                if args.mode == "box":
                    intervals = rotated_box(pages.low[pages.pages_by_row], pages.high[pages.pages_by_row],
                                            pos, kp.physical)
                    assert np.all(intervals[0] <= native) and np.all(native <= intervals[1])
                layouts[f"{label}-{width}"] = pages, summary, intervals
                history["layouts"][f"{label}-{width}"] = dict(key_payload=int(pages.prices.sum()),
                    directory=len(pages.packet.directory), permutation=pages.map_cost,
                    exact_key_sha256=pages.packet.fingerprint(), value_norms=summary.norm_bytes,
                    center_wires_sha256=summary.center_sha256)

        for off in (args.offset or manifest["primary_offsets"]):
            call = calls[off]
            n = call["n"]
            q = rg.decode(qw[off, 6*g:6*(g+1)])
            tk, tv = (rg.decode(tail[:n-m, i, g]) for i in (0, 1))
            shift = ci.scores(q, tk)[1].max(axis=1)
            tw = rg.score_weights(q, tk, shift)
            tn = ci.norm_bounds(tv)
            score = ci.scores(q, native)
            exact = score_to_mass(kp, score, shift, ids)
            scale = cert.scale_below(exact[0], norms[0], tw[0], tn[0])
            truth, rms, ordinary = rg.truth(q, rg.decode(kw[:n, g]), rg.decode(vw[:n, g]))
            full, staged = (call["methods"][arm] for arm in ("full", "staged"))
            original = staged["groups"][g]["components"]
            replace = sum(original.get(x, 0) for x in ("keys", "coarse_keys", "residual_keys", "values"))
            mask = bytes.fromhex(full["groups"][g]["value_mask"])
            start = np.unpackbits(np.frombuffer(mask, dtype="u1"), bitorder="little")[:len(v)].astype(bool)
            variants = {}
            for label, (pages, synopsis, intervals) in layouts.items():
                if args.mode == "extrema":
                    mass = score_to_mass(kp, (pages.caps(np.minimum, score[0]),
                                              pages.caps(np.maximum, score[1])), shift, ids)
                elif args.mode == "box":
                    low, high = ci.box_scores(q, *intervals)
                    mass = score_to_mass(kp, (low[0], high[1]), shift, ids)
                else:
                    mass = exact
                if args.mode == "temporal":
                    pm = earlier_page_bounds(kp, synopsis, row, off, g, m, qw, tail,
                                             q, native, score, shift, ids)
                    true_pm = synopsis.masses(rg, exact)
                    assert np.all(pm[0] <= true_pm[0]) and np.all(pm[1] >= true_pm[1])
                else:
                    pm = synopsis.masses(rg, mass)
                risk = rg.multiply(pm[1], synopsis.reach) / scale[:, None]
                order = np.argsort(np.max(risk, axis=0) / pages.prices, kind="stable")
                acc = np.cumsum(risk[:, order], axis=1)
                for limit in args.limit:
                    advanced = np.count_nonzero(np.max(acc, axis=0) <= limit)
                    closed = np.isin(np.arange(len(order)), order[:advanced])
                    output, bound, value_cost, rounds = test_close(rg, cert, pages, synopsis, closed,
                                                                  exact, pm, v, norms, tw, tn, tv, start, gate)
                    fields = dict(closed_pages=int(closed.sum()), closed_rows=int(closed[pages.pages_by_row].sum()),
                                  bound=max(bound), value_rounds=rounds, value_bytes=value_cost)
                    if output is not None:
                        observed = np.linalg.norm(output - truth, axis=1) / rms
                        assert np.all(observed <= bound + 1e-13)
                        fee = np.sum(pages.prices[~closed]) + len(pages.packet.directory) + pages.map_cost
                        if args.mode == "box":
                            fee += pages.synopsis.bill()
                        fee += synopsis.norm_bytes + 256 * closed.sum()
                        total = int(staged["layer_bytes"] - replace + fee + value_cost)
                        fields.update(layer_bytes=total, delta=total-staged["layer_bytes"],
                                      heads=bound.tolist(), observed=observed.tolist(),
                                      unopened_ordinary_mass=ordinary[:, :m][:, closed[pages.pages_by_row]].sum(1).tolist(),
                                      output_sha256=rg.digest(output.astype("<f8")))
                    if args.mode == "temporal" and output is not None:
                        state = 2 * rg.align(4 * 6 * len(pages.classes)) + rg.align(6 * 264)
                        fields.update(state=state, delta_with_read=total + state - staged["layer_bytes"],
                                      delta_with_refresh=total + 2 * state - staged["layer_bytes"])
                    variants[f"{label}/{limit:g}"] = fields
            history["calls"].append(dict(offset=off, n=n, staged=staged["layer_bytes"], variants=variants))
            print(row["id"], off, flush=True)
        out["histories"].append(history)
        rg.write(args.output, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "manifest", "captures", "stores", "baseline", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--width", type=int, nargs="+", default=[4, 16])
    p.add_argument("--layout", nargs="+", choices=("id", "keys", "values"), default=["id", "values"])
    p.add_argument("--mode", choices=("grant", "extrema", "box", "temporal"), default="grant")
    p.add_argument("--limit", type=float, nargs="+", default=[.01, .02, .035])
    p.add_argument("--group", type=int, choices=(0, 1), default=1)
    p.add_argument("--prompt", nargs="+")
    p.add_argument("--offset", type=int, nargs="+")
    run(p.parse_args())
