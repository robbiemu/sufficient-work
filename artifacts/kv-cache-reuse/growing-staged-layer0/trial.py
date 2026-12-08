"""Replay the staged + centered policy across chronological native layer-0 seals."""
import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from screen import chronological, input_case, key_formats, setup


class PackedValues:
    def __init__(self, packets):
        self.packets = packets

    def bill(self):
        return sum(p.bill() for p in self.packets)

    def decode(self):
        return np.concatenate([p.decode() for p in self.packets])


def staged_frontier(planes, layouts, positions, absolute, box, q, shift, lo, hi, tw, tail_norm, norms, budget):
    """Same pressure, charge and 8-line policy, with one page map per immutable extent."""
    rg, ci = planes.rg, planes.ci
    lo, hi = lo.copy(), hi.copy()
    energy = rg.lower_product(norms[0], norms[0])
    ztail = rg.pl(tw[0])
    qtail = rg.pl(rg.lower_product(tw[0], rg.lower_product(tail_norm[0], tail_norm[0])))
    vcap = max(float(norms[1].max()), float(tail_norm[1].max()))
    weight = rg.add(norms[1], vcap)
    with np.errstate(over="ignore"):
        risks = rg.multiply(ci.up(hi - lo), weight)
    base_class = 0
    entries, scores = [], []
    for layout, coarse in layouts:
        count = len(coarse)
        part = risks[:, base_class:base_class+count]
        padding = -count % layout.page_classes
        part = np.pad(part, ((0, 0), (0, padding))).reshape(6, layout.pages, layout.page_classes)
        with np.errstate(over="ignore"):
            scores.extend(np.max(part.sum(axis=2) / ztail[:, None], axis=0).tolist())
        entries.extend((layout, coarse, base_class, p) for p in range(layout.pages))
        base_class += count
    order = np.argsort(-np.asarray(scores), kind="stable")
    pressure = planes.key_pressure(qtail, ztail, lo, hi, energy, weight)
    billed = opened = 0
    for start in range(0, len(order), 8):
        if np.max(pressure) <= budget:
            break
        classes, pre = [], []
        for p in np.sort(order[start:start+8]):
            layout, coarse, shift_cls, page = entries[p]
            local_ids, words = layout.open_page(coarse, page)
            classes.extend(local_ids + shift_cls)
            pre.extend(words)
            billed += layout.page_price(page)
            opened += 1
        classes = np.asarray(classes)
        rows = positions.rows(classes)
        local = np.repeat(np.arange(len(classes)), np.diff(positions.cut)[classes])
        keys = rg.decode(rg.physical.rotate(np.asarray(pre)[local, None, :], absolute[rows])[:, 0])
        lo[:, classes], hi[:, classes] = planes.sparse.mass_per_class(
            *rg.score_weights(q, keys, shift), local)
        pressure = planes.key_pressure(qtail, ztail, lo, hi, energy, weight)
    return lo, hi, billed, opened, len(entries), pressure.tolist()


def centered(planes, joint, cert, q, lo, hi, tw, tail_v, norm, tail_norm, words,
             dense_k, dense_v, fallback_bill, force=False):
    rg, ci = planes.rg, planes.ci
    known = np.zeros(len(words), dtype=bool)
    paid = np.empty(words.shape, dtype="f8")

    def purchase(selected):
        paid[selected] = rg.decode(words[selected])
        known[selected] = True

    extra = 0
    used_fallback = False
    try:
        scale = cert.scale_below(lo, norm[0], tw[0], tail_norm[0])
        if np.any((scale <= 0) | ~np.isfinite(scale)):
            raise ArithmeticError("unusable lower RMS")
        purchase(joint.initial_mask(lo, scale, norm[1], .08))
        while True:
            report = cert.certify(lo, hi, *tw, known, paid[known], tail_v, norm, tail_norm)
            if np.all(np.isfinite(report.bound) & (report.bound <= ci.down(.05))):
                if force:
                    raise ArithmeticError("test-triggered exact retry")
                x, bound = report.output, report.bound
                break
            if not np.all(np.isfinite(report.bound)):
                raise ArithmeticError("unresolved directed gate")
            order, _, improvement = joint.routes(lo, hi, known, norm[1], report, None, 1., False)
            selected = order[:24]
            if not len(selected):
                raise ArithmeticError("exhausted values")
            need = np.maximum(0.0, report.bound - .05)
            expected = np.cumsum(improvement[:, selected], axis=1)
            sufficient = np.flatnonzero(np.all(expected >= 1.1 * need[:, None], axis=0))
            if len(sufficient):
                selected = selected[:int(sufficient[0])+1]
            purchase(selected)
    except ArithmeticError:
        x, bound, integer = rg.dense_retry(q, dense_k, dense_v)
        used_fallback = True
        extra = fallback_bill * (1 + int(integer))
    total = 256 * int(known.sum())
    return x, dict(v_bytes=total, fallback_bytes=extra, fallback=used_fallback, bound=bound.tolist())


def evaluate(q, dense_k, dense_v, x, detail, rg):
    target, rms, _ = rg.truth(q, dense_k, dense_v)
    err = np.divide(np.linalg.norm(x - target, axis=1), rms)
    bound = np.asarray(detail["bound"])
    assert np.all(np.isfinite(bound) & (bound <= .05))
    assert np.all(err <= bound + 1.e-13)
    detail.update(observed=err.tolist(), output_sha256=rg.digest(x.astype("<f8")))


class Epoch:
    def __init__(self, words, planes, rank):
        self.count = len(words)
        rg, ci = planes.rg, planes.ci
        self.values = [planes.packed.Packed(words[:, 1, g]) for g in (0, 1)]
        self.norm = [np.asarray(ci.norm_bounds(rg.decode(words[:, 1, g]))) for g in (0, 1)]
        self.norm_bytes = 4 * rg.align(8 * self.count)
        self.exact = []
        for g in (0, 1):
            prices, layout = key_formats(words[:, 0, g], planes, rank)
            prices["complete_protected"] = layout.coarse_bytes + len(layout.residual)
            self.exact.append({"format": min(prices, key=prices.get), "bytes": min(prices.values())})
            if g == 1:
                self.stage = layout, layout.decode_coarse()
        self.write = dict(source_read=self.count * 1024, norms=self.norm_bytes,
                          exact_key_bank=sum(cost["bytes"] for cost in self.exact),
                          staged_key_bank=self.exact[0]["bytes"]+self.stage[0].coarse_bytes+len(self.stage[0].residual),
                          descriptor=128, packed_values=sum(packet.bill() for packet in self.values))


def run(args):
    planes, gf = setup(args.repo)
    import replay_joint as joint
    import certificate as cert
    joint.rg, joint.cert, joint.sparse = planes.rg, cert, planes.sparse
    rg, ci = planes.rg, planes.ci
    published_path = args.repo / "artifacts/kv-cache-reuse/growing-layer0/evidence.json.gz"
    receipt = json.loads(gzip.decompress(published_path.read_bytes()))["results"][args.case]
    job = input_case(args.repo, args.inputs, args.archives, args.case, gf)
    tokens, pre, post, value, schedule, prefill, queries, hashes = job
    if args.query_file is not None:
        with np.load(args.query_file, allow_pickle=False) as qf:
            assert np.array_equal(qf["positions"], np.arange(prefill, len(tokens)))
            queries = dict(zip(qf["positions"], qf["q"]))
    assert len(queries) == receipt["decode_calls"], (args.case, len(queries))
    slots = args.slots
    descriptors, versions = chronological(job, gf, receipt, slots)
    name = next(name for name, size in gf.TABLES.items() if size == slots)
    if args.fixed_prefix:
        assert not args.rebuild
        versions = {prefill: versions[prefill]}
    rank = versions[prefill][2]
    epochs, writes, all_calls = [], [], []
    old_count = 0
    selection = set(args.offsets) if args.offsets is not None else None
    force_triggered = False
    for start, (bank, ids, current_rank) in versions.items():
        if len(bank) > old_count:
            ep = Epoch(bank[old_count:], planes, rank)
            epochs.append(ep)
            writes.append(dict(visible=start, classes=ep.count, **ep.write))
        old_count = len(bank)
        exact_positions = np.flatnonzero(ids != 65535)
        spill_positions = np.flatnonzero(ids == 65535)
        good = ids[exact_positions]
        positions = planes.Positions(good)
        if len(spill_positions):
            # Positions.refine would rotate at compact indices. Bounds receive
            # true factors, and staged_frontier rotates at original positions.
            exp = np.arange(0, 128, 2, dtype=np.float32) / 128
            phase = exact_positions.astype("f4")[:, None] * (np.float32(1) / np.float32(rg.physical.THETA) ** exp)
            positions.cos = rg.physical.unpack(rg.physical.round_bf16(np.cos(phase)))
            positions.sin = rg.physical.unpack(rg.physical.round_bf16(np.sin(phase)))
        captured_post = rg.physical.rotate(bank[good, 0], exact_positions)
        np.testing.assert_array_equal(captured_post, post[exact_positions])
        np.testing.assert_array_equal(bank[good, 1], value[exact_positions])
        norms = [np.concatenate([e.norm[g] for e in epochs], axis=1) for g in (0, 1)]
        packed_values = [PackedValues([e.values[g] for e in epochs]) for g in (0, 1)]
        stage = [e.stage for e in epochs]
        stage_extra_publish = 0
        if args.rebuild and start != prefill and len(bank) > sum(w["classes"] for w in writes if w["visible"] < start):
            ly = planes.SplitKeys(bank[:, 0, 1], 4, current_rank, 24)
            previous_prefix = [w for w in writes if w["visible"] == start][0]
            increment = stage[-1][0].coarse_bytes + len(stage[-1][0].residual)
            stage_extra_publish = 256*len(bank) + ly.coarse_bytes + len(ly.residual) + 128 - increment
            previous_prefix["extra_group1_eager_traffic"] = stage_extra_publish
        if args.rebuild:
            full = planes.SplitKeys(bank[:, 0, 1], 4, current_rank, 24)
            stage = [(full, full.decode_coarse())]
        coarse = np.concatenate([c for _, c in stage])
        assert all(np.array_equal(stage[0][0].mask, ly.mask) for ly, _ in stage)
        box = positions.bounds(coarse, stage[0][0].mask)
        k1 = rg.decode(captured_post[:, 1])
        assert np.all((box[0] <= k1) & (k1 <= box[1]))
        stop = next((n for n in versions if n > start), len(tokens)+1)
        for n in range(max(prefill+1, start), stop):
            offset = n - prefill - 1
            if selection is not None and offset not in selection:
                continue
            pool = len(ids)
            raw = np.r_[spill_positions, np.arange(pool, n)]
            common = (len(epochs)+1)*128 + 2*pool + len(raw)*1024
            call = dict(offset=offset, position=n-1, n=n, pool=pool, spill=len(spill_positions),
                        classes=len(bank), common=common, exact_kv=min(receipt["calls"][offset]["exact_bytes"].values()),
                        groups=[])
            for g in (0, 1):
                q = rg.decode(queries[n-1][g*6:(g+1)*6])
                tail_k, tail_v = rg.decode(post[raw, g]), rg.decode(value[raw, g])
                dense_k, dense_v = rg.decode(post[:n, g]), rg.decode(value[:n, g])
                shift = ci.scores(q, tail_k)[1].max(axis=1)
                tw = rg.score_weights(q, tail_k, shift)
                tail_norm = ci.norm_bounds(tail_v)
                kw = rg.decode(captured_post[:, g])
                exact_position = rg.score_weights(q, kw, shift)
                exact_box = planes.sparse.mass_per_class(*exact_position, good)
                norm, words = norms[g], bank[:, 1, g]
                fallback_bill = 128 + 2*pool + 512*(len(bank)+len(raw))
                x, detail = centered(planes, joint, cert, q, *exact_box, tw, tail_v, norm, tail_norm, words,
                                     dense_k, dense_v, fallback_bill)
                evaluate(q, dense_k, dense_v, x, detail, rg)
                exact_keys = sum(e.exact[g]["bytes"] for e in epochs)
                group = dict(centered=dict(detail, key_bytes=exact_keys))
                try:
                    x, legacy = planes.sparse.output(q, tw, tail_v, *exact_box, norm, words, packed_values[g], False)
                except ArithmeticError:
                    legacy = None
                if legacy is not None:
                    evaluate(q, dense_k, dense_v, x, legacy, rg)
                    group["legacy"] = dict(legacy, key_bytes=exact_keys, v_bytes=legacy["read_value_bytes"], fallback_bytes=0)
                if g == 1:
                    lo, hi = positions.weights(q, box, shift)
                    assert np.all(lo <= exact_position[1]) and np.all(exact_position[0] <= hi)
                    lo, hi = planes.sparse.mass_per_class(lo, hi, good)
                    lo, hi, residual, opened, pages, pressure = staged_frontier(
                        planes, stage, positions, exact_positions, box, q, shift, lo, hi, tw, tail_norm, norm, args.pressure)
                    assert np.all(lo <= exact_box[1]) and np.all(exact_box[0] <= hi)
                    coarse_bytes = sum(ly.coarse_bytes for ly, _ in stage)
                    x, staged = centered(planes, joint, cert, q, lo, hi, tw, tail_v, norm, tail_norm, words,
                                         dense_k, dense_v, fallback_bill)
                    evaluate(q, dense_k, dense_v, x, staged, rg)
                    group["staged"] = dict(staged, key_bytes=coarse_bytes+residual, coarse=coarse_bytes,
                                           residual=residual, pages=pages, opened=opened, pressure=pressure)
                    if args.force_retry == offset:
                        x, retried = centered(planes, joint, cert, q, lo, hi, tw, tail_v, norm, tail_norm, words,
                                              dense_k, dense_v, fallback_bill, force=True)
                        evaluate(q, dense_k, dense_v, x, retried, rg)
                        assert retried["fallback"] and retried["fallback_bytes"] >= fallback_bill
                        assert retried["v_bytes"] == staged["v_bytes"]
                        call["forced_retry"] = dict(retried, increased_read_bytes=retried["fallback_bytes"])
                        force_triggered = True
                call["groups"].append(group)
            options = {"exact_centered": ("centered", "centered"), "exact_legacy": ("legacy", "legacy"),
                       "staged_centered": ("centered", "staged")}
            for route, choices in options.items():
                groups = [g.get(choice) for g, choice in zip(call["groups"], choices)]
                if all(item is not None for item in groups):
                    call[route] = common + sum(item[key] for item in groups
                                              for key in ("key_bytes", "v_bytes", "fallback_bytes"))
                    call[route] += sum(e.norm_bytes for e in epochs)
            call["best_complete_keys"] = min(call[key] for key in ("exact_centered", "exact_legacy") if key in call)
            all_calls.append(call)
            if len(all_calls) % 10 == 0:
                print(args.case, args.slots, len(all_calls), "observed queries audited", flush=True)
    if args.force_retry is not None:
        assert force_triggered
    raw_writer = sum(receipt["totals"][name]["total_writer"].values())
    if args.fixed_prefix:
        raw_writer = sum(receipt["totals"][name]["prefill_writer"].values()) + (1024+128)*len(queries)
    common_publish = sum(w[key] for w in writes for key in ("source_read", "norms", "descriptor", "packed_values"))
    staging_write = sum(w["staged_key_bank"] + w.get("extra_group1_eager_traffic", 0) for w in writes)
    complete_write = sum(w["exact_key_bank"] for w in writes)
    delta = [c["staged_centered"] - c["best_complete_keys"] for c in all_calls]
    lifetimes = dict(staged=raw_writer+common_publish+staging_write+sum(c["staged_centered"] for c in all_calls),
                     complete=raw_writer+common_publish+complete_write+sum(c["best_complete_keys"] for c in all_calls))
    report = dict(case=args.case, slots=args.slots, rebuilt_group1=args.rebuild, inputs_sha256=hashes,
                  receipt_sha256=gf.hash_path(published_path), fixture_q_sha256=(gf.hash_path(args.query_file)
                  if args.query_file else None), seals=descriptors, writes=writes, calls=all_calls, results=dict(
        matched_calls=len(all_calls), total_calls=receipt["decode_calls"], warm_total_delta_bytes=sum(delta),
        p95_delta_bytes=sorted(delta)[(95*len(delta)-1)//100], wins=sum(d < 0 for d in delta),
        warm_resident_calls=max(0, len(all_calls)-1), common_writer=raw_writer+common_publish,
        extra_stage_write_over_exact=staging_write-complete_write, lifetime_delta_bytes=lifetimes["staged"]-lifetimes["complete"],
        lifetime=lifetimes, fixed_exact_kv_lifetime=receipt["exact_totals"][receipt["best_fixed_exact"]]["lifetime_bytes"],
        max_cert=max(max(g[m]["bound"]) for c in all_calls for g in c["groups"] for m in g),
        max_observed=max(max(g[m]["observed"]) for c in all_calls for g in c["groups"] for m in g),
        unforced_fallback=sum(g[m].get("fallback", False) for c in all_calls for g in c["groups"] for m in g)))
    if args.fixed_prefix:
        report["fixed_prefix"] = True
    if args.pressure != .005:
        report["key_pressure_budget"] = args.pressure
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report["results"], sort_keys=True), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "archives", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("case")
    p.add_argument("--slots", type=int, choices=(16384, 4096), default=16384)
    p.add_argument("--offsets", type=int, nargs="+")
    p.add_argument("--query-file", type=Path)
    p.add_argument("--force-retry", type=int)
    p.add_argument("--rebuild", action="store_true")
    p.add_argument("--fixed-prefix", action="store_true")
    p.add_argument("--pressure", type=float, default=.005)
    args = p.parse_args()
    if not 0 < args.pressure < .05:
        p.error("pressure must be between zero and the 5% final gate")
    run(args)
