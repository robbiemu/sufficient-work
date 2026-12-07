"""Certify ordinary mass on the packed first-entry layout with shared suffix reads."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import kv_cert_intervals as cert
import replay_kv_progressive_key_mass as packed
from replay_join import li, light_need_exact, read_operands, sha, stats, write_gzip


def index_rows(document):
    return {tuple(row[name] for name in ("prompt", "layer", "group", "position")): row
            for row in document["rows"]}


class PackedIndex:
    """Read the serialized directory, prefixes, trailers, and any raw pages."""
    def __init__(self, words):
        cache = packed.Cache()
        for start in range(0, len(words), 371):
            cache.append(words[start:start + 371])
        r = packed.Reader(cache)
        assert r.n == len(words) and not len(r.tail)
        self.reader = r
        self.pages = [r.peek(page) for page in range(r.n // 128)]
        low, high, raw = [], [], []
        for word, widths in self.pages:
            a = li.decode(word)
            b = a if widths is None else li.decode(word | ((1 << widths) - 1).astype(np.uint16))
            low.append(np.minimum(a, b))
            high.append(np.maximum(a, b))
            raw.append(widths is None)
        self.low, self.high = np.concatenate(low), np.concatenate(high)
        self.raw = np.repeat(raw, 64)
        self.fixed = r.fixed + r.prefix + r.raw
        assert r.exact_bytes == self.fixed + 128 * int((~self.raw).sum())

    def read(self, ids):
        """Decode exactly these increasing two-row line IDs from the serialized bytes."""
        assert np.all(np.diff(ids) > 0)
        pages = ids // 64
        blocks = []
        for subset in np.split(ids, np.flatnonzero(np.diff(pages)) + 1):
            page = int(subset[0] // 64)
            word, widths = self.pages[page]
            pairs = subset % 64
            if widths is None:
                exact = word.reshape(64, 2, 128)[pairs].reshape(-1, 128)
            else:
                exact = self.reader.reveal(page, word, widths, pairs)
            blocks.append(exact)
        return li.decode(np.concatenate(blocks))


def sum_bounds(items):
    return cert.positive_sum_bounds(items, axis=1)


def shifted(lo, hi, pivot):
    return cert.exp_bounds(cert.down(lo - pivot[:, None]), cert.up(hi - pivot[:, None]))


class Call:
    """Memoize repeated experiments while every arm pays its own unique cold lines."""
    def __init__(self, q, tail, index):
        self.q, self.index = q, index
        lower, upper = cert.box_scores(q, index.low, index.high)
        self.lo, self.hi = lower[0], upper[1]
        self.tail_lo, self.tail_hi = cert.scores(q, tail)
        self.shift = np.maximum(self.hi.max(axis=1), self.tail_hi.max(axis=1))
        approx_lo, approx_hi = shifted(self.lo, self.hi, self.shift)
        approx_hi = np.minimum(approx_hi, 1.)
        self.pair_upper = cert.up(approx_hi[:, ::2] + approx_hi[:, 1::2])
        self.tail_mass = shifted(self.tail_lo, self.tail_hi, self.shift)[0]
        # Sorting is a heuristic based exclusively on already-read endpoints.
        estimate = np.sqrt(approx_lo) * np.sqrt(approx_hi)
        scale = estimate.sum(axis=1) + self.tail_mass.sum(axis=1)
        scale = np.maximum(scale, np.finfo(np.float64).tiny)
        importance = np.max(self.pair_upper / scale[:, None], axis=0)
        self.order = np.argsort(-importance, kind="stable")
        self.fetched = np.zeros_like(index.raw)
        self.raw_lo = np.empty_like(self.lo)
        self.raw_hi = np.empty_like(self.hi)
        self.mass_lo = np.empty_like(self.lo)
        self.ensure(np.flatnonzero(index.raw))

    def ensure(self, ids):
        new = np.unique(ids[~self.fetched[ids]])
        if not len(new):
            return
        rows = (2*new[:, None] + np.arange(2)).ravel()
        lo, hi = cert.scores(self.q, self.index.read(new))
        self.raw_lo[:, rows], self.raw_hi[:, rows] = lo, hi
        self.mass_lo[:, rows] = shifted(lo, hi, self.shift)[0]
        self.fetched[new] = True

    def sample_mask(self, u, stage):
        """Discover the pivot by opening lines in descending per-head prefix cap."""
        known = self.index.raw.copy()
        seen = np.repeat(known, 2)
        p_lo = self.tail_lo.max(1)
        p_hi = self.tail_hi.max(1)
        if seen.any():
            p_lo = np.maximum(p_lo, self.raw_lo[:, seen].max(1))
            p_hi = np.maximum(p_hi, self.raw_hi[:, seen].max(1))
        for head in range(len(self.q)):
            candidates = np.flatnonzero(self.hi[head] >= p_lo[head])
            order = np.argsort(-self.hi[head, candidates], kind="stable")
            for row in candidates[order]:
                if self.hi[head, row] < p_lo[head]:
                    break
                line = row // 2
                if not known[line]:
                    known[line] = True
                    self.ensure(np.array([line]))
                    pair = slice(2*line, 2*line+2)
                    p_lo = np.maximum(p_lo, self.raw_lo[:, pair].max(1))
                    p_hi = np.maximum(p_hi, self.raw_hi[:, pair].max(1))
        assert np.all(self.hi[:, ~np.repeat(known, 2)] < p_lo[:, None])
        pivot_lines = int((known & ~self.index.raw).sum())
        lo, hi = cert.exp_bounds(cert.down(self.lo - p_hi[:, None]),
                                 cert.up(self.hi - p_lo[:, None]))
        if stage["fallback"]:
            known[:] = True
        else:
            needed = light_need_exact(lo, np.minimum(hi, 1.), u, np.array(stage["levels"]),
                                      np.arange(len(li.GRID)))
            known |= needed.reshape(-1, 2).any(axis=1)
        self.ensure(np.flatnonzero(known))
        return known, pivot_lines

    def evidence(self, opened):
        assert np.all(opened <= self.fetched)
        visible_lo = np.concatenate((self.tail_mass, self.mass_lo[:, np.repeat(opened, 2)]), axis=1)
        d_lo, d_hi = sum_bounds(visible_lo)
        u_hi = sum_bounds(self.pair_upper[:, ~opened])[1]
        if not (~opened).any():
            bound = np.zeros(len(self.q))
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                bound = cert.up(u_hi / cert.down(d_lo + u_hi))
            bound = np.where(d_lo > 0, np.minimum(1., bound), 1.)
        return d_lo, d_hi, u_hi, bound

    def ordinary(self, initial, one_in):
        """Open large lines until the independently recomputed outward check passes."""
        opened = initial.copy()
        turns = 0
        if len(opened)*2 > 2**20:
            opened[:] = True
            self.ensure(np.flatnonzero(opened))
        while True:
            d_lo, d_hi, u_hi, bound = self.evidence(opened)
            if np.all(bound <= cert.down(1. / one_in)):
                break
            remaining = self.order[~opened[self.order]]
            assert len(remaining)
            # Bound the most mass that could fund a hypothetical stopping point
            # in this fixed order. Only an actual outward certificate can stop.
            total_hi = cert.up(d_hi + u_hi)
            ascending = self.pair_upper[:, remaining[::-1]]
            # For <= 2^20 nonnegative terms gamma_n < 2^-32. The wider
            # multiplicative margin also covers the final product's rounding.
            optimistic_u_lo = np.maximum(0., cert.down(np.cumsum(ascending, axis=1) *
                                                        (1. - 2.**-24)))
            could_omit = (cert.down(optimistic_u_lo * one_in) <= total_hi[:, None]).all(axis=0)
            count = max(1, len(remaining) - int(could_omit.sum()))
            chosen = remaining[:count]
            opened[chosen] = True
            self.ensure(chosen)
            turns += 1
        return opened, turns


def bits(mask):
    return np.packbits(mask, bitorder="little").tobytes().hex()


def describe(arm, opened, turns, seed):
    d, _, u, bound = arm.evidence(opened)
    raw = arm.index.raw
    lines = opened & ~raw
    n = arm.lo.shape[1] + arm.tail_lo.shape[1]
    return dict(opened_hex=bits(opened), lines=int(lines.sum()), seed_lines=int((seed & ~raw).sum()),
                extra_lines=int((lines & ~seed).sum()), omitted_rows=2*int((~opened).sum()),
                full_scan=bool(opened.all()), rounds=turns, U=u.tolist(), D=d.tolist(),
                cap=bound.tolist(), paid_key_bytes=arm.index.fixed + arm.tail_lo.shape[1]*256 +
                    int(lines.sum())*128,
                retained_value_bytes=(n - 2 * int((~opened).sum()))*256)


def query(q, words, index, n, m, u, stage, previous):
    call = Call(q, li.decode(words[m:n]), index)
    sampled, pivots = call.sample_mask(u, stage)
    initial = describe(call, sampled, 0, sampled)
    assert initial["paid_key_bytes"] == previous["paid_key_bytes"]
    assert initial["lines"] == previous["opened_suffix_lines"]
    complete = index.reader.exact_bytes + (n-m)*256
    assert complete == previous["complete_packed_key_scan_bytes"]
    assert index.reader.fixed == previous["directory_bytes"]
    assert index.reader.prefix == previous["prefix_bytes"]
    assert index.reader.raw == previous["raw_page_bytes"]
    assert (n-m)*256 == previous["exact_tail_bytes"]
    info = dict(
        mass_shift=call.shift.tolist(), directory_bytes=index.reader.fixed,
        prefix_bytes=index.reader.prefix, raw_page_bytes=index.reader.raw,
        tail_bytes=(n-m)*256, packed_bytes=complete, dense_bytes=n*256,
        pivot_lines=pivots, sample=initial, arms={})
    masks = [(sampled, initial)]
    for one_in in (40, 20):
        pure, pure_turns = call.ordinary(index.raw, one_in)
        joint, joint_turns = call.ordinary(sampled, one_in)
        independent = pure | sampled
        assert np.all(joint <= independent)
        pure_row = describe(call, pure, pure_turns, index.raw)
        joint_row = describe(call, joint, joint_turns, sampled)
        union_row = describe(call, independent, 0, sampled)
        info["arms"][str(one_in)] = dict(pure=pure_row, joint=joint_row,
            independent_union=union_row,
            shared_lines=int((pure & sampled & ~index.raw).sum()),
            saved_vs_independent_union=int((independent & ~joint).sum()))
        masks.extend(((pure, pure_row), (joint, joint_row), (independent, union_row)))

    # Only this post-decision diagnostic uses the dense operands or nominal exp.
    logits = q @ li.decode(words[:n]).T / np.sqrt(128.)
    w = np.exp(logits - logits.max(axis=1)[:, None])
    prob = w / w.sum(axis=1)[:, None]
    samples = (w[:, :m] >= li.GRID[np.array(stage["levels"]), None] * u).any(axis=0)
    assert int(samples.sum()) == stage["sampled_rows"] or stage["fallback"]
    for opened, row in masks:
        omitted = np.repeat(~opened, 2)
        truth = prob[:, :m][:, omitted].sum(axis=1)
        assert np.all(truth <= row["cap"])
        row["true_missed"] = truth.tolist()
        row["sampled_value_rows_outside_retained"] = int((samples & omitted).sum())
    return info


def replay(args):
    panel = json.loads(args.manifest.read_bytes())
    stops = index_rows(json.loads(args.stops.read_bytes()))
    with gzip.open(args.paid, "rt") as source:
        old = index_rows(json.load(source))
    for pi, p in enumerate(panel["prompts"]):
        if args.prompt and p["id"] not in args.prompt:
            continue
        for file, digest in p["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[1])
            if args.layer is not None and layer not in args.layer:
                continue
            qq, kk, _ = read_operands(args.captures, p, file, digest)
            for group in range(2):
                compiled = None
                for offset in panel["primary_offsets"]:
                    if args.offset is not None and offset not in args.offset:
                        continue
                    pos = p["query_positions"][offset]
                    n, m = pos+1, (pos+1-64)//128*128
                    identity = (p["id"], layer, group, pos)
                    stage = stops[identity]["methods"]["first_entry"]
                    assert (n,m) == (stops[identity]["n"],stops[identity]["pool"])
                    if compiled is None or compiled.reader.n != m:
                        compiled = PackedIndex(kk[:m, group])
                    q = li.decode(qq[offset, 6*group:6*group+6])
                    seed = [7, pi, layer, group, pos]
                    u = 1. - np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed))).random(m)
                    info = query(q, kk[:,group], compiled, n, m, u, stage,
                                 old[identity]["methods"]["first_entry_light_only"])
                    yield dict(prompt=p["id"], workload=p["workload"], layer=layer, group=group,
                               position=pos, offset=offset, n=n, pool=m, **info)
            print(p["id"],layer,flush=True)


def summarize(rows):
    summary = {}
    for workload in sorted({r["workload"] for r in rows}):
        panel = [r for r in rows if r["workload"] == workload]
        out = dict(calls=len(panel), sample_cert=stats(max(r["sample"]["cap"]) for r in panel),
                   sample_truth=stats(max(r["sample"]["true_missed"]) for r in panel),
                   sample_dense=stats(r["sample"]["paid_key_bytes"]/r["dense_bytes"] for r in panel),
                   full_packed_dense=stats(r["packed_bytes"]/r["dense_bytes"] for r in panel))
        for denom in ("40","20"):
            item = dict(initial_pass=sum(max(r["sample"]["cap"]) <= 1/int(denom) for r in panel),
                        initial_true_pass=sum(max(r["sample"]["true_missed"]) <= 1/int(denom) for r in panel),
                        saved_vs_independent=stats(r["arms"][denom]["saved_vs_independent_union"] for r in panel),
                        shared_lines=stats(r["arms"][denom]["shared_lines"] for r in panel))
            for method in ("pure", "joint", "independent_union"):
                arm=lambda r: r["arms"][denom][method]
                item[method]=dict(
                    key_bytes=stats(arm(r)["paid_key_bytes"] for r in panel),
                    dense_ratio=stats(arm(r)["paid_key_bytes"]/r["dense_bytes"] for r in panel),
                    packed_ratio=stats(arm(r)["paid_key_bytes"]/r["packed_bytes"] for r in panel),
                    omit=stats(arm(r)["omitted_rows"]/r["n"] for r in panel),
                    max_head_bound=stats(max(arm(r)["cap"]) for r in panel),
                    max_head_true=stats(max(arm(r)["true_missed"]) for r in panel),
                    extra_lines=stats(arm(r)["extra_lines"] for r in panel),
                    rounds=stats(arm(r)["rounds"] for r in panel),
                    full_scans=sum(arm(r)["full_scan"] for r in panel))
            out[denom]=item
        summary[workload]=out
    return summary


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "stops", "paid", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--prompt",nargs="+")
    ap.add_argument("--offset",nargs="+",type=int)
    ap.add_argument("--layer",nargs="+",type=int)
    args=ap.parse_args()
    rows=list(replay(args))
    write_gzip(args.output, dict(sha256=dict(source=sha(Path(__file__)), manifest=sha(args.manifest),
        paid=sha(args.paid),stops=sha(args.stops),reader=sha(Path(packed.__file__)),
        interval=sha(Path(cert.__file__)),dictionary=sha(packed.DICTFILE)),
        numpy=np.__version__,summary=summarize(rows),rows=rows))

if __name__=="__main__":
    main()
