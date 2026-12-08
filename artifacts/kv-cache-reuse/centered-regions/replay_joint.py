#!/usr/bin/env python3
"""Replay a joint key and value purchase policy on the pinned native layer-0 inputs."""
import argparse
import json
import os
from pathlib import Path
import sys

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


def configure(repo):
    artifact = repo / "artifacts/kv-cache-reuse"
    sys.path[:0] = [
        str(artifact / "prototype-regions"), str(artifact / "layer0"), str(repo / "scripts")
    ]
    import kv_cert_intervals as ci
    import physical
    import replay
    from replay_kv_decoder_certificates import rounded_residual

    replay.ci = ci
    replay.physical = physical
    replay.rounded_residual = rounded_residual
    return replay


class RegionalMass:
    """The original paid synopsis, followed by exact reads for selected classes."""
    def __init__(self, layout, q, shift, norm_lo):
        self.layout = layout
        self.q = q
        self.shift = shift
        self.refine = rg.Refinement(layout, layout.ksource, norm_lo, 0)
        self.layout.ksource.load()
        lo, hi = layout.regional_mass(q, shift)
        eligible = layout.single | layout.pair
        self.exact = ~eligible | ~np.isfinite(hi).all(axis=0)
        required = np.flatnonzero(self.exact)
        a, b = self.fetch_regions(required)
        lo[:, required], hi[:, required] = a, b
        self.lo, self.hi = sparse.mass_per_class(lo, hi, layout.representatives)
        self.optional = np.full(layout.classes, -1, dtype=np.int64)
        remaining = np.flatnonzero(~self.exact)
        classes = layout.representatives[remaining]
        assert len(np.unique(classes)) == len(classes)
        self.optional[classes] = remaining

    def fetch_regions(self, regions):
        if len(regions) == 0:
            empty = np.zeros((len(self.q), 0))
            return empty, empty.copy()
        keys, _, _ = self.refine.obtain(regions)
        lo, hi = rg.score_weights(self.q, keys, self.shift)
        cuts = np.r_[0, np.cumsum(self.layout.counts[regions][:-1], dtype=int)]
        return rg.reduce_regions(lo, cuts, False), rg.reduce_regions(hi, cuts, True)

    def fetch_classes(self, classes):
        regions = self.optional[classes]
        assert np.all(regions >= 0) and len(np.unique(regions)) == len(regions)
        self.lo[:, classes], self.hi[:, classes] = self.fetch_regions(regions)
        self.exact[regions] = True
        self.optional[classes] = -1

    def optional_cost(self):
        """Exact single-purchase cost at the current set of paid posting lines."""
        layout = self.layout
        classes = np.flatnonzero(self.optional >= 0)
        regions = self.optional[classes]
        first = layout.starts[regions] // (rg.LINE // 2)
        last = (layout.starts[regions] + layout.counts[regions] - 1) // (rg.LINE // 2)
        # Optional singleton and pair regions span at most two posting lines.
        charged = np.zeros((layout.pool + (rg.LINE // 2) - 1) // (rg.LINE // 2), dtype=bool)
        if self.refine.lines:
            charged[list(self.refine.lines)] = True
        cost = np.full(layout.classes, np.inf)
        cost[classes] = 256 + rg.LINE * (
            (~charged[first]).astype(int) + ((last != first) & ~charged[last]).astype(int)
        )
        return cost

    def price(self, n):
        result = self.layout.price(self.refine, n)
        del result["all_value_prototypes"]
        return result


def initial_mask(lo, scale, norm_hi, allowance):
    """Buy a common prefix using lower endpoint weights before ranking any refinements."""
    importance = rg.multiply(lo, norm_hi)
    order = np.argsort(-np.max(importance / scale[:, None], axis=0), kind="stable")
    reverse = importance[:, order[::-1]]
    rest = np.c_[np.cumsum(reverse, axis=1)[:, ::-1], np.zeros(len(lo))]
    cut = np.flatnonzero(np.all(rest <= allowance * scale[:, None], axis=0))[0]
    return order[:cut]


def routes(lo, hi, known, norm_hi, report, state, key_weight, blocked):
    """Estimate the bound reduction per added byte using only paid fields."""
    mid = cert.midpoint(lo, hi)
    width = cert.radius(lo, hi, mid)
    unseen = ~known
    estimate_known = width[:, unseen] * (norm_hi[unseen] + report.output_norm[:, None])
    improvement = np.zeros_like(lo)
    improvement[:, unseen] = np.maximum(0.0, report.unpaid_radius - estimate_known)
    # Every finite iteration can buy another value. Lexicographic stable order
    # handles ties and zero scores without a data-dependent precision exception.
    value_score = np.full(len(known), -np.inf)
    value_score[unseen] = np.max(improvement[:, unseen] / report.scale[:, None], axis=0) / 256
    key_score = np.full(len(known), -np.inf)
    potential = np.zeros_like(lo)
    if state is not None and not blocked and key_weight > 0:
        potential[:, known] = report.opened_radius
        potential[:, unseen] = np.maximum(0.0, report.unpaid_radius - mid[:, unseen] * norm_hi[unseen])
        eligible = state.optional >= 0
        cost = state.optional_cost()
        key_score[eligible] = key_weight * np.max(potential[:, eligible] / report.scale[:, None], axis=0) / cost[eligible]
    buy_key = key_score > value_score
    best = np.maximum(value_score, key_score)
    order = np.argsort(-best, kind="stable")
    improvement[:, buy_key] = potential[:, buy_key]
    return order[np.isfinite(best[order])], buy_key, improvement / report.scale[:, None]


def exact_classes(q, shift, id_packet, key_packet, n):
    orders = id_packet.decode()[:, 0]
    pre = key_packet.decode()[orders]
    keys = rg.physical.rotate(pre[:, None, :], np.arange(n))[:, 0]
    return sparse.mass_per_class(*rg.score_weights(q, rg.decode(keys), shift), orders)


def group_read(q, tail_k, tail_v, ids, vp, kp, id_packet, v_words, norm, layout, method, args, paid_masses=None):
    ci = rg.ci
    n = len(ids) + len(tail_k)
    shift = ci.scores(q, tail_k)[1].max(axis=1)
    tail_lo, tail_hi = rg.score_weights(q, tail_k, shift)
    tail_norm = ci.norm_bounds(tail_v)
    nbytes = 2 * rg.align(8 * len(v_words))
    full_bill = dict(header=128, keys=kp.bill(), ids=id_packet.bill(),
                     exact_tail=512 * len(tail_k), value_norms=nbytes)
    regional = method != "full"
    if paid_masses is not None and regional:
        raise ValueError("a fixed mass box cannot be refined through a different layout")
    state = RegionalMass(layout, q, shift, norm[0]) if regional else None
    mandatory_bytes = state.price(n) if regional else dict(full_bill)
    mandatory_lines = sorted(state.refine.lines) if regional else []
    if regional:
        lo, hi = state.lo, state.hi
    elif paid_masses is not None:
        lo, hi = paid_masses
    else:
        lo, hi = exact_classes(q, shift, id_packet, kp, len(ids))
    known = np.zeros(len(v_words), dtype=bool)
    purchased = np.empty((len(v_words), tail_v.shape[1]), dtype=np.float64)
    n_rounds = 0
    initial = 0
    failed = False
    last = None
    worst_batch = 0

    def read_values(selected):
        purchased[selected] = rg.decode(v_words[selected])
        known[selected] = True

    try:
        scale = cert.scale_below(lo, norm[0], tail_lo, tail_norm[0])
        if np.any(scale <= 0) or np.any(~np.isfinite(scale)):
            raise ArithmeticError("unusable lower RMS")
        selected = initial_mask(lo, scale, norm[1], args.initial_allowance)
        initial = len(selected)
        read_values(selected)
        while True:
            n_rounds += 1
            last = cert.certify(lo, hi, tail_lo, tail_hi, known, purchased[known], tail_v, norm, tail_norm,
                                use_coordinates=not args.scalar)
            if np.all(np.isfinite(last.bound) & (last.bound <= ci.down(.05))):
                break
            if not np.all(np.isfinite(last.bound)):
                raise ArithmeticError("unresolved outward bound")
            choices, buy_key, improvement = routes(lo, hi, known, norm[1], last, state, args.key_weight,
                                                   method == "values_first" and not known.all())
            selected = choices[:args.batch]
            if len(selected) == 0:
                raise ArithmeticError("joint purchases exhausted")
            if args.adapt_batch:
                need = np.maximum(0.0, last.bound - .05)
                expected = np.cumsum(improvement[:, selected], axis=1)
                sufficient = np.flatnonzero(np.all(expected >= 1.1 * need[:, None], axis=0))
                if len(sufficient):
                    selected = selected[:int(sufficient[0]) + 1]
            worst_batch = max(worst_batch, len(selected))
            if np.any(buy_key[selected]):
                state.fetch_classes(selected[buy_key[selected]])
            read_values(selected[~buy_key[selected]])
        output = last.output
        bound = last.bound
    except (ArithmeticError, ValueError):
        # Expensive exact retry on independently decodable complete formats.
        # The original attempted reads and the charged retry both remain in the bill.
        if regional:
            retry = rg.Refinement(layout, layout.ksource, norm[0], 0)
            keys, _, classes = retry.obtain(np.arange(layout.regions))
            exact_price = sum(layout.price(retry, n).values())
        else:
            classes = id_packet.decode()[:, 0]
            pre = kp.decode()[classes]
            keys = rg.decode(rg.physical.rotate(pre[:, None, :], np.arange(len(ids)))[:, 0])
            exact_price = sum(full_bill.values()) + vp.bill()
        output, bound, integer = rg.dense_retry(q, np.concatenate((keys, tail_k)),
                                               np.concatenate((rg.decode(vp.decode()[classes]), tail_v)))
        failed = True
        exact_fallback = exact_price * (1 + int(integer))
    bill = state.price(n) if regional else dict(full_bill)
    bill["value_norms"] = nbytes
    bill["values"] = 256 * int(known.sum())
    bill["fallback"] = exact_fallback if failed else 0
    if last is not None:
        known_radius = (last.coordinate_radius / last.scale).tolist()
        known_scalar = (last.scalar_radius / last.scale).tolist()
        unknown_radius = (rg.ps(last.unpaid_radius) / last.scale).tolist()
    else:
        known_radius = known_scalar = unknown_radius = None
    if failed:
        known_radius = known_scalar = unknown_radius = None
    closed = ~state.exact if regional and not failed else (
        np.zeros(layout.regions, dtype=bool) if layout is not None else np.zeros(0, dtype=bool)
    )
    return output, dict(
        components=bill, group_bytes=sum(bill.values()), initial_values=initial, used_value_classes=int(known.sum()),
        value_mask=rg.mask_hex(known), rounds=n_rounds, max_batch=worst_batch,
        closed_pairs=int(np.sum(layout.pair & closed)) if regional else 0,
        closed_regions=int(np.sum(closed)),
        closed_mask=rg.mask_hex(closed),
        bound=bound.tolist(), output_sha256=rg.digest(output.astype("<f8")), fallback=failed,
        coordinate_radius=known_radius, scalar_radius=known_scalar, unpaid_radius=unknown_radius,
        mandatory_key_bytes=sum(mandatory_bytes.values()) - (nbytes if not regional else 0),
        mandatory_posting_lines=mandatory_lines,
        posting_lines=sorted(state.refine.lines) if regional else [],
    )


def layer_record(method, left, right, id_packet):
    a, b = left["components"], right["components"]
    if method == "full":
        shared = 128 + id_packet.bill()
        mandatory_shared = shared
    else:
        common = 128 + a["region_directory"]
        shared = common + 128 * len(set(left["posting_lines"]) & set(right["posting_lines"]))
        mandatory_shared = common + 128 * len(set(left["mandatory_posting_lines"]) & set(right["mandatory_posting_lines"]))
    return dict(groups=[left, right], layer_bytes=left["group_bytes"] + right["group_bytes"] - shared,
                shared_bytes=shared, mandatory_key_bytes=left["mandatory_key_bytes"] +
                right["mandatory_key_bytes"] - mandatory_shared)


def publication(layout, id_packet, full_key):
    # Both methods retain raw V for selective access and the packed V fallback.
    values = layout.vpacket.bill() + 256 * layout.classes
    norms = 2 * rg.align(8 * layout.classes)
    return dict(
        full=full_key.bill() + values + norms,
        joint=layout.grids() + layout.synopsis() + layout.eligibility_bytes + layout.ksource.bulk.bill()
              + len(layout.ksource.raw) + values + norms,
        full_shared=128 + id_packet.bill(),
        joint_shared=128 + layout.directory_bytes + rg.align(2 * layout.pool),
    )


def main(args):
    global rg, cert, sparse
    rg = configure(args.repo.resolve())
    import certificate as cert
    import mixed
    import packed
    import sparse_values as sparse

    base = args.repo.resolve()
    manifest = json.loads(args.manifest.read_bytes())
    assert args.batch > 0 and args.initial_allowance > .05 and args.key_weight >= 0
    out = dict(
        manifest_sha256=rg.sha(args.manifest), implementation_sha256={
            "replay": rg.sha(__file__), "certificate": rg.sha(cert.__file__), "regional_base": rg.sha(rg.__file__),
            "packed": rg.sha(packed.__file__), "mixed": rg.sha(mixed.__file__), "prior_sparse": rg.sha(sparse.__file__),
            "intervals": rg.sha(rg.ci.__file__), "physical": rg.sha(rg.physical.__file__),
        },
        batch=args.batch, adaptive_batch=args.adapt_batch, initial_allowance=args.initial_allowance, key_weight=args.key_weight,
        scalar=args.scalar, numpy=np.__version__, histories=[],
    )
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        pool, ids, bank, tail, query, key, value, hashes = rg.load_inputs(base, row, args.captures, args.stores)
        id_packet = packed.Packed(ids[:, None])
        results = {}
        publications = []
        for g in (0, 1):
            v_words = bank[:, 1, g]
            norm_fields = np.asarray(rg.ci.norm_bounds(rg.decode(v_words)), dtype="<f8").tobytes()
            norm = np.frombuffer(norm_fields, dtype="<f8").reshape(2, -1)
            vp, kp = packed.Packed(v_words), packed.Packed(bank[:, 0, g])
            prior = rg.Layout("prototype", ids, key[:pool, g], v_words, 128)
            layout = mixed.Mixed(prior, key[:pool, g], bank[:, 0, g], vp, True, g, 128, [1])
            publications.append(publication(layout, id_packet, kp))
            for off in args.offset or manifest["primary_offsets"]:
                n = row["query_positions"][off] + 1
                q = rg.decode(query[off, g * 6:(g + 1) * 6])
                tail_k = rg.decode(tail[:n - pool, 0, g])
                tail_v = rg.decode(tail[:n - pool, 1, g])
                dense, rms, probabilities = rg.truth(q, rg.decode(key[:n, g]), rg.decode(value[:n, g]))
                for mode in args.modes:
                    y, rec = group_read(q, tail_k, tail_v, ids, vp, kp, id_packet, v_words, norm, layout, mode, args)
                    error = np.linalg.norm(y - dense, axis=1)
                    observed = np.divide(error, rms, out=np.full_like(error, np.inf), where=rms > 0)
                    observed[(rms == 0) & (error == 0)] = 0
                    assert np.all(np.isfinite(observed) & (observed <= np.asarray(rec["bound"]) + 1e-13))
                    rec["observed"] = observed.tolist()
                    closed = np.unpackbits(np.frombuffer(bytes.fromhex(rec["closed_mask"]), "u1"), bitorder="little")
                    slots = closed[prior.region_of_slot].astype(bool)
                    rec["unopened_ordinary_mass"] = probabilities[:, layout.order_for_audit[slots]].sum(axis=1).tolist()
                    results[off, g, mode] = rec
        calls = [
            dict(offset=off, n=row["query_positions"][off] + 1,
                 methods={m: layer_record(m, results[off, 0, m], results[off, 1, m], id_packet) for m in args.modes})
            for off in (args.offset or manifest["primary_offsets"])
        ]
        publication_bytes = {name: publications[0][name + "_shared"] +
                             sum(fees[name] for fees in publications) for name in ("joint", "full")}
        out["histories"].append(dict(
            id=row["id"], workload=row["workload"], pool=pool, store_sha256=hashes, calls=calls,
            publication_bytes=publication_bytes, publication_groups=publications,
            transcode_input=128 + rg.align(2 * pool) + 1024 * len(bank),
        ))
        rg.write(args.output, out)
        print(row["id"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("repo", "captures", "stores", "manifest", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", type=int, nargs="+")
    parser.add_argument("--batch", type=int, default=24)
    parser.add_argument("--adapt-batch", action="store_true")
    parser.add_argument("--key-weight", type=float, default=1.0)
    parser.add_argument("--initial-allowance", type=float, default=.08)
    parser.add_argument("--modes", nargs="+", choices=("full", "joint", "values_first"), default=("full", "joint"))
    parser.add_argument("--scalar", action="store_true")
    main(parser.parse_args())
