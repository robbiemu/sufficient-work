"""Matched-retention weight test and sparse anchor-span support control."""
import argparse
from pathlib import Path

import numpy as np

from paid_anchor import outward_f32_upper, geometry_with_global_radius
from screen import (
    CALIBRATION, IDENTITY, SCALE, STRIDE, anchor_choice, capture_queries, extrema,
    prepared, prior, ref, forecast, sound_residual, wire, packet_center_radii,
)


def exact_matched_cut(scores, m, n, split, signed):
    want = [split, signed]
    truth = np.exp(scores[:, :m]).reshape(len(scores), -1, wire.LEAF).sum(-1)
    tail_z = np.exp(scores[:, m:]).sum(-1)
    fractions = truth / truth.sum(axis=1, keepdims=True)
    order = np.argsort(-fractions.max(axis=0), kind="stable")
    table_bytes = (truth.nbytes + wire.LINE - 1) // wire.LINE * wire.LINE
    cuts = [(budget - table_bytes - (n-m)*wire.ROW)//(wire.LEAF*wire.ROW) for budget in want]
    return truth, tail_z, order, cuts


def weigh_omitted(cap, mass, tail_z, order, cuts, budgets, pivot, logits):
    rows = []
    proxy_order = np.argsort(-(cap / cap.sum(axis=1, keepdims=True)).max(axis=0), kind="stable")
    for tag, ranking in (("truth_order_free", order), ("anchor_upper_order", proxy_order)):
        for cut, budget in zip(cuts, budgets):
            kept = ranking[:cut]
            omitted = ranking[cut:]
            z0, z1 = mass[:, kept].sum(axis=1), cap[:, omitted].sum(axis=1)
            actual = mass[:, omitted].sum(axis=1)
            pivot_kept = logits.reshape(len(logits), -1, wire.LEAF)[:, kept].max(axis=(1,2))
            best_witness = np.maximum(pivot_kept, pivot)
            rows.append(dict(order=tag, matched_budget_K_B=budget, retained_regions=int(cut),
                             actual_fraction=(actual/(mass.sum(axis=1)+tail_z)).tolist(),
                             upper_fraction=(z1/(z1+z0+tail_z)).tolist(),
                             inflation=(z1/actual).tolist(),
                             implied_exact_pivot=(np.log(cap[:, omitted]).max(axis=1) < best_witness).tolist()))
    return rows


def admit_residual_caps(q, a, geom):
    residual = q - a
    rn = prior.norm_bounds(residual)[1]
    result = []
    for packed, radius in geom:
        centers, _ = packet_center_radii(packed)
        uv = prior.scores(residual, centers)[1]
        sphere = prior.up(uv + prior.up(prior.up(rn[:, None]*radius) * prior.inv_sqrt(wire.D)[1]))
        result.append(np.minimum(sphere, sound_residual(q, a, packed)))
    return result


def blended_choice(q, banks, rank):
    selection, coeffs, vectors, residuals = [], [], [], []
    for live, bank in zip(q, banks.transpose(1,0,2)):
        chosen = []
        residual = live.copy()
        norms = np.linalg.norm(bank, axis=1)
        for _ in range(rank):
            gain = np.abs(bank @ residual / norms)
            gain[chosen] = -np.inf
            chosen.append(int(np.argmax(gain)))
            mat = bank[chosen]
            coeff = np.linalg.lstsq(mat.T, live, rcond=None)[0]
            residual = live-coeff @ mat
        coef_dyadic = np.rint(256*coeff) / 256
        assert np.all(np.abs(coef_dyadic) < 256)
        residual = live.copy()
        # Products of these BF16 directions and fixed-point coefficients
        # are exact in binary64. Check exact differences with TwoSum.
        for signed_coef, item in zip(coef_dyadic, mat):
            term = signed_coef * item
            delta = residual - term
            beta = delta - residual
            assert np.all((residual - (delta - beta)) + (-term - beta) == 0)
            residual = delta
        selection.append(chosen)
        coeffs.append(np.abs(coef_dyadic))
        vectors.append(mat * np.sign(coef_dyadic)[:, None])
        residuals.append(residual)
    return tuple(np.asarray(item) for item in (selection, coeffs, vectors, residuals))


def blend_control(writer, q, k, row, native, split, directed, bank, members, geom, rank):
    m = row["m"]
    head_count, dimension = q.shape
    key = prior.decode(k)
    low, high = prior.scores(q, key)
    ids, amount, directions, residual = blended_choice(q, bank, rank)
    cap = admit_residual_caps(q, q-residual, geom)
    # q - residual is exactly representable for these operands. Independently
    # check the residual passed to the cap computation equals the fit residual.
    assert np.array_equal(q - (q - residual), residual)
    _, raw = prior.scores(directions.reshape(-1, dimension), key[:m])
    ray = extrema(raw, members)
    h = len(q)
    rng = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for(
        tuple(row[name] for name in IDENTITY), 0)).complete(m)
    stages = np.asarray(directed["stops"])
    signed = prior.SignedPlan.encode(k[:m])
    comparators = {"split": split["paid_K_B"], "signed": split["signed_K_B"]}
    truth = wire.live_caps(writer, high[:, :m])
    direction = np.einsum("hr,hrd->hd", amount, directions)
    exact_mixed = direction @ key[:m].T / SCALE
    exact_delta = residual @ key[:m].T / SCALE
    control = []
    all_caps = []
    for d, support, packed, ir, ia in zip(cap, ray, geom, extrema(exact_delta, members),
                                         extrema(exact_mixed, members)):
        region = support.shape[1:-1]
        count = int(np.prod(region))
        upper_max = outward_f32_upper(support.max(axis=-1).reshape(h, rank, count))
        summands = prior.up(amount[..., None] * upper_max)
        summed = prior.sum_bounds(summands.swapaxes(1, 2))[1]
        rad = prior.up(summed + d)
        qnorm = prior.norm_bounds(q.reshape(h, wire.GROUPS, 8))[1]
        all_caps.append(np.minimum(rad, wire.cap_scores(q, qnorm, packed[0])))
        control.append((ir.max(-1) + ia.max(-1)).reshape(h, -1))
    assert all(np.all(c + 1e-10 >= t) for c, t in zip(all_caps, truth))
    # The grant uses nominal dots while the audit uses conservative
    # per-dot binary64 enclosures. Absorb the measured enclosure width.
    assert max(float(np.max(t-c)) for c, t in zip(control, truth)) < 1e-8
    floor = forecast(all_caps, members, low, rng, stages, signed, comparators)
    ideal = forecast(tuple(np.maximum(c, t) for c, t in zip(control, truth)),
                     members, low, rng, stages, signed, comparators)
    # Charge one 8-byte regional max/sum record per anchor and the BF16 bank.
    # Negative coefficients select distinct records for the negated vector.
    chart = forecast(all_caps, members, low, rng, stages, signed, comparators, bank.size*2, True)
    bill = chart["directory_B"] + rank * chart["anchor_caps_B"]
    return dict(rank=rank, anchors=ids.tolist(), coeff_abs=amount.tolist(),
                relative_l2=(np.linalg.norm(residual, axis=1)/np.linalg.norm(q, axis=1)).tolist(),
                ideal_mixed_and_exact_residual_zero_directory=ideal,
                present_geometry_zero_extra_record_bytes=floor,
                present_geometry_partial_K_B_with_anchors=dict(raw=floor["raw_K_B"]+bill,
                    signed_addresses=floor["signed_addresses_K_B"]+bill, extra_anchor_and_directory_B=bill))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    outer = np.concatenate([capture_queries(args.root / name / "layer_17.npz")[0] for name in CALIBRATION])
    cal = outer[::STRIDE]
    target = args.root / "pg19-65536" / "layer_17.npz"
    causal, _ = capture_queries(target)
    result = []
    for writer, q, k, v, row, native, split, directed, seals in prepared(target):
        head_count = len(q)
        m, n = row["m"], row["n"]
        raw = prior.decode(k)
        fs = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)
        member = ((fs["members"][:, None] & wire.BITS) != 0).reshape(-1, 2, wire.LEAF)
        geom = geometry_with_global_radius(writer, raw[:m], member)
        scores = q @ raw.T / SCALE
        budgets = (split["paid_K_B"], split["signed_K_B"])
        truth, tail, order, cuts = exact_matched_cut(scores, m, n, *budgets)
        model = dict(offset=row["offset"], budgets=budgets, retained_16row_regions=cuts, anchor_mass={}, blends={})
        choices = [("frozen32", cal, False), ("frozen32_projected", cal, True), ("external_full_projected", outer, True)]
        blend = [("frozen32", cal)]
        if row["offset"] == 383:
            choices.extend((("prior32", causal[-33:-1], False), ("prior32_projected", causal[-33:-1], True)))
            blend.append(("prior32", causal[-33:-1]))
        for key, bank, scaled in choices:
            a, _, alpha, _ = anchor_choice(q, bank, scaled)
            a *= alpha[:, None]
            # Store anchor totals per native 8-row bucket. Summing the two
            # resulting upper bounds yields one 16-row chronological record.
            alog = a @ raw[:m].T / SCALE
            rlog = (q-a) @ raw[:m].T / SCALE
            _, alo = extrema(alog, member)
            _, dlo = extrema(rlog, member)
            exact_resid = (np.exp(alo).sum(-1) * np.exp(dlo.max(-1))).sum(-1)
            assert np.all(exact_resid >= truth - 1e-12)
            boundary = scores[:, m:].max(axis=1)
            res = dict(free_exact_residual=weigh_omitted(
                            exact_resid, truth, tail, order, cuts, budgets, boundary, scores[:, :m]))
            if not scaled:
                # Directed upper endpoints from the 8-row records. Max with
                # original envelope is never used to enlarge this mass bound.
                upper = prior.scores(a, raw[:m])[1]
                _, aup = extrema(upper, member)
                s = outward_f32_upper(prior.pos_sum(prior.exp_bounds(aup, aup)[1])[1])
                d = admit_residual_caps(q, a, geom)[1].reshape(s.shape)
                cap = prior.pos_sum(prior.up(s * prior.exp_bounds(d,d)[1]))[1]
                assert np.all(cap >= truth)
                res["geometric_residual_granted_exact_anchor_sum"] = weigh_omitted(
                            cap, truth, tail, order, cuts, budgets, boundary, scores[:, :m])
            model["anchor_mass"][key] = res
            g = res["free_exact_residual"][0]
            g2 = res.get("geometric_residual_granted_exact_anchor_sum", [None])[0]
            print(row["offset"], key, "exact residual inflation at split oracle order",
                  [round(x, 3) for x in g["inflation"]], "geometric",
                  [round(x, 3) for x in g2["inflation"]] if g2 else None, flush=True)
        for key, bank in blend:
            model["blends"][key] = []
            for rank in (1, 2, 4):
                r = blend_control(writer, q, k, row, native, split, directed, bank, member, geom, rank)
                model["blends"][key].append(r)
                print(row["offset"], key, "blend", rank, r["relative_l2"],
                      r["present_geometry_partial_K_B_with_anchors"], flush=True)
        result.append(model)
        prior.save_json(args.out, result)


if __name__ == "__main__":
    main()
