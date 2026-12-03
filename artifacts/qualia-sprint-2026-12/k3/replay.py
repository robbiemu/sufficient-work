#!/usr/bin/env python3
"""One paired CPU diagnostic per pinned workload, with the estimator held fixed."""

import argparse
import gzip
import json
import platform
from pathlib import Path

import numpy as np
from kv_cert_intervals import (
    _inverse_sqrt_bounds, distance_upper, down, exp_bounds, iter_bf16_dots,
    norm_bounds, positive_sum_bounds, scores, sum_bounds, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_joint_unread import (
    BASE, MIXED, PAGE, WIDTH, Blocks, eval_blocks, geometry, mul, norm,
    proposal, raw_blocks, read_policy, seal,
)
from kv_region_tree import round_bf16
from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_decoder_certificates import rounded_residual
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_joint_unread import DICTIONARY_SHA, digest, directions, source
from replay_kv_refined_key_scan import TARGET, bf16_words, line_bytes

PROMPTS = ("pg19-test-3340-32768", "ruler-niah_multikey_1-seed-04-32768")
LAYER = GROUP = SLOT = 0
BATCH = 4
ARMS = ("packed_packed", "directed_mass_packed_residual",
        "packed_mass_directed_residual", "directed_directed")
HISTORY_FILE = "kv_decoder_joint_unread_groups.jsonl.gz"
HISTORY_SHA = "be95071349000d3a8d7ae6fa541ffb114f7e6543197853dc3e741db6f802619f"


def score_interval(integer_dots, extra_bits):
    """Scale exact integer dots, or exact numerators of page averages."""
    point = integer_dots.astype(np.float64)
    l = down(np.ldexp(down(point), -266 - extra_bits))
    u = up(np.ldexp(up(point), -266 - extra_bits))
    s_l, s_u = _inverse_sqrt_bounds(WIDTH)
    return (np.where(point == 0, 0., down(l * np.where(l < 0., s_u, s_l))),
            np.where(point == 0, 0., up(u * np.where(u < 0., s_l, s_u))))


def remainder_moments(q, keys, values, pivot):
    """Outward enclosures of each true Taylor remainder's mass and value sum."""
    dots = np.concatenate([b for _, b in iter_bf16_dots(q, keys)], axis=1)
    dots = dots.reshape(len(q), -1, PAGE)
    total = dots.sum(axis=2)
    bits = PAGE.bit_length() - 1
    if 1 << bits != PAGE:
        raise ValueError("the exact page-mean scale requires a dyadic page length")
    m_l, m_u = score_interval(total, bits)
    t_l, t_u = score_interval(PAGE * dots - total[..., None], bits)
    a_l, a_u = exp_bounds(down(m_l - pivot[:, None]), up(m_u - pivot[:, None]))
    e_l, e_u = exp_bounds(t_l, t_u)
    g_l = np.maximum(0., down(down(e_l - 1.) - t_u))
    g_u = np.maximum(0., up(up(e_u - 1.) - t_l))
    rho_l = np.maximum(0., down(a_l[..., None] * g_l))
    rho_u = mul(a_u[..., None], g_u)
    r_l = positive_sum_bounds(rho_l)[0]
    r_u = positive_sum_bounds(rho_u)[1]
    values = values.reshape(-1, PAGE, WIDTH)
    n_l = np.empty((*r_l.shape, WIDTH))
    n_u = np.empty_like(n_l)
    for left in range(0, values.shape[0], 8):
        sl = slice(left, left + 8)
        v = values[None, sl]
        a, b = rho_l[:, sl, :, None], rho_u[:, sl, :, None]
        n_l[:, sl] = sum_bounds(down(np.where(v < 0, b, a) * v), axis=2)[0]
        n_u[:, sl] = sum_bounds(up(np.where(v < 0, a, b) * v), axis=2)[1]
    return r_l, r_u, n_l, n_u


def remainder_norm(moments, x):
    """Enclose each page vector norm before summing any page costs."""
    r_l, r_u, n_l, n_u = moments
    point = x[:, None, :]
    rx_l = down(np.where(point < 0., r_u[..., None], r_l[..., None]) * point)
    rx_u = up(np.where(point < 0., r_l[..., None], r_u[..., None]) * point)
    lo, hi = down(n_l - rx_u), up(n_u - rx_l)
    return norm(np.maximum(np.abs(lo), np.abs(hi)))


def affine_check(blocks, cap, x, z, num):
    """The stock affine/opened treatment, evaluated at the given word values."""
    cl, cu = cap
    zl = positive_sum_bounds(blocks.low)[0]
    zu = positive_sum_bounds(blocks.high)[1]
    nz_l, nz_u = sum_bounds(blocks.numerator, axis=1)
    xr = norm(x)
    zr = np.maximum(up(z - zl), up(zu - z))
    numerical = norm(np.maximum(up(num - nz_l), up(nz_u - num)))
    a = up(up(up(rounded_residual(num, z, x) + numerical) + mul(zr, xr))
           + positive_sum_bounds(blocks.num_error)[1])
    d = np.minimum(up(cu + xr)[:, None],
                   up(distance_upper(blocks.value_center[None], x[:, None]) + blocks.value_radius))
    h = np.maximum(0., down(TARGET * cl))
    return a, d, h, zl, down(h * zl)


def signed_product_upper(coeff, mass):
    return np.where((coeff == 0.) | (mass == 0.), 0., up(coeff * mass))


def packed_residual_cost(d, h, r_l, r_u):
    coeff = up(d - h)
    return np.maximum(signed_product_upper(coeff, r_l), signed_product_upper(coeff, r_u))


def directed_residual_cost(b, h, r_l):
    return np.where(r_l == 0., b, up(b - down(h * r_l)))


def accumulate(a, costs):
    signed = np.any(costs < 0., axis=1)
    upper = positive_sum_bounds(np.maximum(costs, 0.))[1]
    if np.any(signed):
        upper[signed] = sum_bounds(costs[signed])[1]
    return up(a + upper)


def ledgers(opened, n):
    pages, tail = divmod(n, PAGE)
    raw = (opened * PAGE + tail) * 4 * WIDTH
    headers = (16, pages * BASE.itemsize, pages * MIXED.itemsize, 8)
    cold = raw + sum(line_bytes(c, 128) for c in headers)
    dense = n * 4 * WIDTH
    return dict(opened_pages=opened, historical_raw_bytes=raw, header_bytes=sum(headers),
                modeled_backing_bytes=raw + sum(headers), modeled_cold128_bytes=cold,
                dense_historical_bytes=dense, modeled_cold128_over_dense=cold / dense)


def archived_stock(artifacts, prompt, position, layer_sha):
    file = artifacts / HISTORY_FILE
    if digest(file) != HISTORY_SHA:
        raise ValueError("the predecessor result differs from its published digest")
    with gzip.open(file, "rt") as rows:
        for line in rows:
            row = json.loads(line)
            if (row["prompt"], int(row["layer"]), int(row["position"]), int(row["group"])) == (
                prompt, LAYER, position, GROUP
            ):
                if row["source_layer_sha256"] != layer_sha:
                    raise ValueError("the predecessor used different captured BF16 bytes")
                return row["physical"]["mixed8"]
    raise ValueError("case did not occur in the predecessor's ladder")


def replay_case(artifacts, ladder, prompt):
    folder = ladder / prompt
    pinned = source(artifacts, "ladder")
    local = json.loads((folder / "prompt.json").read_text())
    if local["id"] != prompt or local["split"] != "evaluation" or pinned[prompt]["split_index"] != 0:
        raise ValueError("unexpected pinned panel identity")
    hashes = prompt_layer_hashes(folder, local, pinned)
    fname = f"layer_{LAYER:02d}.npz"
    with verified_layer(folder / fname, hashes) as data:
        qw, kw, vw, slots = (data[k] for k in ("q", "k", "v", "query_positions"))
    if (qw.shape != (4, 12, WIDTH) or kw.shape != (local["length"], 2, WIDTH)
            or vw.shape != kw.shape or slots.tolist() != local["query_positions"]
            or any(a.dtype != np.uint16 for a in (qw, kw, vw))):
        raise ValueError("unexpected captured BF16 shape or query coordinates")
    n = int(slots[SLOT])
    pages, tail = divmod(n, PAGE)
    end = pages * PAGE
    kw, vw = (np.ascontiguousarray(a[:n + 1, GROUP]) for a in (kw, vw))
    q, k, v = map(expand_bf16, (qw[SLOT, 6 * GROUP:6 * (GROUP + 1)], kw, vw))
    dims = directions(artifacts)[LAYER, GROUP]
    base_bytes, mixed_bytes = seal(kw[:n], vw[:n], dims)
    base, mixed = np.frombuffer(base_bytes, BASE), np.frombuffer(mixed_bytes, MIXED)
    cap = tuple(float(a.max()) for a in norm_bounds(v))
    stock_x, stock_upper, stock = read_policy(
        q, kw, vw, base_bytes, mixed_bytes, dims.astype("u1").tobytes(),
        np.asarray(cap, dtype="<f8").tobytes(),
    )
    predecessor = archived_stock(artifacts, prompt, n, hashes[fname])
    if any(stock[key] != predecessor[key] for key in stock) or stock["exact_retries"]:
        raise ArithmeticError("stock replay differs from the archived policy or retried")
    print(f"{prompt} stock opened {stock['opened_pages']}/{pages}; checking directed oracles", flush=True)

    geo = geometry(q, base)
    pivot = np.maximum(scores(q, k[end:])[1].max(axis=1), geo[1].max(axis=1))
    b = proposal(q, base, mixed, dims, geo, pivot)
    exact_tail = raw_blocks(q, k[None, end:], v[None, end:], pivot)
    parts = (b.mass, b.low, b.high, b.numerator, b.num_error)
    b = Blocks(*(np.concatenate((a, t), axis=1) for a, t in zip(parts, exact_tail, strict=True)),
               np.c_[b.remainder, np.zeros(len(q))], np.vstack((b.value_center, v[-1])),
               np.r_[b.value_radius, 0.])
    ratio = (b.remainder[:, :pages] + b.high[:, :pages]) / np.maximum(
        b.low.sum(axis=1)[:, None], np.finfo(float).tiny,
    )
    order = np.argsort(-ratio.max(axis=0), kind="stable")
    exact = dense_reference_bounds(q, k, v)
    if np.any(reference_error_bounds(stock_x, exact)[1] > stock_upper):
        raise ArithmeticError("stock binary64 output failed independent audit")
    moments = remainder_moments(q, k[:end], v[:end], pivot)
    oracle_l, oracle_u = moments[:2]
    if not np.all(oracle_l <= oracle_u) or not np.all(oracle_u <= b.remainder[:, :pages]):
        raise ArithmeticError("directed true mass is incompatible with packed remainder intervals")
    permanent = np.c_[b.remainder[:, :pages], np.zeros(len(q))]
    l = np.c_[oracle_l, np.zeros(len(q))]
    u = np.c_[oracle_u, np.zeros(len(q))]
    checkpoints, words_out = [], []
    first, first_stock = {}, None
    checkpoints_at = [*range(0, pages, BATCH), pages]
    for opened in checkpoints_at:
        point_mass, point_num = b.mass.sum(axis=1), b.numerator.sum(axis=1)
        point = point_num / point_mass[:, None]
        a0, d0, h0, _, rhs0 = affine_check(b, cap, point, point_mass, point_num)
        original = eval_blocks(b, cap)
        control = up(a0 + positive_sum_bounds(mul(b.remainder, np.maximum(0., up(d0 - h0))))[1])
        if (original is not None) != bool(np.all(control <= rhs0)):
            raise ArithmeticError("stock affine stop does not match the packed/packed algebra")
        general = accumulate(a0, packed_residual_cost(d0, h0, np.zeros_like(l), b.remainder))
        if not np.array_equal(general, control):
            raise ArithmeticError("generic endpoints do not recover the original cancellation")
        if original is not None and first_stock is None:
            first_stock = opened
            if not np.array_equal(point, stock_x) or not np.array_equal(original[0], stock_x):
                raise ArithmeticError("stock path returned a different proposal")

        x = round_bf16(point)
        words = np.asarray(bf16_words(x), dtype="<u2")
        words_out.append(words)
        err_l, err_u = reference_error_bounds(expand_bf16(words), exact)
        a, d, h, zl, rhs = affine_check(b, cap, x, point_mass, point_num)
        active = np.r_[np.ones(pages, dtype=bool), False]
        active[order[:opened]] = False
        r_l, r_u = np.where(active, l, 0.), np.where(active, u, 0.)
        b_u = np.where(active, np.c_[remainder_norm(moments, x), np.zeros(len(q))], 0.)
        if not np.all(b_u <= mul(d, r_u)):
            raise ArithmeticError("directed true norm does not improve the packed scalar norm on this input")
        zero = np.zeros_like(r_l)
        costs = (packed_residual_cost(d, h, zero, np.where(active, permanent, 0.)),
                 packed_residual_cost(d, h, r_l, r_u),
                 directed_residual_cost(b_u, h, zero),
                 directed_residual_cost(b_u, h, r_l))
        if not np.array_equal(accumulate(a, costs[0]),
                              up(a + positive_sum_bounds(mul(b.remainder, np.maximum(0., up(d - h))))[1])):
            raise ArithmeticError("rounded packed/packed control diverged from the stock formula evaluated at x")
        ledger = ledgers(opened, n)
        arms = {}
        for label, cost in zip(ARMS, costs, strict=True):
            lhs = accumulate(a, cost)
            passed = lhs <= rhs
            if np.any(passed & (err_u > TARGET)):
                raise ArithmeticError(f"independent headed audit rejected {prompt}/{opened}/{label}")
            arms[label] = {
                "per_head_pass": passed.tolist(),
                "per_head_rhs_minus_lhs_lower": down(rhs - lhs).tolist(),
            }
            if label not in first and np.all(passed):
                first[label] = dict(**ledger, upper_error_per_head=err_u.tolist())
        checkpoints.append(dict(
            opened_pages=opened, fp64_stock_pass=original is not None,
            affine_residual_upper=a.tolist(), affine_denominator_lower=zl.tolist(),
            true_remainder_mass_lower=positive_sum_bounds(r_l)[0].tolist(),
            true_remainder_mass_upper=positive_sum_bounds(r_u)[1].tolist(),
            directed_error_lower=err_l.tolist(), directed_error_upper=err_u.tolist(), arms=arms,
        ))
        if opened < pages:
            idx = order[opened: opened + BATCH]
            offsets = idx[:, None] * PAGE + np.arange(PAGE)
            b.replace(idx, raw_blocks(q, k[offsets], v[offsets], pivot))
    if first_stock != stock["opened_pages"] or set(first) != set(ARMS):
        raise ArithmeticError("missing stop or mismatched packed traversal")
    if ledgers(first_stock, n)["modeled_cold128_bytes"] != stock["cold128"]:
        raise ArithmeticError("historical cold ledger disagrees with stock")
    row = dict(
        workload=local["workload"], prompt=prompt, nominal_context=local["nominal_context_length"],
        layer=LAYER, group=GROUP, slot=SLOT, position=n, heads=list(range(6)), width=WIDTH,
        score_shift=pivot.tolist(), full_pages=pages, page_rows=PAGE, historical_tail_rows=tail,
        local_rows=1, layer_sha256=hashes[fname], token_ids_sha256_le_u32=local["token_ids_sha256_le_u32"],
        page_order=order.tolist(), norm_lower=cap[0], norm_upper=cap[1],
        stock_fp64=stock, stock_matches_archived_ledger=True, first=first, checkpoints=checkpoints,
        max_directed_remainder_interval_width=float(np.max(up(oracle_u - oracle_l))),
    )
    print(f"{prompt} first stops {[(arm, first[arm]['opened_pages']) for arm in ARMS]}", flush=True)
    return row, np.stack(words_out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    p.add_argument("--ladder", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()

    # Exercise the necessary negative endpoint, where using r_upper is unsafe.
    h = np.array(1 / 16)
    neg = float(packed_residual_cost(1 / 32, h, 1 / 4, 1 / 2))
    pos = float(packed_residual_cost(3 / 32, h, 1 / 4, 1 / 2))
    if not (-1 / 128 <= neg < 0. and 1 / 64 <= pos < 1 / 32):
        raise ArithmeticError("endpoint sign control failed")
    reports, proposals = [], {}
    for prompt in PROMPTS:
        report, words = replay_case(args.artifacts, args.ladder, prompt)
        reports.append(report)
        proposals[report["workload"]] = words
    wordfile = args.output.with_suffix(".bf16.npz")
    np.savez_compressed(wordfile, **proposals)
    payload = dict(
        python=platform.python_version(), numpy=np.__version__, platform=platform.platform(),
        target=float(TARGET), calibration_sha256=DICTIONARY_SHA, predecessor_sha256=HISTORY_SHA,
        capture_manifest_sha256=digest(args.artifacts / "kv_decoder_context_ladder_manifest.json"),
        signed_endpoint_control_passed=True, proposals_file=wordfile.name, proposals_sha256=digest(wordfile),
        cases=reports,
    )
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
