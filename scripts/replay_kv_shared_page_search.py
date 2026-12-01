#!/usr/bin/env python3
"""Optimize frozen scalar/E8 page reads on the uncovered 16K frontier."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import io
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from analyze_kv_lattice_frontier import identity, read_groups
from kv_cert_intervals import down, norm_bounds, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_short import SHORT_BYTES, ShortCodec
from kv_shared_page_search import BUDGET, Dyadic, fixed_cardinality, residual, search
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from probe_kv_page_value_streaming import read_choices
from replay_kv_coded_value_scan import NUMERIC_BUDGET
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lattice_finite_groups import key_roundtrip
from replay_kv_page_value_residuals import (
    HEADER_BYTES, IDENTITY, NORM_BYTES, PAGE, RAW_ROW_BYTES, WIDTH,
    box_radius, check_trace_provenance, page_contributions, raw_pages, seal,
)
from replay_kv_refined_key_scan import TARGET, Values, line_bytes, weight_certificate


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
FRONTIER = "kv_lattice_target_groups_16k.csv.gz"
CONTROL = "kv_decoder_page_value_residuals_groups_16k.jsonl.gz"
CHOICES = "kv_decoder_e8_short_calibration_16k.json"
PAGE_SAVING = PAGE * (RAW_ROW_BYTES - SHORT_BYTES)


def target_groups(artifacts):
    frontier, baseline = (read_groups(artifacts / f) for f in (FRONTIER, CONTROL))
    if len(frontier) != 7168 or frontier.keys() != baseline.keys():
        raise ValueError("expected 7,168 matched page controls and frontier rows")
    targets = {}
    for key, row in frontier.items():
        allowance = {str(b): int(row[f"page_allowance_{b}"]) for b in (48, 46)
                     if int(row[f"uncovered_{b}"]) and int(row[f"page_allowance_{b}"]) >= 0}
        if allowance:
            p = baseline[key]
            if int(p["key_bytes"]) != int(row["full_key_bytes"]):
                raise ValueError(f"frontier and page key bytes disagree at {key}")
            targets[key] = (allowance, p)
    return targets


def bytes_read(n, raw_count, key_cost, aligned_keys):
    complete, tail = divmod(n, PAGE)
    if not 0 <= raw_count <= complete:
        raise ValueError("raw page count exceeds the sealed history")
    short = (complete - raw_count) * PAGE * SHORT_BYTES
    raw = (raw_count * PAGE + tail) * RAW_ROW_BYTES
    headers = complete * HEADER_BYTES
    return {
        "short_bytes": short, "raw_bytes": raw, "header_bytes": headers,
        "norm_bytes": NORM_BYTES, "backing_bytes": key_cost + headers + raw + short + NORM_BYTES,
        "aligned_backing_bytes": aligned_keys + line_bytes(headers, 128) + short
                                 + line_bytes(raw, 128) + line_bytes(NORM_BYTES, 128),
        "score_spill_bytes": 2 * 2 * 8 * 6 * n,
    }


def replay_choice(lo, hi, headers, cap_lo, cap_hi, raw, value_words, decode, charge):
    """Use the matched represented-output certificate with an explicit shared mask.

    Only the selected historical raw or short payloads are opened in this pass.
    The last row belongs to the current local pair; the unsealed tail is raw.
    """
    n = len(value_words) - 1
    grid = np.arange(PAGE * len(raw)).reshape(-1, PAGE)
    short_rows = grid[~raw]
    raw_rows = np.r_[grid[raw].ravel(), np.arange(grid.size, n)]
    represented = np.empty((n + 1, WIDTH))
    radius = np.zeros(n + 1)
    if short_rows.size:
        unpacked = decode(short_rows.ravel()).reshape(*short_rows.shape, WIDTH)
        mean = headers.mean[~raw, None, :]
        corrected = unpacked + mean
        represented[short_rows] = corrected
        enclosure = np.where(mean == 0., 0., box_radius(corrected, down(corrected), up(corrected)))
        radius[short_rows] = norm_bounds(enclosure)[1]
    raw_payload = value_words[raw_rows]
    represented[raw_rows] = expand_bf16(raw_payload)
    represented[-1] = expand_bf16(value_words[-1])
    data = Values(represented, norm_bounds(represented)[1], radius, cap_lo, cap_hi)
    base = weight_certificate(lo, hi, data)
    remaining = residual(charge, raw)
    final = up(base.upper + remaining)
    if (not np.all((0. <= remaining) & (remaining <= BUDGET))
            or not np.all((0. <= base.upper) & (base.upper <= down(NUMERIC_BUDGET)))
            or not np.all((0. <= final) & (final <= TARGET)) or not np.isfinite(base.output).all()):
        raise ArithmeticError("selected page output failed its residual, arithmetic or total allowance")
    return base.output, remaining, base.upper, final, raw_payload.nbytes


def digest(array):
    return sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def group_row(key, policy, query, words, raw, prepared, codec, reference):
    allowance, control = policy
    n = int(key[4])
    keys, key_cost = key_roundtrip(words[:n + 1])
    if key_cost != control["key_bytes"]:
        raise ValueError(f"packed and archived lossless key costs differ at {key}")
    value_words = raw[:n + 1]
    values = expand_bf16(value_words)
    cap_lo, cap_hi = (float(x.max()) for x in norm_bounds(values))
    score = scores(query, keys)
    lo, hi = shifted_weights(score, score[1].max(axis=1))
    reference_box = dense_reference_bounds(query, keys, values) if reference else None
    methods = {}
    for name, (packed, choice, all_headers) in prepared.items():
        headers = all_headers.prefix(n)
        charge = page_contributions(lo, hi, headers, cap_lo)
        chosen, result = search(charge)
        baseline = control["methods"][f"{name}/spectral"]
        old = bytes_read(n, len(result["greedy"]), key_cost, control["padded_key_bytes"])
        if (old["backing_bytes"] != baseline["backing_bytes"] or len(result["greedy"]) != baseline["raw_pages"]
                or old["aligned_backing_bytes"] != baseline["aligned_backing_bytes"] or baseline["key_passes"] != 1):
            raise ValueError(f"pinned greedy policy or raw byte count differs at {key} / {name}")
        def audit(mask):
            read_short = 0

            def decode(rows):
                nonlocal read_short
                payload = packed[rows]
                read_short += payload.nbytes
                return codec.decode(payload, choice)

            output, remaining, arithmetic, upper, raw_bytes = replay_choice(
                lo, hi, headers, cap_lo, cap_hi, mask, value_words, decode, charge)
            cost = bytes_read(n, int(mask.sum()), key_cost, control["padded_key_bytes"])
            if raw_bytes != cost["raw_bytes"] or read_short != cost["short_bytes"]:
                raise ArithmeticError("selected historical payload sizes disagree")
            directed = None
            if reference_box is not None:
                directed = reference_error_bounds(output, reference_box)[1]
                if not np.all((0. <= directed) & (directed <= upper)):
                    raise ArithmeticError("independent directed dense result exceeds the emitted certificate")
            return {**cost, "residual_upper": remaining.tolist(), "arithmetic_upper": arithmetic.tolist(),
                    "upper": upper.tolist(), "directed_upper": None if directed is None else directed.tolist(),
                    "output_sha256": digest(output.astype("<f8", copy=False))}

        primary = audit(chosen)
        audits = {"raw": primary}
        alternatives = {}
        for policy in ("local", "greedy"):
            same = next((key for key in audits if result[key] == result[policy]), None)
            if same is not None:
                audits[policy] = audits[same]
                alternatives[policy] = {"same_as": same}
            else:
                mask = np.zeros_like(chosen)
                mask[result[policy]] = True
                alternatives[policy] = audits[policy] = audit(mask)
        methods[name] = {**result, **primary, "charges": charge.tolist(), "controls": alternatives,
                         "packed_sealed_sha256": digest(packed)}
    return {**dict(zip(IDENTITY, key, strict=True)), "allowance": allowance, "dense_bytes": 512 * n,
            "key_bytes": key_cost, "padded_key_bytes": control["padded_key_bytes"], "methods": methods}


def replay(args):
    targets = target_groups(args.artifacts)
    codec = ShortCodec(args.library.resolve())
    choices = read_choices(args.artifacts / CHOICES)
    jobs = defaultdict(list)
    for key in targets:
        cohort, _, prompt, layer, _, group = key
        jobs[(cohort, prompt, int(layer), int(group))].append(key)
    manifests = {k: cohort_manifest(args.artifacts, k) for k in ("original", "follow-up")}

    def priority(keys):
        def gap(key):
            allowance, p = targets[key]
            old = min(p["methods"][f"{name}/spectral"]["raw_pages"] for name in choices)
            return old - allowance["48"] if "48" in allowance else 10_000
        return min(map(gap, keys))

    selected = []
    with args.output.open("w", encoding="utf-8") as stream:
        for (cohort, prompt, layer, group), keys in sorted(jobs.items(), key=lambda j: (priority(j[1]), j[0])):
            folder = (args.original if cohort == "original" else args.follow_up) / prompt
            meta = json.loads((folder / "prompt.json").read_text())
            if meta["id"] != prompt or meta["split"] != "evaluation" or any(key[1] != meta["workload"] for key in keys):
                raise ValueError(f"target and local prompt identity differ at {folder}")
            hashes = prompt_layer_hashes(folder, meta, manifests[cohort])
            path = folder / f"layer_{layer:02d}.npz"
            with verified_layer(path, hashes) as data:
                positions = data["query_positions"].tolist()
                kw, vw, qw = (data[s] for s in ("k", "v", "q"))
            if (positions != meta["query_positions"] or kw.shape != vw.shape or kw.shape[1:] != (2, WIDTH)
                    or qw.shape != (len(positions), 12, WIDTH) or any(w.dtype != np.uint16 for w in (kw, vw, qw))
                    or kw.shape[0] <= max(positions)):
                raise ValueError(f"pinned trace shape, coordinates or positions differ at {path}")
            stop = max(int(k[4]) for k in keys)
            words = np.ascontiguousarray(kw[:stop + 1, group])
            raw = np.ascontiguousarray(vw[:stop + 1, group])
            sealed = expand_bf16(raw[:stop // PAGE * PAGE])
            prepared = {}
            for name, choice in choices.items():
                packed = codec.encode(sealed, choice)
                prepared[name] = (packed, choice, seal(sealed, codec.decode(packed, choice)))
            for key in sorted(keys, key=lambda k: (priority([k]), int(k[4]))):
                slot = positions.index(int(key[4]))
                query = expand_bf16(qw[slot, 6 * group:6 * (group + 1)])
                row = group_row(key, targets[key], query, words, raw, prepared, codec, args.directed)
                row["source_layer_sha256"] = hashes[path.name]
                stream.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
                stream.flush()
                selected.append(key)
                methods = {k: (len(v["greedy"]), len(v["raw"]), v["lower"]) for k, v in row["methods"].items()}
                print(f"{len(selected)}/{len(targets)} {prompt} L{layer} G{group} N{key[4]} "
                      f"allow={row['allowance']} greedy/selected/lower={methods}", flush=True)
    if len(selected) != len(targets) or set(selected) != targets.keys():
        raise ValueError("search did not visit every unique target identity")


def verify_method(method, n, key_bytes, aligned_keys):
    c = np.asarray(method["charges"], dtype=np.float64)
    if c.shape != (6, n // PAGE):
        raise ValueError("expected six chronological page-charge arrays")
    exact = Dyadic.from_charges(c)
    unit = [[int(i == h) for i in range(6)] for h in range(6)]
    head = [exact.cardinality(w) for w in unit]
    counted = max(head)
    witnesses = unit.copy()
    if method["lp_weight"]:
        witnesses.append(method["lp_weight"])
        counted = max(counted, exact.cardinality(witnesses[-1]))
    if counted != method["weighted_lower"] or method["head_lower"] != head:
        raise ValueError("per-head or weighted analytic cardinality witness differs")
    fractional = max(exact.fractional_lower(w) for w in witnesses)
    ratio = [fractional.numerator, fractional.denominator]
    if method.get("fractional_lower", ratio) != ratio:
        raise ValueError("fractional dual lower bound differs")
    method["fractional_lower"] = ratio
    for branch in method["branches"]:
        k, order = branch["raw_count"], branch["order"]
        if sorted(order) != list(range(c.shape[1])):
            raise ValueError("branch ordering must visit each sealed page")
        if branch["outcome"] == "infeasible":
            status, _, nodes = fixed_cardinality(exact, k, witnesses, order, branch["nodes"])
            if status != "infeasible" or nodes != branch["nodes"]:
                raise ValueError("exact branch exclusion did not reproduce")
            counted = max(counted, k + 1)
    if method["lower"] != counted:
        raise ValueError("unwitnessed cardinality lower bound")
    greedy, _ = raw_pages(c)
    if method["greedy"] != np.flatnonzero(greedy).tolist():
        raise ValueError("archived greedy order differs")
    audits = {"raw": method}
    for key in ("raw", "local", "greedy"):
        selected = method[key]
        if sorted(set(selected)) != selected or any(i not in range(c.shape[1]) for i in selected):
            raise ValueError("invalid mask")
        mask = np.zeros(c.shape[1], dtype=bool)
        mask[selected] = True
        remaining = residual(c, mask)
        if np.any(remaining > BUDGET):
            raise ValueError("selected mask exceeds the outward residual allowance")
        audit = method if key == "raw" else method["controls"][key]
        if "same_as" in audit:
            same = audit["same_as"]
            if same not in audits or method[same] != selected:
                raise ValueError("control and primary output masks differ")
            audit = audits[same]
        audits[key] = audit
        cost = bytes_read(n, len(selected), key_bytes, aligned_keys)
        if any(audit[k] != v for k, v in cost.items()):
            raise ValueError("selected page byte bill does not reproduce")
        rad, arith, actual = (np.asarray(audit[k]) for k in ("residual_upper", "arithmetic_upper", "directed_upper"))
        bound = up(rad + arith)
        if (not np.array_equal(rad, remaining) or not np.array_equal(bound, audit["upper"])
                or arith.shape != (6,) or not np.all((arith >= 0) & (arith <= down(NUMERIC_BUDGET)))
                or not np.all(bound <= TARGET) or actual.shape != (6,) or not np.all((actual >= 0) & (actual <= bound))):
            raise ValueError("directed six-head arithmetic audit is incomplete")
    if not counted <= len(method["raw"]) or method["optimal"] != (counted == len(method["raw"])):
        raise ValueError("upper and lower cardinalities disagree")


def summarize(args):
    targets = target_groups(args.artifacts)
    open_input = gzip.open if args.input.suffix == ".gz" else open
    with open_input(args.input, "rt", encoding="utf-8") as stream:
        rows = sorted((json.loads(line) for line in stream), key=identity)
    if len(rows) != len(targets) or {identity(row) for row in rows} != targets.keys():
        raise ValueError("row identities differ from the complete floor-eligible frontier")
    for row in rows:
        k = identity(row)
        allowed, baseline = targets[k]
        n = int(k[4])
        if (row["allowance"] != allowed or baseline["dense_bytes"] != row["dense_bytes"] or row["dense_bytes"] != n * 512
                or baseline["key_bytes"] != row["key_bytes"] or baseline["padded_key_bytes"] != row["padded_key_bytes"]
                or set(row["methods"]) != {"scalar", "e8"}):
            raise ValueError("selected raw allowance, codecs or archive byte bill differ")
        for name, m in row["methods"].items():
            if len(m["greedy"]) != baseline["methods"][f"{name}/spectral"]["raw_pages"]:
                raise ValueError("pinned spectral counts did not reproduce")
            verify_method(m, n, row["key_bytes"], row["padded_key_bytes"])
    if args.ledger:
        with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as g:
            with io.TextIOWrapper(g, encoding="utf-8", newline="") as out:
                for row in rows:
                    out.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")

    def panel(records, budget):
        feasible = excluded = head_only = improved = 0
        by_reduction = defaultdict(Counter)
        for r in records:
            a = r["allowance"][str(budget)]
            methods = r["methods"].values()
            if min(len(m["raw"]) for m in methods) <= a:
                status = "recovered"
                feasible += 1
            elif all(m["lower"] > a for m in methods):
                status = "excluded"
                excluded += 1
            else:
                status = "unresolved"
            head_only += all(max(m["head_lower"]) > a for m in methods)
            original_count = min(len(m["greedy"]) for m in methods)
            improved += min(len(m["raw"]) for m in methods) < original_count
            by_reduction[original_count - a][status] += 1
        return {"groups": len(records), "newly_covered": feasible, "proved_excluded": excluded,
                "excluded_by_one_head_for_each_codec": head_only, "unresolved": len(records) - feasible - excluded,
                "improved_min_raw": improved, "by_required_page_reduction": dict(sorted(by_reduction.items()))}

    result = {"distinct_groups": len(rows), "budget": {b: panel([r for r in rows if str(b) in r["allowance"]], b)
                                                      for b in (48, 46)}, "codecs": {}}
    for name in ("e8", "scalar"):
        methods = [r["methods"][name] for r in rows]
        result["codecs"][name] = {
            "proved_optimal": sum(m["optimal"] for m in methods),
            "improved_greedy": sum(len(m["raw"]) < len(m["greedy"]) for m in methods),
            "greedy_minus_best_raw_sum": sum(len(m["greedy"]) - len(m["raw"]) for m in methods),
            "improved_local": sum(len(m["raw"]) < len(m["local"]) for m in methods),
            "largest_raw_reduction": max(len(m["greedy"]) - len(m["raw"]) for m in methods),
            "largest_certificate": max(max(m["upper"]) for m in methods),
            "largest_directed_error": max(max(m["directed_upper"]) for m in methods),
            "largest_represented_arithmetic_upper": max(max(m["arithmetic_upper"]) for m in methods),
        }
    inputs = (FRONTIER, CONTROL, CHOICES, "kv_decoder_trace_manifest_16k.json",
              "kv_decoder_trace_manifest_16k_follow_up.json")
    result["inputs_sha256"] = {f: sha256((args.artifacts / f).read_bytes()).hexdigest() for f in inputs}
    if args.ledger or args.input.suffix == ".gz":
        result["ledger_sha256"] = sha256((args.ledger or args.input).read_bytes()).hexdigest()
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def self_check():
    # Two disconnected triangles. Each head's two incident pages cannot both
    # stay coded. Three fractional raw units suffice, but four whole raw
    # pages are needed. This forces an integer search beyond rounding the LP.
    c = np.zeros((6, 6))
    for h, pair in enumerate(((0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5))):
        c[h, list(pair)] = .04
    selected, m = search(c)
    assert int(selected.sum()) == m["lower"] == 4 and m["weighted_lower"] == 3
    assert any(r["outcome"] == "infeasible" for r in m["branches"])
    _, unresolved = search(c, node_limit=1)
    assert unresolved["lower"] == 3 and not unresolved["optimal"]
    assert unresolved["branches"][-1]["outcome"] == "node_limit"
    # Exhaustive rational oracle, including the least binary64 subnormal.
    from fractions import Fraction
    rng = np.random.default_rng(20261130)
    matrices = [c, np.full((6, 3), np.nextafter(0., 1.)), np.empty((6, 0))]
    matrices.extend(rng.integers(0, 8, (6, 9)).astype(float) / 256 for _ in range(12))
    for mat in matrices:
        exact = [[Fraction(float(v)) for v in head] for head in mat]
        expected = None
        for coded in range(mat.shape[1], -1, -1):
            if any(all(sum(head[i] for i in group) <= Fraction(BUDGET) for head in exact)
                   for group in combinations(range(mat.shape[1]), coded)):
                expected = mat.shape[1] - coded
                break
        mask, data = search(mat)
        assert mask.sum() == data["lower"] == expected
    # The mathematical boundary is feasible for the exact relaxation. The
    # archived positive_sum_bounds includes a strict outward inflation, and
    # this candidate must stay unresolved in the exact-lower comparison.
    boundary = np.full((6, 1), BUDGET)
    mask, edge = search(boundary)
    assert mask.sum() == 1 and edge["lower"] == 0 and not edge["optimal"]
    assert edge["branches"][-1]["outcome"] == "exact_only"

    # Reconstruct a non-prefix mask by reading only selected payload rows.
    # It has both signs, nonzero page means, a raw tail, and one local pair.
    n = 3 * PAGE + 3
    values = np.zeros((n + 1, WIDTH), dtype=np.float64)
    values[:, 1] = np.resize([1., -.5, .25, 2.], n + 1)
    values[:, 0] = np.repeat([1., -2., 4., 8.], [PAGE, PAGE, PAGE, 4])
    words = (values.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
    decoded = np.zeros((3 * PAGE, WIDTH))
    decoded[::2, 1] = .25
    pages = seal(values[:3 * PAGE], decoded)
    mask = np.array([False, True, False])
    permitted = np.r_[np.arange(PAGE), np.arange(2 * PAGE, 3 * PAGE)]

    def decode(opened):
        assert np.array_equal(opened, permitted)
        return decoded[opened]

    keys, query = np.zeros_like(values), np.zeros((6, WIDTH))
    lo = hi = np.ones((6, n + 1))
    low, high = (float(x.max()) for x in norm_bounds(values))
    charge = page_contributions(lo, hi, pages, low)
    output, _, _, upper, opened = replay_choice(lo, hi, pages, low, high, mask, words, decode, charge)
    assert opened == (PAGE + 3) * RAW_ROW_BYTES
    assert np.all(reference_error_bounds(output, dense_reference_bounds(query, keys, values))[1] <= upper)
    check_trace_provenance()
    print(json.dumps({"brute_force_matrices": len(matrices), "triangle_fractional_ceil": 3, "triangle_min_raw": 4,
                      "dyadic_boundary_distinguished": True, "node_limit_distinguished": True,
                      "directed_nonprefix_payloads": True, "pinned_substitution_rejected": True}, indent=2))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(required=True)
    commands.add_parser("self-check").set_defaults(func=lambda _: self_check())
    run = commands.add_parser("replay")
    run.add_argument("original", type=Path)
    run.add_argument("follow_up", type=Path)
    run.add_argument("library", type=Path)
    run.add_argument("output", type=Path, help="raw JSONL scratch ledger")
    run.add_argument("--directed", action="store_true", help="independently enclose every six-head dense output")
    run.set_defaults(func=replay)
    report = commands.add_parser("summarize")
    report.add_argument("input", type=Path)
    report.add_argument("summary", type=Path)
    report.add_argument("--ledger", type=Path, help="write sorted deterministic gzip JSONL")
    report.set_defaults(func=summarize)
    for sub in (run, report):
        sub.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = cli.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
