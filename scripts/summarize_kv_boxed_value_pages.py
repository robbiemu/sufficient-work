#!/usr/bin/env python3
"""Audit joint read sequences, mass-box witnesses, and the identity-matched resident control."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_boxed_value_pages import Headers, mass_stats, page_error
from replay_kv_boxed_value_pages import planned
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_selective_lattice import ARTIFACTS, identity, stream_name
from summarize_kv_guarded_e8 import cuts, save


def witness_fixture():
    rng = np.random.default_rng(797911)
    pages, n = 3, 384
    raw = rng.integers(-255, 256, size=(n, 128)).astype(float)/256
    raw[:128] = raw[0]
    # Independent of the captured tensors and expressible exactly on the same integer grid.
    decoded = raw + rng.integers(-2, 3, size=(n, 128))/512
    decoded[:128] = raw[:128] + 1/256
    decoded[256:] = raw[256:] + np.arange(128)[:, None]/1024
    header = Headers.build(raw, decoded)
    for cut in (127, 128, 129, 254, 255, 256, 257, 383, 384):
        partial = Headers.build(raw[:cut], decoded[:cut])
        q = cut//128
        if any(not np.array_equal(a[:q], b) for a, b in zip(
                (header.means, header.raw, header.decoded), (partial.means, partial.raw, partial.decoded), strict=True)):
            raise ArithmeticError("a sealed header changed after an append")
    weights = rng.integers(0, 257, size=(6, n))
    weights[0] = 128
    weights[1] = 0
    weights[1, ::128] = 256
    weights[2] = np.tile(np.arange(128), 3)
    lower = np.maximum(0, weights-rng.integers(0, 80, size=weights.shape))
    upper = np.minimum(256, weights+rng.integers(0, 80, size=weights.shape))
    lower[:3] = weights[:3]
    upper[:3] = weights[:3]
    mass, spread = mass_stats(lower/256, upper/256, pages)
    checks = 0
    for p, words in ((np.repeat(expand_bf16(header.means), 128, axis=0), header.raw), (decoded, header.decoded)):
        bound = page_error(mass, spread, words)
        for j in range(pages):
            block = slice(128*j, 128*(j+1))
            # A mean of 128 input multiples of 2^-8 lies on the 2^-15 grid.
            # BF16 rounding preserves membership in the finer 2^-16 grid here.
            integers = np.ldexp(raw[block]-p[block], 16)
            if np.any(integers != np.trunc(integers)):
                raise ArithmeticError("fixture did not lie on its stated grid")
            total = weights[:, block].astype(object) @ integers.astype(np.int64).astype(object)
            for h in range(6):
                square = Fraction(sum(v*v for v in total[h]), 1 << 48)
                if square > Fraction.from_float(float(bound[h, j]))**2:
                    raise ArithmeticError("exact dyadic residual exceeded the mass-box witness")
                checks += 1
    return dict(exact_weighted_page_inequalities=checks, append_cuts=9, pages=pages, heads=6)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    ap.add_argument("--scratch", type=Path, required=True)
    ap.add_argument("--scope", choices=("pilot", "frontier", "residual"), default="pilot")
    ap.add_argument("--previous", type=Path)
    ap.add_argument("--hybrid-scratch", type=Path)
    ap.add_argument("--ledger", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    args = ap.parse_args()
    rows = {}
    appends = []
    controls = 0
    for job in planned(args.artifacts, args.scope, args.previous):
        name = stream_name(job[0])
        shard = json.loads((args.scratch/(name+".json")).read_bytes())
        groups = shard.pop("groups")
        appends.append(shard["page_header_cpu_s"]*16384/shard["rows"])
        if set(map(identity, groups)) != set(map(identity, job)):
            raise ArithmeticError("scope and recorded identities differ")
        classification = {identity(r): r["panel"] for r in job}
        for g in groups:
            # Recompute membership in the second-stage residual set from the
            # completed first-stage ledger; membership has no serving input.
            if set(g["panel"])-{"residual_44"} != set(classification[identity(g)])-{"residual_44"}:
                raise ValueError("stored and reconstructed group strata differ")
            g["panel"] = classification[identity(g)]
        groups[-1]["stream_audit"] = shard
        refpath = args.hybrid_scratch/(name+".json") if args.hybrid_scratch else None
        refs = ({identity(g): g["methods"]["refit_page_calibrated"] for g in json.loads(refpath.read_bytes())["groups"]}
                if refpath and refpath.exists() else {})
        for g in groups:
            n = g["position"]
            for method, v in g["methods"].items():
                if any(not (0 <= e <= u <= .05) for e, u in zip(
                        v["directed_dense_error_per_head"], v["certified_per_head"], strict=True)):
                    raise ArithmeticError("directed output or claimed certificate failed")
                if v["backing_bytes"] != v["key_bytes"] + v["value_bytes"] + 16:
                    raise ArithmeticError("a joint backing bill does not reconcile")
                if method.endswith("_joint"):
                    for field, count in (("open_keys", v["refined_key_records"]), ("open_values", v["opened_value_records"])):
                        flat = [b for batch in v[field] for b in batch]
                        if len(set(flat)) != count or len(flat) != count or any(b < 0 or b >= n//128 for b in flat):
                            raise ArithmeticError("a read was invalid or charged more than once")
                    if (v["value_header_and_layout_bytes"] != 16+(n+7)//8+4*(n//128)+n//128+16+
                            (v.get("mean_row_bytes", 256)+8)*(n//128)
                            or v["value_bytes"] > v["stored_value_bytes"] or v["key_directory_bytes"] != 4*(n//128+1)):
                        raise ArithmeticError("page metadata or full-storage accounting changed")
            prior = g["methods"]["row_only"]
            if identity(g) in refs:
                ref = refs[identity(g)]
                if (prior["backing_bytes"] != ref["mixed_backing_bytes"]
                        or prior["decoded_output_sha256"] != ref["decoded_output_sha256"]
                        or prior["certified_per_head"] != ref["certified_per_head"]):
                    raise ArithmeticError("the row-only mixed-key control differs from the independent full census")
                controls += 1
            rows[identity(g)] = g
    save(args.ledger, rows)
    output = {}
    for label, sample in (("all", list(rows.values())), ("old_44_frontier", [g for g in rows.values() if "frontier" in g["panel"]]),
                          ("residual_44", [g for g in rows.values() if "residual_44" in g["panel"]]),
                          ("regular_controls", [g for g in rows.values() if "regular" in g["panel"]]),
                          ("archived_quartiles", [g for g in rows.values() if "archived_quartiles" in g["panel"]])):
        if not sample:
            continue
        result = {}
        for m in next(iter(rows.values()))["methods"]:
            vals = [g["methods"][m] for g in sample]
            d = dict(groups=len(vals), logical_percent_dense=cuts([100*v["backing_bytes"]/g["dense_bytes"]
                                                                  for v,g in zip(vals,sample,strict=True)]),
                     hits={str(b): sum(v["backing_bytes"]*100 <= b*g["dense_bytes"] for v,g in zip(vals,sample,strict=True))
                           for b in (44,46,48)}, max_directed=max(max(v["directed_dense_error_per_head"]) for v in vals),
                     max_certified=max(max(v["certified_per_head"]) for v in vals),
                     query_cpu_s=cuts([v["query_cpu_s"] for v in vals]))
            if m.endswith("_joint"):
                d.update(opened_values=cuts([v["opened_value_records"] for v in vals]),
                         opened_keys=cuts([v["refined_key_records"] for v in vals]),
                         split_fallbacks=sum(v["split_fallback"] for v in vals),
                         exact_completions=sum(v["exact_completion"] for v in vals),
                         cold_key_bin_percent=cuts([100*(v["backing_bytes"]+v["cold_bin_reread_bytes"])/g["dense_bytes"]
                                                    for v,g in zip(vals,sample,strict=True)]),
                         uncached_value_percent=cuts([100*(v["backing_bytes"]+v["packed_value_reread_bytes"])/g["dense_bytes"]
                                                      for v,g in zip(vals,sample,strict=True)]),
                         stored_percent=cuts([100*(v["stored_key_bytes"]+v["stored_value_bytes"]+16)/g["dense_bytes"]
                                              for v,g in zip(vals,sample,strict=True)]))
            result[m] = d
        output[label] = result
    r = dict(panels=output, scope=args.scope, fixture=witness_fixture(), matched_census_controls=controls,
             page_header_cpu_s_per_16384_rows=cuts(appends),
             ledger_sha256=sha256(args.ledger.read_bytes()).hexdigest())
    if args.scope in ("frontier", "residual"):
        tag = "frontier" if args.scope == "frontier" else "residual_44"
        r["rescued_44_identities"] = [list(k) for k,g in sorted(rows.items()) if tag in g["panel"] and any(
            v["backing_bytes"]*100 <= 44*g["dense_bytes"] for v in g["methods"].values())]
        r["remaining_44_identities"] = [list(k) for k,g in sorted(rows.items()) if tag in g["panel"] and all(
            v["backing_bytes"]*100 > 44*g["dense_bytes"] for v in g["methods"].values())]
    args.summary.write_text(json.dumps(r, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
