#!/usr/bin/env python3
"""Probe chronological page-residual gates on 48 frozen decoder groups.

The serving calculation holds one 128-token page of score endpoints, running
mass and numerator intervals, and a residual-error upper bound per head. Each
policy reads the selected raw or packed value payload after deciding. Archive
byte counts and independent dense outputs are used only to audit the result.
The probe stops on unusable ordinary score intervals or an uncertified output.
"""

import argparse
from dataclasses import dataclass
import gzip
import json
from math import ceil
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, exp_bounds, norm_bounds, positive_sum_bounds, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_short import SHORT_BYTES, ShortChoice, ShortCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_coded_value_scan import NUMERIC_BUDGET, VALUE_BUDGET
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_joint_summary import EPS, FLOOR
from replay_kv_lossless_exponents import prompts
from replay_kv_page_value_residuals import (
    HEADER_BYTES, IDENTITY, NORM_BYTES, PAGE, RAW_ROW_BYTES, WIDTH,
    ResidualPages, page_contributions, seal,
)
from replay_kv_refined_key_scan import TARGET, line_bytes


# First evaluation prompt in each pinned 16K workload and cohort. Use both KV
# groups at the first and last query positions in each of the three layers.
SAMPLE = {
    "follow-up": {"pg19": "pg19-test-5770", "ruler": "ruler-niah_multikey_1-seed-12"},
    "original": {"pg19": "pg19-test-3340", "ruler": "ruler-niah_multikey_1-seed-04"},
}
LAYERS = (0, 13, 27)


def scale_bounds(pivot, new_pivot):
    equal = pivot == new_pivot
    difference = pivot - new_pivot
    return exp_bounds(np.where(equal, 0., down(difference)), np.where(equal, 0., up(difference)))


def rescale_numerator(left, right, factor):
    lo, hi = (x[:, None] for x in factor)
    return down(left * np.where(left < 0., hi, lo)), up(right * np.where(right < 0., lo, hi))


def page_numerator(lo, hi, rows, center):
    """Bound the signed numerator, including addition of the stored center."""
    if center is None:
        left = right = rows
    else:
        point = rows + center
        left = np.where(center == 0., point, down(point))
        right = np.where(center == 0., point, up(point))
    low = lo @ np.maximum(left, 0.) + hi @ np.minimum(left, 0.)
    high = hi @ np.maximum(right, 0.) + lo @ np.minimum(right, 0.)
    # Each dot sums same-sign products and the final addition combines the
    # two signs. n*max(w)*max(|v|) bounds their total absolute magnitude.
    n = len(rows)
    height = max(np.abs(left).max(), np.abs(right).max())
    magnitude = up(n * up(hi.max(axis=1) * height))
    radius = up(up(16 * (n + 4) * EPS * magnitude) + FLOOR)[:, None]
    return down(low - radius), up(high + radius)


@dataclass
class Accumulator:
    numerator_lo: np.ndarray
    numerator_hi: np.ndarray
    error: np.ndarray
    raw_pages: int = 0
    max_prefix_upper: float = 0.

    @classmethod
    def zero(cls, heads):
        return cls(np.zeros((heads, WIDTH)), np.zeros((heads, WIDTH)), np.zeros(heads))

    def result(self, mass_lo, mass_hi, value_norm_lo):
        low = down(self.numerator_lo / np.where(self.numerator_lo < 0., mass_lo[:, None], mass_hi[:, None]))
        high = up(self.numerator_hi / np.where(self.numerator_hi >= 0., mass_lo[:, None], mass_hi[:, None]))
        output = .5 * low + .5 * high
        radius = np.maximum(up(output - low), up(high - output))
        numeric = up(norm_bounds(radius)[1] / value_norm_lo)
        residual = up(self.error / mass_lo)
        upper = up(residual + numeric)
        if (not np.all(np.isfinite(output)) or not 0. <= self.max_prefix_upper <= down(VALUE_BUDGET)
                or not np.all((0. <= numeric) & (numeric <= down(NUMERIC_BUDGET)))
                or not np.all((0. <= upper) & (upper <= TARGET))):
            raise ArithmeticError("streaming output failed its residual, numerical or total budget")
        return output, upper, numeric, residual


def stream(query, keys, count, value_norm_lo, page_headers, read_values):
    """Read keys chronologically and gate each value page once for all six heads."""
    if not 0. < value_norm_lo < np.inf:
        raise ArithmeticError("the frozen streaming probe requires a positive finite norm endpoint")
    nheads = len(query)
    states = {(codec, gate): Accumulator.zero(nheads) for codec in page_headers for gate in ("local", "prefix")}
    mass_lo, mass_hi = np.zeros(nheads), np.zeros(nheads)
    pivot = None
    budget = down(VALUE_BUDGET)
    full_pages = count // PAGE
    for page in range(full_pages + 1):
        sealed = page < full_pages
        start, stop = page * PAGE, (page + 1) * PAGE if sealed else count + 1
        interval = scores(query, keys[start:stop])
        local_pivot = interval[1].max(axis=1)
        lo, hi = shifted_weights(interval, local_pivot)
        new_pivot = local_pivot if pivot is None else np.maximum(pivot, local_pivot)
        previous_factor = (np.ones(nheads),) * 2 if pivot is None else scale_bounds(pivot, new_pivot)
        local_factor = scale_bounds(local_pivot, new_pivot)
        pivot = new_pivot
        page_lo, page_hi = positive_sum_bounds(lo)[0], positive_sum_bounds(hi)[1]
        mass_lo = np.maximum(0., down(down(mass_lo * previous_factor[0]) + down(page_lo * local_factor[0])))
        mass_hi = up(up(mass_hi * previous_factor[1]) + up(page_hi * local_factor[1]))
        if not np.all((page_lo > 0.) & (mass_lo > 0.) & np.isfinite(mass_hi)):
            raise ArithmeticError("ordinary streaming scores gave an unusable mass interval")

        # Policies with the same choice share work in the replay. The ledger
        # charges each policy its entire selected stream independently.
        numerators = {}
        for codec, headers in page_headers.items():
            if sealed:
                p = slice(page, page + 1)
                sigma = headers.sigma[p]
                header = ResidualPages(headers.mean[p], headers.mean_radius[p], sigma, sigma)
                local = page_contributions(lo, hi, header, value_norm_lo)[:, 0]
                # 'local' divides by precisely page_lo and the raw value-norm
                # lower bound. Multiply by that same page_lo to recover an
                # upper numerator / value_norm_lo, then change its pivot.
                charge = up(up(local * page_lo) * local_factor[1])
            for gate in ("local", "prefix"):
                state = states[codec, gate]
                prior = up(state.error * previous_factor[1])
                keep_short = False
                if sealed:
                    candidate = up(prior + charge)
                    if gate == "local":
                        keep_short = (local <= budget).all()
                    else:
                        keep_short = (candidate <= down(budget * mass_lo)).all()
                state.error = candidate if keep_short else prior
                state.raw_pages += int(sealed and not keep_short)
                state.max_prefix_upper = max(state.max_prefix_upper, float(up(state.error / mass_lo).max()))

                payload = codec if keep_short else "raw"
                if payload not in numerators:
                    rows = read_values(payload, start, stop)
                    center = headers.mean[page] if keep_short else None
                    numerators[payload] = rescale_numerator(*page_numerator(lo, hi, rows, center), local_factor)
                left, right = rescale_numerator(state.numerator_lo, state.numerator_hi, previous_factor)
                state.numerator_lo = down(left + numerators[payload][0])
                state.numerator_hi = up(right + numerators[payload][1])
    return {key: (s, *s.result(mass_lo, mass_hi, value_norm_lo)) for key, s in states.items()}


def ledger_entry(control, codec, state, upper, numeric, residual, directed):
    count = int(control["position"])
    n = count // PAGE
    headers = n * HEADER_BYTES
    short_rows = (n - state.raw_pages) * PAGE
    values = short_rows * SHORT_BYTES + (count - short_rows) * RAW_ROW_BYTES
    backing = control["key_bytes"] + headers + values + NORM_BYTES
    aligned = control["padded_key_bytes"] + line_bytes(headers, 128) + values + line_bytes(NORM_BYTES, 128)
    global_policy = control["methods"][f"{codec}/spectral"]
    delta = (state.raw_pages - global_policy["raw_pages"]) * PAGE * (RAW_ROW_BYTES - SHORT_BYTES)
    if (global_policy["key_passes"] != 1 or backing != global_policy["backing_bytes"] + delta
            or aligned != global_policy["aligned_backing_bytes"] + delta):
        raise ValueError("matched global and streaming byte ledgers disagree")
    return {
        "raw_pages": state.raw_pages, "backing_bytes": backing, "aligned_backing_bytes": aligned,
        "value_payload_bytes": values, "max_prefix_residual_upper": state.max_prefix_upper,
        "residual_upper": float(residual.max()), "numeric_upper": float(numeric.max()),
        "upper": float(upper.max()), "directed_upper": directed,
    }


def group_ledger(query, keys, values, value_norm_lo, count, headers, read_values, control, directed):
    result = stream(query, keys, count, value_norm_lo, headers, read_values)
    reference = dense_reference_bounds(query, keys, values) if directed else None
    methods = {}
    for (codec, gate), (state, output, upper, numeric, residual) in result.items():
        actual = None
        if reference is not None:
            error = reference_error_bounds(output, reference)[1]
            if not np.all((0. <= error) & (error <= upper)):
                raise ArithmeticError("independent dense error exceeds the streaming bound")
            actual = float(error.max())
        methods[f"{codec}/{gate}"] = ledger_entry(control, codec, state, upper, numeric, residual, actual)
    fields = (*IDENTITY, "dense_bytes", "key_bytes", "padded_key_bytes", "retention_floor")
    global_fields = ("raw_pages", "backing_bytes", "aligned_backing_bytes")
    return {
        **{k: control[k] for k in fields},
        "global_spectral": {c: {k: control["methods"][f"{c}/spectral"][k] for k in global_fields}
                            for c in headers},
        "methods": methods,
    }


def read_choices(path):
    source = json.loads(path.read_text())
    if "families" in source:
        source = {k: source["families"][name]["best_residual"]["choice"]
                  for k, name in (("e8", "e8_shell_h128"), ("scalar", "scalar4_h128"))}
    choices = {k: ShortChoice(**v) for k, v in sorted(source.items())}
    if (set(choices) != {"scalar", "e8"} or choices["scalar"].codec != "scalar4"
            or choices["e8"].codec != "e8_shell" or not all(x.rotate for x in choices.values())):
        raise ValueError("expected the two frozen signed-Hadamard scalar4 and E8-shell choices")
    return choices


def read_controls(path):
    controls = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            prompt = SAMPLE.get(row["cohort"], {}).get(row["workload"])
            if prompt == row["prompt"] and int(row["layer"]) in LAYERS:
                key = tuple(row[k] for k in IDENTITY)
                if key in controls:
                    raise ValueError(f"duplicate matched identity {key}")
                controls[key] = row
    return controls


def replay(args):
    codec = ShortCodec(args.library.resolve())
    choices = read_choices(args.choices)
    controls = read_controls(args.baseline)
    rows = []
    artifacts = Path(__file__).resolve().parents[1] / "artifacts"
    for cohort, root in (("follow-up", args.follow_up), ("original", args.original)):
        manifest = cohort_manifest(artifacts, cohort)
        selected = {meta["id"]: (path, meta) for path, meta in prompts(root, "evaluation")
                    if SAMPLE[cohort].get(meta["workload"]) == meta["id"]}
        if set(selected) != set(SAMPLE[cohort].values()):
            raise ValueError(f"the frozen evaluation prompts are missing from {root}")
        for prompt in SAMPLE[cohort].values():
            folder, meta = selected[prompt]
            hashes = prompt_layer_hashes(folder, meta, manifest)
            for layer in LAYERS:
                with verified_layer(folder / f"layer_{layer:02d}.npz", hashes) as data:
                    kw, vw, qw, positions = (data[k] for k in ("k", "v", "q", "query_positions"))
                if (positions.tolist() != meta["query_positions"] or kw.shape != vw.shape
                        or qw.shape != (4, 12, WIDTH)):
                    raise ValueError(f"trace shapes or positions differ in {prompt}, layer {layer}")
                stop = int(max(positions))
                for group in range(2):
                    values = expand_bf16(np.ascontiguousarray(vw[:stop + 1, group]))
                    keys = expand_bf16(np.ascontiguousarray(kw[:stop + 1, group]))
                    # Append-time raw prefix norm endpoints and chronological
                    # sealed headers. Each historical row is encoded independently.
                    norms = tuple(np.maximum.accumulate(x) for x in norm_bounds(values))
                    packed = {c: codec.encode(values[:stop], cfg) for c, cfg in choices.items()}
                    headers = {c: seal(values[:stop], codec.decode(packed[c], cfg))
                               for c, cfg in choices.items()}

                    def read_values(payload, first, last):
                        if payload == "raw":
                            return values[first:last]
                        return codec.decode(packed[payload][first:last], choices[payload])

                    for slot in (0, 3):
                        count = int(positions[slot])
                        key = cohort, meta["workload"], prompt, str(layer), str(count), str(group)
                        query = expand_bf16(qw[slot, 6 * group:6 * (group + 1)])
                        directed = layer == 13 and slot == group == 0
                        row = group_ledger(query, keys[:count + 1], values[:count + 1], norms[0][count], count,
                                           headers, read_values, controls[key], directed)
                        rows.append(row)
    if len({tuple(row[k] for k in IDENTITY) for row in rows}) != 48:
        raise ValueError("expected 48 distinct matched groups")
    return rows


def summarize(rows):
    def panel(entries):
        result = {}
        for name in entries[0]["methods"]:
            methods = [r["methods"][name] for r in entries]
            global_methods = [r["global_spectral"][name.split("/")[0]] for r in entries]

            def shares(field, group):
                return sorted(m[field] / r["dense_bytes"] for m, r in zip(group, entries, strict=True))

            rank = ceil(.95 * len(entries)) - 1
            backing = shares("backing_bytes", methods)
            global_backing = shares("backing_bytes", global_methods)
            mean = sum(backing) / len(entries)
            global_mean = sum(global_backing) / len(entries)
            result[name] = {
                "groups": len(entries), "at_half": sum(x <= .5 for x in backing),
                "p95_backing": backing[rank], "p95_aligned": shares("aligned_backing_bytes", methods)[rank],
                "global_p95_backing": global_backing[rank],
                "mean_backing": mean, "global_mean_backing": global_mean,
                "fraction_of_global_mean_savings": (1. - mean) / (1. - global_mean),
                "max_upper": max(m["upper"] for m in methods), "max_numeric_upper": max(m["numeric_upper"] for m in methods),
                "directed_groups": sum(m["directed_upper"] is not None for m in methods),
            }
        return result
    return {"all": panel(rows), "floor_above_0.8": panel([r for r in rows if r["retention_floor"] > .8])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path, help="original cohort trace root")
    parser.add_argument("follow_up", type=Path, help="follow-up cohort trace root")
    parser.add_argument("library", type=Path, help="compiled short-code native library")
    parser.add_argument("choices", type=Path, help="frozen choices JSON or the short-code calibration ledger")
    parser.add_argument("output", type=Path, help="48-group JSONL output")
    parser.add_argument("--baseline", type=Path, default=Path(__file__).resolve().parents[1]
                        / "artifacts" / "kv_decoder_page_value_residuals_groups_16k.jsonl.gz",
                        help="matched global spectral-policy ledger")
    args = parser.parse_args()
    rows = replay(args)
    args.output.write_text("".join(json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n" for r in rows),
                           encoding="utf-8")
    print(json.dumps(summarize(rows), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
