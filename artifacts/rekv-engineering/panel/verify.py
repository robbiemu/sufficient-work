"""Check frozen timing receipts against their preregistered panel and protocol."""

import argparse
import gzip
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re


PASS = 0.04999999701976776


def read_receipt(path):
    loader = gzip.open if path.suffix == ".gz" else open
    with loader(path, "rt", encoding="utf-8") as stream:
        return json.loads(next(stream))["run"], [json.loads(line) for line in stream]


def expected_cases(manifest, protocol, layers):
    groups = ["both"] if layers else protocol["kv_groups"]
    return {
        (prompt["id"], layer, group, offset): (
            prompt["workload"], prompt["query_positions"][offset],
            prompt["layer_file_sha256"][f"layer_{layer:02d}.npz"])
        for prompt in manifest["prompts"]
        for layer in protocol["layers"]
        for group in groups
        for offset in protocol["offsets"]
    }


def check_path(trace, error, budget, parallel, *, sealed_tiles):
    pressure = trace["pressure"]
    former = trace["compact_pressure"]
    if len(pressure) != 6 or len(former) != 6 or len(error) != 6:
        raise ValueError("expected six independent head certificates")
    if any(p is None or not 0 <= e <= p <= PASS for e, p in zip(error, pressure)):
        raise ValueError("a returned head exceeds its recorded certified pressure")
    failed = [i for i, p in enumerate(former) if p is None or not 0 <= p <= PASS]
    if trace["fallback_heads"] != len(failed):
        raise ValueError("fallback counts do not match the compact pressures")
    if any(pressure[i] not in (0., 1. / 128., 5. / 128.) for i in failed):
        raise ValueError("unsupported dense completion pressure")
    tiles = trace["selected_tiles"]
    if any(type(tile) is not int or not 0 <= tile < sealed_tiles for tile in tiles):
        raise ValueError("restore tile index lies outside the sealed prefix")
    if (not len(set(tiles)) == len(tiles) <= budget
            or not 1 <= trace["checks"] <= budget + 1):
        raise ValueError("invalid restore list or checkpoint count")
    if parallel and trace["checks"] != 1 + bool(tiles):
        raise ValueError("the fixed path must use a single restoration wave")


def check_timing(row, arms, repeats):
    if set(row["latency"]) != {"warm", "after_scrub"}:
        raise ValueError("missing cache condition")
    if len(row["arm_order"]) != repeats or any(
            set(order) != arms or len(order) != len(arms) for order in row["arm_order"]):
        raise ValueError("timing repetitions do not contain each matched arm once")
    for mode in row["latency"].values():
        if set(mode) != arms:
            raise ValueError("missing latency arm")
        for time in mode.values():
            for metric in ("event_us", "wall_us"):
                if len(time[metric]) != repeats or any(not isfinite(x) or x <= 0 for x in time[metric]):
                    raise ValueError("invalid paired latency sample")


def check_output_digests(digests, arms, layers):
    if (not isinstance(digests, dict) or set(digests) != arms
            or any(not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None
                   for digest in digests.values())):
        raise ValueError("expected one SHA-256 output digest for each matched arm")
    if not layers and digests["flash"] != digests["packed_flash"]:
        raise ValueError("lossless packed Flash output digest differs from native Flash")


def verify(path, manifest, protocol, layers, *, receipt=None):
    run, rows = read_receipt(path) if receipt is None else receipt
    expected = expected_cases(manifest, protocol, layers)
    sealed_tiles = {prompt["id"]: prompt["prefill_length"] // 128 for prompt in manifest["prompts"]}
    for name, want in (
        ("manifest_sha256", protocol["capture_manifest_sha256"]),
        ("restoration_budget", protocol["restoration_budget_tiles"]),
        ("fixed_schedule", "parallel"), ("repeats", protocol["repeats"]),
        ("warmup", protocol["warmup"]), ("cache_scrub_mib", 64),
        ("slope_and_wider_guard", True), ("projected_reciprocal", True),
        ("checked_scalar_cuda_fallback", True),
        ("append" if layers else "append_last_bf16_pair", True),
        ("control_tile_rows", 64), ("raw_tile_rows", 128),
    ):
        if run.get(name) != want:
            raise ValueError(f"{path} differs from the frozen protocol at {name}")
    if ((not layers or "packed_exact_exponent_bits" in run)
            and run.get("packed_exact_exponent_bits") != 3):
        raise ValueError(f"{path} differs from the frozen protocol at packed_exact_exponent_bits")
    arms = {"fixed", "flash", "split_raw", "packed_fused", "packed_flash", "checked_dense"}
    if not layers:
        if not (run["live_score_refresh"] and run["conditional_graph"] and run["case_limit"] is None):
            raise ValueError("missing full sequential and refreshed-order controls")
        arms |= {"sequential", "refresh"}
    expected_count = protocol["two_group_layer_cases" if layers else "group_cases"]
    if len(rows) != len(expected) or len(rows) != expected_count:
        raise ValueError("incomplete panel")
    max_error = 0.
    for row in rows:
        case = tuple(row[k] for k in ("prompt", "layer", "group", "offset"))
        provenance = (row["workload"], row["position"], row["capture_file_sha256"])
        if expected.pop(case, None) != provenance:
            raise ValueError(f"invalid, unpinned or duplicate case {case}")
        sealed = sealed_tiles[row["prompt"]]
        if "directory_kv_bytes" in row and row["directory_kv_bytes"]["sealed_tiles"] != sealed:
            raise ValueError(f"recorded sealed tile count disagrees with the manifest for {case}")
        if not layers or "output_sha256_le_u16" in row:
            check_output_digests(row.get("output_sha256_le_u16"), arms, layers)
        check_timing(row, arms, protocol["repeats"])
        error = row["directed_normalized_error"]
        if set(error) != arms or any(
                len(e) != (12 if layers else 6) or any(not 0 <= x <= .05 for x in e)
                for e in error.values()):
            raise ValueError("unverified head in one or more comparison arms")
        max_error = max(max_error, max(error["fixed"]))
        budget = protocol["restoration_budget_tiles"]
        if layers:
            if len(row["fixed"]) != 2:
                raise ValueError("missing one of the two layer-group traces")
            for trace, head_error in zip(row["fixed"], (error["fixed"][:6], error["fixed"][6:])):
                check_path(trace, head_error, budget, True, sealed_tiles=sealed)
        else:
            for arm in ("fixed", "sequential", "refresh"):
                check_path(row[arm], error[arm], budget, arm == "fixed", sealed_tiles=sealed)
    return {"cases": len(rows), "heads_per_case": 12 if layers else 6,
            "fixed_max_directed_normalized_error": max_error}


def check_layer_agreement(groups, layers, kv_groups):
    by_case = {
        (row["prompt"], row["layer"], row["group"], row["offset"]): row for row in groups
    }
    for layer in layers:
        layer_error = layer["directed_normalized_error"]["fixed"]
        for i, group in enumerate(kv_groups):
            case = layer["prompt"], layer["layer"], group, layer["offset"]
            group_row = by_case[case]
            if (layer["fixed"][i] != group_row["fixed"]
                    or layer_error[6 * i:6 * (i + 1)] != group_row["directed_normalized_error"]["fixed"]):
                raise ValueError(f"group and layer fixed-path receipts disagree for {case}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", type=Path)
    parser.add_argument("layers", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    protocol = json.loads((here / "protocol.json").read_bytes())
    raw = (here / "pins/manifest.json").read_bytes()
    if sha256(raw).hexdigest() != protocol["capture_manifest_sha256"]:
        raise ValueError("the captured panel manifest changed")
    repo = here.parents[2]
    for name, digest in protocol["sources_sha256"].items():
        if sha256((repo / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"the frozen source changed after validation at {name}")
    manifest = json.loads(raw)
    groups, layers = read_receipt(args.groups), read_receipt(args.layers)
    result = {"groups": verify(args.groups, manifest, protocol, False, receipt=groups),
              "layers": verify(args.layers, manifest, protocol, True, receipt=layers)}
    check_layer_agreement(groups[1], layers[1], protocol["kv_groups"])
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
