"""Check frozen timing receipts against their preregistered panel and protocol."""

import argparse
import gzip
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path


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


def check_path(trace, error, budget, parallel):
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
    if (not len(set(tiles)) == len(tiles) <= budget or min(tiles, default=0) < 0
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


def verify(path, manifest, protocol, layers):
    run, rows = read_receipt(path)
    expected = expected_cases(manifest, protocol, layers)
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
                check_path(trace, head_error, budget, True)
        else:
            for arm in ("fixed", "sequential", "refresh"):
                check_path(row[arm], error[arm], budget, arm == "fixed")
    return {"cases": len(rows), "heads_per_case": 12 if layers else 6,
            "fixed_max_directed_normalized_error": max_error}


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
    result = {"groups": verify(args.groups, manifest, protocol, False),
              "layers": verify(args.layers, manifest, protocol, True)}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
