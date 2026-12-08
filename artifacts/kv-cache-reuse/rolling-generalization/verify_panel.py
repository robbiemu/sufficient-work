"""Check frozen coverage and reprice every held-out receipt from its wire ledger."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

LINE = 128
RAW_ROW = 256
STRIDES = {"plain": 768, "centroid": 1024, "spectral": 784}


def align(length):
    return -(-length // LINE) * LINE


def prices(wire, arm):
    if arm == "complete":
        return [min(a, b + c, d) for a, b, c, d in wire["values"]]
    return [b + c for _, b, c, _ in wire["values"]]


def layout(wire, arm, pages, visible):
    stride = 0 if arm == "complete" else STRIDES[arm.split("-")[0]]
    stride_in_directory = 8 if arm == "complete" else 16
    return dict(
        tail=(visible - pages * LINE) * RAW_ROW,
        key_dir=align(32 + 8 * (pages + 1)),
        value_dir=align(32 + stride_in_directory * (pages + 1)),
        keys=sum(wire["keys"][:pages]),
        values=sum(prices(wire, arm)[:pages]),
        cert=align(stride * pages),
        stride=stride,
    )


def cost(wire, row, old_pages, arm):
    pages = row["pages"]
    visible = row["position"] + 1
    measured = row["arms"][arm]
    planned = layout(wire, arm, pages, visible)
    prior = layout(wire, arm, old_pages, visible)
    tentative = dict(append_raw_pair_write=2 * RAW_ROW) if row["offset"] else {}
    if pages != old_pages:
        old_certificate = old_pages * planned["stride"]
        tentative.update(
            seal_raw_pair_read=2 * RAW_ROW * LINE * (pages - old_pages),
            seal_key_data_write=planned["keys"] - prior["keys"],
            seal_value_data_write=planned["values"] - prior["values"],
            seal_key_directory_write=planned["key_dir"],
            seal_value_directory_write=planned["value_dir"],
            seal_static_write=planned["cert"] - old_certificate//LINE*LINE,
        )
        if old_pages:
            tentative["seal_directory_read"] = planned["key_dir"] + planned["value_dir"]
        else:
            tentative["cold_raw_tail_write"] = 2 * planned["tail"]
        if old_certificate % LINE:
            tentative["seal_certificate_boundary_read"] = LINE

    mask = int.from_bytes(bytes.fromhex(measured["mask_hex"] or ""), "little")
    assert mask >> pages == 0
    omitted = sum(v[2] for i, v in enumerate(wire["values"][:pages]) if mask & (1 << i))
    assert measured["omitted_refinements"] == mask.bit_count()
    assert measured["eligible_refinements"] == sum(v[2] > 0 for v in wire["values"][:pages])
    assert measured["omitted_B"] == omitted
    tentative.update(
        key_read=planned["key_dir"] + planned["keys"] + planned["tail"],
        value_read=planned["value_dir"] + planned["values"] + planned["tail"] - omitted,
        fallback_read=0,
    )
    if arm != "complete":
        tentative["certificate_read"] = planned["cert"]

    assert measured["bytes"] == sum(measured["bill"].values())
    if measured["fallback"] or measured["terminal_uncertified"]:
        tentative["fallback_read"] = measured["bill"]["fallback_read"]
        if arm == "complete":
            tentative["key_read"] = measured["bill"]["key_read"]
            tentative["value_read"] = measured["bill"]["value_read"]
    assert measured["bill"] == tentative, (arm, row["offset"], measured["bill"], tentative)
    live = sum(planned[name] for name in ("key_dir", "keys", "value_dir", "values", "cert")) + 2*planned["tail"]
    assert measured["capacity_B"] == live


def check_group_coverage(data, policy):
    label = f'{data["case"]} layer {data["layer"]}'
    group_ids = range(data["groups"])
    wire_ids = [wire["group"] for wire in data["wire"]]
    if (
        len(wire_ids) != len(group_ids)
        or any(type(group) is not int for group in wire_ids)
        or set(wire_ids) != set(group_ids)
    ):
        raise ValueError(f"{label}: wire group IDs must cover {group_ids} exactly once, got {wire_ids}")

    schedule = {(group, offset) for group in group_ids for offset in data["offsets"]}
    expected_arms = {"complete", policy}
    rows = {}
    for row in data["rows"]:
        group, offset = row["group"], row["offset"]
        identity = group, offset
        if type(group) is not int or type(offset) is not int or identity not in schedule:
            raise ValueError(f"{label}: unexpected row identity {identity}")
        if identity in rows:
            raise ValueError(f"{label}: duplicate row identity {identity}")
        if not isinstance(row["arms"], dict) or row["arms"].keys() != expected_arms:
            raise ValueError(f"{label}: row {identity} must have exactly the arms {sorted(expected_arms)}")
        rows[identity] = row
    if missing := schedule - rows.keys():
        raise ValueError(f"{label}: missing row identities {sorted(missing)}")
    return rows


def validate(freeze, captures, receipts, allow_partial):
    plan = json.loads(freeze.read_bytes())
    cells = {case["id"]: case for case in plan["cells"]}
    manifests = {}
    for file in sorted((captures / "raw").glob("*/*/manifest.json")):
        data = json.loads(file.read_bytes())
        assert data["id"] in cells and data["id"] not in manifests
        wanted = cells[data["id"]]
        assert data["prefill_sha256_le_u32"] == wanted["prefill_sha256_le_u32"]
        positions = list(range(wanted["initial_query_position"], wanted["last_query_position"] + 1))
        assert data["query_positions"] == positions
        assert len(positions) == 384
        manifests[data["id"]] = data, sha256(file.read_bytes()).hexdigest()

    coverage = defaultdict(set)
    counts = Counter()
    phase = Counter()
    for file in sorted(receipts.glob("*.json.gz")):
        with gzip.open(file, "rt", encoding="utf-8") as stream:
            data = json.load(stream)
        case, layer = data["case"], data["layer"]
        assert layer not in coverage[case]
        coverage[case].add(layer)
        manifest, manifest_digest = manifests[case]
        assert data["manifest_sha256"] == manifest_digest
        assert data["capture_sha256"] == manifest["layer_file_sha256"][f"layer_{layer:02d}.npz"]
        assert data["source_sha256"] == plan["reader_sha256"]
        assert data["offsets"] == cells[case]["offsets"]
        assert data["query_positions"] == manifest["query_positions"]
        assert data["arms"] == [plan["policy"]]
        groups, heads = data["groups"], data["sharing_heads"]
        assert groups == manifest["kv_heads"] and heads*groups == manifest["query_heads"]
        assert data["unmeasured_append_B"] == (384 - len(data["offsets"])) * 2*RAW_ROW*groups
        rows = check_group_coverage(data, plan["policy"])
        seal_offsets = cells[case]["seal_offsets"]
        boundaries = [0, *seal_offsets, len(data["query_positions"])]
        for wire in data["wire"]:
            group = wire["group"]
            assert len(wire["capacity_states"]) == len(boundaries)-1
            for state, start, stop in zip(wire["capacity_states"], boundaries, boundaries[1:]):
                last = rows[group, stop-1]
                assert (state["first"], state["last"], state["pages"]) == (start, stop-1, last["pages"])
                exact = {arm: measurement["capacity_B"] for arm, measurement in last["arms"].items()}
                assert state["capacity_at_last"] == exact
            before = 0
            for index in data["offsets"]:
                row = rows[group, index]
                assert row["position"] == data["query_positions"][index]
                assert row["pages"] == (row["position"] + 1 - 64)//LINE
                wanted_phase = "cold" if index == 0 else "seal" if index in seal_offsets else "warm"
                assert row["phase"] == wanted_phase
                phase[wanted_phase] += 1
                counts["group_calls"] += 1
                for arm, measurement in row["arms"].items():
                    cost(wire, row, before, arm)
                    if measurement["terminal_uncertified"]:
                        counts[f"{arm}_terminal"] += 1
                    else:
                        assert len(measurement["bound"]) == len(measurement["observed"]) == heads
                        assert all(0 <= e <= b <= .05 and math.isfinite(b)
                                   for e,b in zip(measurement["observed"], measurement["bound"], strict=True))
                        counts[f"{arm}_certified_heads"] += heads
                    if measurement["fallback"]:
                        counts[f"{arm}_fallback_group_calls"] += 1
                before = row["pages"]
    if not allow_partial:
        assert manifests.keys() == cells.keys() == coverage.keys()
        for case in cells:
            expected = set(map(int, manifests[case][0]["operand_sha256_le_u16"]))
            assert coverage[case] == expected
    return dict(histories=len(coverage), layer_history_receipts=sum(map(len, coverage.values())),
                instances=dict(counts), group_phases=dict(phase))


def main():
    cli = ArgumentParser(description=__doc__)
    for field in ("freeze", "captures", "receipts", "out"):
        cli.add_argument(field, type=Path)
    cli.add_argument("--allow-partial", action="store_true")
    args = cli.parse_args()
    result = validate(args.freeze, args.captures, args.receipts, args.allow_partial)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
