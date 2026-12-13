"""Separate cold construction, arriving raw rows and later publications.

The twelve detailed carried calls are kept together in one compressed file.
Supplying a fresh --scheduled nested replay checks complete JSON equality.
"""
from argparse import ArgumentParser
from hashlib import sha256
import gzip
import json
from pathlib import Path

from aggregate import BANK, CASES, CHECKPOINTS, EVIDENCE, SIZES, stream


def nested_details():
    data = gzip.decompress((EVIDENCE/"nested-details.json.gz").read_bytes())
    source = json.loads((EVIDENCE/"nested.json").read_bytes())["archive_sha256"]
    walk = list(map(json.loads, stream(EVIDENCE/"walk", "nested-0-1152").splitlines()))
    records = json.loads(data)
    assert len(records) == 12 and len(walk) == 1152
    final = records["nested-65536-383.json"]
    for j, n in enumerate(SIZES):
        paired = stream(EVIDENCE/"source", f"nested-source-{384*j}-{384*j+384}").splitlines()
        for off in CHECKPOINTS:
            item = records[f"nested-{n}-{off}.json"]
            a, b, obs = (item[k] for k in ("reader", "split", "population"))
            row, ref = walk[384*j+off], json.loads(paired[off])
            assert item["case"] == "nested" and item["offset"] == off
            assert item["layer_sha256"] == source and item["bank_sha256"] == BANK
            count = 1+(row["pool"]-walk[0]["pool"])//128
            assert item["writer"]["seals"] == final["writer"]["seals"][:count]
            assert b["publication"] == final["split"]["publication"][:count]
            assert a["visible"] == row["visible"] and a["phase"] == row["phase"]
            assert a["seed"] == ref["seed"] and a["issued"] == row["issued"]
            assert row["levels"] == "/".join("-" if i is None else str(i) for i in a["stops"])
            assert a["traffic"]["address_sha256"] == ref["address_sha256"]
            assert sha256(json.dumps(a["attempts"], sort_keys=True).encode()).hexdigest() == ref["trace_sha256"]
            assert sha256(bytes.fromhex("".join(a["output_hex"]))).hexdigest() == row["output_sha256"]
            assert a["output_sha256"] == row["output_sha256"] and a["random"]["random_bits"] == row["random_bits"]
            assert obs["complete_mark_sha256"] == row["mark_sha256"] and obs["verified_output_words"] == 512
            assert max(obs["realized_rms_upper"]) == row["error"] and max(a["rms_upper"]) == row["guard"]
            for k in ("K_B", "V_B", "norm_B", "joint_B"):
                assert a["traffic"][k] == row[k] and b[k] == row["split_"+k]
    return records


def breakdown(case, first, final, life):
    dyadic = final["writer"]["seals"]
    split = final["split"]["publication"]
    assert dyadic[:1] == first["writer"]["seals"] and split[:1] == first["split"]["publication"]
    assert len(dyadic) == len(split) == life["seals"]
    for j, (a, b) in enumerate(zip(dyadic, split)):
        assert a["pool"] == b["pool"] == life["cold_sealed"]+128*j
        assert a["visible"] == (life["cold_visible"] if not j else a["pool"]+64)
        assert a["old_pool"] == (0 if not j else a["pool"]-128)
        assert b["new_rows"] == a["pool"]-a["old_pool"]
        assert a["norm_read_B"] == 128*bool(j)
        assert a["norm_write_B"] == b["common_norm_write_B"] == 128
        assert a["calibration_read_B"] == 33024 + 2688*life["phases"]
        assert a["calibration_write_B"] == (0 if j else a["calibration_read_B"])
        assert a["prefix_write_B"] == 64*b["new_rows"] and a["rebuild_K_B"] == 0

    def dyadic_seal(a):
        return sum(v for k, v in a.items() if k.endswith(("_read_B", "_write_B")))

    def split_seal(b, j):
        return b["directory_old_read_B"] + b["fused_K_write_B"] + 128*(1+bool(j))

    cold, sealed = life["cold_visible"], life["cold_sealed"]
    a0 = cold*512 + dyadic_seal(dyadic[0])
    b0 = (2*cold-sealed)*256 + split_seal(split[0], 0)
    assert a0 == first["writer"]["fused_B"]
    raw = 512*life["appended_after_cold"]
    a1 = sum(dyadic_seal(row) for row in dyadic[1:])
    b1 = sum(split_seal(row, j) for j, row in enumerate(split) if j)
    assert a0 + raw + a1 == life["writer_fused_B"] == final["writer"]["fused_B"]
    assert b0 + raw + b1 == life["split_writer_fused_B"]
    return [case, a0, b0, raw, a1, b1]


def prices(life):
    carried = nested_details()
    result = []
    for case in (*CASES, "nested"):
        if case == "nested":
            first, final = carried["nested-16384-0.json"], carried["nested-65536-383.json"]
        else:
            first, final = (json.loads((EVIDENCE/f"{case}-{i}.json").read_bytes()) for i in (0, 383))
        result.append(breakdown(case, first, final, life[case]))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("replay", nargs="?", type=Path)
    args = p.parse_args()
    if args.replay:
        for name, receipt in nested_details().items():
            assert receipt == json.loads((args.replay/name).read_bytes()), name
        print("matched all 12 scheduled nested receipts")
    budget = json.loads((EVIDENCE/"walk/summary.json").read_bytes())["lifecycle"]
    print("history, cold, cold split, raw appends, later seals, later split seals")
    for row in prices(budget):
        print(*row)
