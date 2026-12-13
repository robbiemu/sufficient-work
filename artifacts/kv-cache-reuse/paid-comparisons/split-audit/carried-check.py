"""Reprice the carried K4f receipts from archived calls and per-seal events.

Run with assertions from the repository root. No replay or ledger imports.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

BASE = Path("artifacts/kv-cache-reuse")
PILOT = BASE / "rolling-pilots/length-scaled-regions"
OLD = PILOT / "dyadic/evidence"
SHORT = PILOT / "paid-query/evidence"
PAID = BASE / "paid-comparisons"
ARMS = ("candidate_original", "candidate_packed", "split_original", "split_packed")
LENGTHS = (16384, 32768, 65536)


def read(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    if ".jsonl" in path.name:
        return [json.loads(line) for line in data.splitlines()]
    return json.loads(data)


def prices(row):
    return [row["joint_plus_source_B"][a] for a in ARMS]


def writer(live, primary, alias):
    """Check all 12 writer prefixes and add the individual recorded transfers."""
    details = read(OLD / "nested-details.json.gz")
    end = details["nested-65536-383.json"]
    seals, pubs = end["writer"]["seals"], end["split"]["publication"]
    for j, length in enumerate(LENGTHS):
        for i in (0, 127, 255, 383):
            d = details[f"nested-{length}-{i}.json"]
            r = primary[384*j+i]
            m = r["pool"]
            count = m//128 - 123
            assert d["writer"]["seals"] == seals[:count]
            assert d["split"]["publication"] == pubs[:count]
            assert m == seals[count-1]["pool"] == pubs[count-1]["pool"]
            assert r["tape_sha256"] == d["population"]["complete_mark_sha256"]
            assert d["reader"]["call_risk"] == "1/20"
            words = bytes.fromhex("".join(d["reader"]["output_hex"]))
            assert len(words) == 2048 and sha256(words).hexdigest() == r["output_sha256"]
            for key in ("first_entry_sha256", "first_heavy_entry_sha256", "V_B"):
                assert r[key] == d["split"][key]
    pools = list(range(15872, 65409, 128))
    packets = live["split_packets"]
    for seq in (seals, pubs, packets):
        assert [item["pool"] for item in seq] == pools
    assert [s["visible"] for s in seals] == [15937] + [m+64 for m in pools[1:]]
    gaps = [sum(lo < s["visible"] < hi for s in seals) for lo, hi in ((16320, 32321), (32704, 65089))]
    assert gaps == [125, 253]
    assert [(s["pool"], s["old_node_read_B"]) for s in seals if s["combine"]] == [(16384, 780288)]
    assert not any(s["rebuild"] for s in seals)
    n = primary[-1]["visible"]
    writes = sum(v for s in seals for k, v in s.items() if k.endswith(("_write_B", "_read_B")))
    a = 512*n + writes
    b = 256*(2*n-pools[0]) + 128*(len(pubs)-1)
    b += sum(s["common_norm_write_B"] + s["fused_K_write_B"] + s["directory_old_read_B"] for s in pubs)
    assert a == end["writer"]["fused_B"]
    # The short companion persists past the width change. Both builders
    # read a source line and update one directory at every publication.
    short = alias["extents"]
    assert [e["pool"] for e in short] == pools[:4]
    extra_a = sum(e["segment_B"] for e in short) + 36*pools[3] + 4*33024
    extra_a += sum(s["ball_write_B"] for s in seals[:4]) + (4*3-1)*128
    extra_b = sum(s["packet_B"] for s in packets) + 36*pools[-1] + (3*len(packets)-1)*128
    fused = [a, a+extra_a, b, b+extra_b]
    assert sum(s["unfused_new_K_B"] + s["unfused_new_V_B"] for s in seals) == 512*pools[-1]
    print("Carried seals", len(pools), "in gaps", gaps, "fused writer bytes", fused)
    return fused


def direct(nested, live):
    """Check the archived FP32 vectors against the full original operands."""
    import numpy as np

    src = nested / "nested.npz"
    assert sha256(src.read_bytes()).hexdigest() == live["source_sha256"]
    with np.load(src, allow_pickle=False) as f:
        q, k, v = [(f[name].astype("<u4") << 16).view("<f4").astype(float) for name in ("q", "k", "v")]
    checkpoints = read(OLD / "nested-details.json.gz")
    peak = 0.
    for j, length in enumerate(LENGTHS):
        for offset in (0, 127, 255, 383):
            d = checkpoints[f"nested-{length}-{offset}.json"]
            n = length - 447 + offset
            scores = np.einsum("hd,nd->hn", q[j, offset], k[:n])
            weights = np.exp((scores - scores.max(axis=1, keepdims=True)) / np.sqrt(128.))
            p = weights / weights.sum(axis=1, keepdims=True)
            words = bytes.fromhex("".join(d["reader"]["output_hex"]))
            x = np.frombuffer(words, dtype="<f4").reshape(4, 128)
            rms = np.sqrt(p @ np.square(v[:n]).sum(axis=1))
            errors = np.linalg.norm(x - p @ v[:n], axis=1)/rms
            assert np.all(errors <= d["population"]["realized_rms_upper"])
            peak = max(peak, errors.max())
    print("Largest direct error ratio among 48 checkpoint vectors", peak)


def main(spots, nested):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    live = read(PAID / "evidence/nested.json.gz")
    assert live["source_sha256"] == read(OLD / "nested.json")["archive_sha256"]
    history = read(OLD / "walk/nested-0-1152.jsonl.gz")
    primary = live["schedules"]["0"]["rows"]
    alias = read(SHORT / "packed/nested.json.gz")
    fused = writer(live, primary, alias)
    split = {}
    size = 128
    for s in live["split_packets"]:
        size += s["packet_B"]
        assert size == s["read_B"] == 36*s["pool"]-52480
        split[s["pool"]] = size
    assert all(e["original_B"] - e["read_B"] == 55808 for e in alias["extents"])
    assert set(live["schedules"]) == {"0", "1", "2"}
    for draw, expected in (("0", [22400, 148224, 135552]), ("1", [39040]), ("2", [59648])):
        run = live["schedules"][draw]
        assert len(run["rows"]) == len(expected)*384
        for w, gap in enumerate(expected):
            rows = run["rows"][384*w:384*(w+1)]
            if draw != "0":
                old = read(SHORT / f"redraw/nested-{draw}.jsonl.gz")
                packed = read(SHORT / f"redraw-packed/nested-{draw}.jsonl.gz")
            elif w == 0:
                old, packed = read(SHORT / "short/nested.jsonl.gz"), alias["live"]
            else:
                old = read(OLD / f"source/nested-source-{384*w}-{384*(w+1)}.jsonl.gz")
            for i, (r, s) in enumerate(zip(rows, old, strict=True)):
                n = LENGTHS[w] - 447 + i
                m = 128*((n-64)//128)
                assert (r["offset"], r["visible"], r["pool"], r["nominal"]) == (i, n, m, LENGTHS[w])
                assert r["norm_B"] == 128 and r["issued"] == bool(s["issued"]) == all(x is not None for x in r["stops"])
                if draw != "0":
                    assert s["seed"] == 4002000000 + int(draw)*100000 + n
                    assert r["stops"] == s["stops"] and r["guard"] == s["guard"]
                    base = s["split"]
                else:
                    h = history[384*w+i]
                    assert r["tape_sha256"] == h["mark_sha256"] and r["output_sha256"] == h["output_sha256"]
                    assert r["guard"] == h["guard"] and r["reached"] == h["reached"]
                    assert r["stops"] == [int(x) if x != "-" else None for x in h["levels"].split("/")]
                    base = h["split_joint_B"]
                if w == 0:
                    t = packed[i]
                    assert t["output"] == s["output"] == r["output_sha256"]
                    assert t["tape"] == s["tape"] == r["tape_sha256"]
                    assert s["checks"] == t["checks"] == r["reached"]
                    assert t["priced"] == s["priced"]-55808
                    joint, bits = s["joint"], s["bits"]
                else:
                    bits = ((s["gap_bits"] + s["mark_bits"] + 63)//64)*64
                    joint = h["joint_B"]
                assert r["source_bits"] == bits and 0 <= r["guard"] <= .05
                original = joint + ((bits+1023)//1024)*128
                assert prices(r) == [original, original-(55808 if not w else 0), base, base-36*m+split[m]]
                assert sum(r["split_terms_B"].values()) + r["V_B"] == prices(r)[3]
            tails = [sorted(prices(r)[k] for r in rows)[364] for k in range(4)]
            stats = run["windows"][str(LENGTHS[w])]
            assert dict(zip(ARMS, tails)) == stats["p95_B"] and tails[3]-tails[1] == gap
            print("Draw", draw, LENGTHS[w], "p95", tails, "dense", [r["offset"] for r in rows if not r["issued"]])

    totals = [sum(prices(r)[k] + 128 for r in primary) for k in range(4)]
    ledger = live["primary"]["lifecycle"]
    for model, increment in (("fused_B", 0), ("unfused_B", 65408*512)):
        for k, a in enumerate(ARMS):
            assert ledger["writer_"+model][a] == fused[k]+increment
            assert ledger[model][a] == fused[k]+increment+totals[k]
    assert [i for i, r in enumerate(primary) if not r["issued"]] == [79, 93, 335, 357, 479]
    assert all(h["reason"] == "grid exhaustion" for h in history if not h["issued"])
    gains = [prices(r)[3]-prices(r)[1] for r in primary]
    issued = sum(g for g, r in zip(gains, primary) if r["issued"])
    assert (issued, sum(gains)-issued, fused[1]-fused[3]) == (163826560, -11625344, 20255616)
    assert sum(g > 0 for g in gains) == 1109 and [i for i, g in enumerate(gains) if not g] == [813]
    print("Net saving", sum(gains)-fused[1]+fused[3])
    if nested:
        direct(nested, live)
    if spots:
        trial = read(spots / "nested.json")
        assert trial["split_packets"] == live["split_packets"]
        for draw, data in live["schedules"].items():
            assert trial["schedules"][draw]["rows"] == [r for r in data["rows"] if r["offset"] in (45, 95)]
        print("Matched ten partial replay calls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spots", type=Path)
    parser.add_argument("--nested", type=Path)
    args = parser.parse_args()
    main(args.spots, args.nested)
