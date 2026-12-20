"""Run with python3 -B check_pairs.py from the checkout root. No GPU or NumPy required.

This checks recorded bounds and decisions against the timed archive. Recomputing
the dense enclosures requires the pinned Q/K/V captures and paired_gqa.py --audit.
"""
import base64
import gzip
import json
import struct
from hashlib import sha256
from pathlib import Path
from statistics import median

root = Path("artifacts/rekv-engineering")
data = Path("artifacts/kh-sprint-2026-12-19/k")
manifest = (root / "panel/pins/manifest.json").read_bytes()
arms = ("raw_split", "compact")
limit = 0.04999999701976776


def require(ok, item):
    if not ok:
        raise ValueError(item)


def check_case(index, case, walk, audit):
    row = json.loads(walk)
    a = json.loads(audit)
    name, layer, first, stop, digest = case
    for d in (row, a):
        require((d["prompt"], d["layer"], d["first"], d["stop"], d["capture_sha256"]) == case, "case")
    require(sha256(walk).hexdigest() == a["row_sha256"] and a["audit_ns"] > 0, "audit link")
    payload = {arm: base64.b64decode(row["payload_b64"][arm], validate=True) for arm in arms}
    for i, arm in enumerate(arms):
        require(len(payload[arm]) == 196608 + i * 16384, "payload length")
        require(all(w & 0x7f80 != 0x7f80 for w, in struct.iter_unpack("<H", payload[arm][:196608])), "BF16")
    expected = [(r, arm) for r in range(-1, 8) for arm in (arms if (index + r) % 2 == 0 else arms[::-1])]
    require([(s["repeat"], s["arm"]) for s in row["samples"]] == expected, "arm order")
    for s in row["samples"]:
        times = [s[k] for k in ("install_ns", "capture_warm_ns", "walk_ns")]
        require(sum(times) == s["total_ns"] and min(times) > 0, "accounting")
        require(sha256(payload[s["arm"]]).hexdigest() == s["sha256"], "timed SHA")
    for matrix, width in ((a["pressure"], 12), (a["need"], 12), (a["upper"]["raw_split"], 12),
                          (a["upper"]["compact"], 12), (a["selected"], 2), (a["checks"], 2)):
        require(len(matrix) == 64 and all(len(row) == width for row in matrix), "audit dimensions")
    seals = [n for n in range(first+1, stop+1) if n % 128 == 0]
    require(seals == a["seals"] and stop == first + 64, "seals")
    trace = struct.iter_unpack("<32f", payload["compact"][196608:])
    fallback, opened, pressure, raw, compact = [], 0, [], [], []
    for j, n in enumerate(range(first+1, stop+1)):
        both = next(trace), next(trace)
        dense = sum(sum(t[6:12]) for t in both)
        repairs = sum(x >= 0 for t in both for x in t[12:20])
        for g, t in enumerate(both):
            ids = t[12:20]
            wave = ids != (-1,)*8
            require(not wave or (len(set(ids)) == 8 and all(i.is_integer() and 0 <= i < n//128 for i in ids)), "tile IDs")
            require(t[20:24] == (1+wave, n, n//128, 0) and t[30:] == (dense, repairs), "telemetry")
            require(list(ids) == a["selected"][j][g] and t[20] == a["checks"][j][g], "repair audit")
            opened += 8*wave
            for k in range(6):
                h, p, need, prior = 6*g+k, t[k], t[6+k], t[24+k]
                require(need == (not 0 <= prior <= limit) and p == (1/128 if need else prior), "completion")
                require(need == a["need"][j][h] and p == a["pressure"][j][h], "pressure audit")
                if need:
                    fallback.append((n, h))
                pressure.append(p)
                raw.append(a["upper"]["raw_split"][j][h])
                compact.append(a["upper"]["compact"][j][h])
                require(0 <= compact[-1] <= p <= limit and 0 <= raw[-1] <= limit, "bound")
    n, h = fallback[0] if fallback else ((seals or [stop])[0], 0)
    spot = a["exact_spot"]
    require((n, h) == (spot["rows"], spot["head"]) and 0 <= spot["raw_split"] <= limit
            and 0 <= spot["compact"] <= a["pressure"][n-first-1][h], "exact spot")
    return row["samples"], len(fallback), opened, 2*len(seals), max(pressure), max(raw), max(compact), a["audit_ns"]


def paired(samples, field, first=None):
    ratios = []
    for i in range(2, 18, 2):
        if first is None or samples[i]["arm"] == first:
            pair = {s["arm"]: s[field] for s in samples[i:i+2]}
            ratios.append(pair["compact"] / pair["raw_split"])
    return median(ratios)


results = []
with gzip.open(data / "walks.jsonl.gz") as walks, gzip.open(data / "audit.jsonl.gz") as audits:
    run = json.loads(next(walks))["run"]
    require(run == json.loads(next(audits))["run"] and run["repeats"] == 8 and not run["smoke"], "header")
    require(sha256(manifest).hexdigest() == run["manifest"], "manifest")
    require(run["manifest"] == "dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b", "panel pin")
    sources = json.dumps(run["sources"], sort_keys=True).encode()
    require(sha256(sources).hexdigest() == "d5a0a041318c3bfc9a5466439a4acc2511706bf1d63652b6875d7dd3c9478463",
            "source list")
    for filename, digest in run["sources"].items():
        require(sha256((root / "serving" / filename).read_bytes()).hexdigest() == digest, filename)
    panel = json.loads(manifest)
    print("prompt layer walk_ratio total_ratio dense_heads repair_tiles promotions")
    for prompt in panel["prompts"]:
        for layer in panel["layers"]:
            case = (prompt["id"], layer, prompt["prefill_length"], prompt["rows"],
                    prompt["layer_file_sha256"][f"layer_{layer:02}.npz"])
            require(prompt["query_positions"] == list(range(case[2], case[3])), "prefix")
            result = check_case(len(results), case, next(walks), next(audits))
            print(*case[:2], *(round(paired(result[0], f), 6) for f in ("walk_ns", "total_ns")), *result[1:4])
            results.append(result)
    require(len(results) == 16 and not walks.read(1) and not audits.read(1), "coverage")
for field in ("walk_ns", "total_ns"):
    for order in (None, *arms):
        ratios = [paired(result[0], field, order) for result in results]
        print(field, order or "both", median(ratios), sum(r < 1 for r in ratios), "/", len(ratios))
samples, fallback, tiles, seals, pressure, raw, compact, offline = zip(*results)
print("dense heads, repair tiles, promoted tiles", sum(fallback), sum(tiles), sum(seals))
print("max pressure, raw bound, compact bound", max(pressure), max(raw), max(compact))
print("offline seconds", sum(offline)/1e9)

for arm in arms:
    arm_samples = [s for case in samples for s in case if s["arm"] == arm]
    for r, stage in ((True, "priming"), (False, "measured")):
        batch = [s for s in arm_samples if (s["repeat"] == -1) == r]
        print(arm, stage, "summed seconds", sum(s["total_ns"] for s in batch)/1e9)
    live = [s["live_bytes"] for s in arm_samples if s["repeat"] >= 0]
    print(arm, "live_bytes range", min(live), max(live))
