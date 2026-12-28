"""Check the saved two-task loss packets, without a solver or production imports."""
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import pairwise
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median


root = Path("artifacts/tc-overnight")
shared = root / "shared"
tables = shared / "tables"
sketches = shared / "sketches"
# The three consecutive maps use one bank, as do the two expansions.
families = {
    "q_proj": ("qkv", 896, 896),
    "k_proj": ("qkv", 128, 896),
    "v_proj": ("qkv", 128, 896),
    "o_proj": ("o", 896, 896),
    "gate_proj": ("gate_up", 4864, 896),
    "up_proj": ("gate_up", 4864, 896),
    "down_proj": ("down", 896, 4864),
}
layers = [0, 12] + [i for i in range(24) if i not in (0, 12)]
fixed = 4 + 3 * 4 + 4 * 2 + 32


def digest(data):
    return sha256(data).hexdigest()


def space(bits):
    return (bits + 7) // 8


def widths(numbers, signed=False):
    """Common zero bits, then magnitude bits with one sign bit if needed."""
    positions = [abs(x) for x in numbers if x]
    if not positions:
        return 0, 1
    common = min((n ^ (n - 1)).bit_length() for n in positions) - 1
    return common, max(positions).bit_length() - common + int(signed)


def stream(raw, n, w):
    assert w > 0 and len(raw) == space(n * w)
    whole = int.from_bytes(raw, "little")
    values = []
    for _ in range(n):
        whole, next_value = divmod(whole, 2**w)
        values.append(next_value)
    assert whole == 0
    return values


def decode(blob, m, k, g, limit):
    """Return both offsets and every change in common physical units of 2^-532."""
    assert fixed <= len(blob) <= limit
    assert sha256(blob[:-32]).digest() == blob[-32:]
    assert blob[:4] == b"Q4E1"
    assert [int.from_bytes(blob[i:i+4], "big") for i in (4, 8, 12)] == [m, k, g]
    u, w, v, h = [int.from_bytes(blob[i:i+2], "big") for i in (16, 18, 20, 22)]
    at = 24 + space(2 * w)
    a = [x * 2**u for x in stream(blob[24:at], 2, w)]
    b = []
    for code in stream(blob[at:-32], 2 * g, h):
        mag, negative = divmod(code, 2)
        assert mag or not negative
        b.append((-mag if negative else mag) * 2**v)
    assert widths(a) == (u, w) and widths(b, True) == (v, h)
    return a, [x * 2**219 for x in b], (w, h, u-532, v-313)


def tile_costs(rows):
    out = []
    for i in range(0, len(rows), 64):
        block = rows[i:i+64]
        out.append([tuple(map(sum, zip(*(r[j] for r in block)))) for j in range(2)])
    return out


def check_objective(costs, raw, offset, increments, tally):
    rows = costs["rows"]
    tick = costs["gcd"] * 2**(532 + costs["unit"])
    assert type(tick) is int and tick > 0
    tile = tile_costs(rows)
    g = len(tile)
    base = [sum(r[0][j] for r in rows) for j in (0, 1)]
    assert offset == [t * tick for t in base]
    for i, (off, on) in enumerate(tile):
        for j in (0, 1):
            assert offset[j] + increments[2*i+j] == (base[j] - off[j] + on[j]) * tick
    tally["basis"] += 1 + g

    def loss(mask):
        assert 0 <= mask < 2**g
        selected = [pair[(mask >> i) & 1] for i, pair in enumerate(tile)]
        a, b = map(sum, zip(*selected))
        for j, total in enumerate((a, b)):
            exact = offset[j] + sum(d for i, d in enumerate(increments[j::2]) if mask & 2**i)
            assert exact == total * tick
        return b, a

    assert raw["width"] == 64 and raw["blocks"] == g and raw["completed"]
    assert tuple(raw["absmax"]) == loss(0)
    assert tuple(raw["clipped"]) == loss(2**g - 1)
    det, mean = raw["deterministic"], raw["expected"]
    assert len(det) == raw["count"] and len(mean) == raw["mixed_count"]
    assert mean[0] == det[0] and mean[-1] == det[-1]
    for curve in (det, mean):
        for b, a, mask in curve:
            assert loss(int(mask, 16)) == (b, a)
        assert all(b < d and a > c for (b, a, _), (d, c, _) in pairwise(curve))
    lo, hi = det[0][0], det[-1][0]
    first = [min((b, a) for a, b in options) for options in tile]
    last = [min(options) for options in tile]
    assert det[0][:2] == list(map(sum, zip(*first)))
    assert det[-1][:2] == list(map(sum, zip(*last)))[::-1]
    # Both ends of every stored mean segment minimize the same linear objective.
    for (b, a, _), (d, c, _) in pairwise(mean):
        p, q = a-c, d-b
        lower = sum(min(p*y + q*x for x, y in options) for options in tile)
        assert lower == p*b + q*a == p*d + q*c
        tally["supported segments"] += 1

    budgets = [lo-1, lo, Fraction(lo+hi, 2), hi, raw["absmax"][0], raw["clipped"][0]]
    tally["distinct (projection, ceiling) pairs"] += len(set(budgets))
    for B, (ceiling, relaxed, strict) in zip(budgets, raw["probes"], strict=True):
        assert Fraction(ceiling) == B
        if B < lo:
            assert relaxed is None and strict is None
            tally["infeasible"] += 2
            continue
        # Evaluate only the recorded curves. No frontier construction or search over masks.
        i = max(i for i, (b, _, _) in enumerate(det) if b <= B)
        b, a = loss(int(det[i][2], 16))
        assert b <= B and a == Fraction(strict)
        j = max(j for j, (d, _, _) in enumerate(mean) if d <= B)
        d, c = loss(int(mean[j][2], 16))
        if d < B < hi:
            e, f = loss(int(mean[j+1][2], 16))
            r = Fraction(B-d, e-d)
            assert 0 < r < 1 and r*e + (1-r)*d == B
            c = (1-r)*c + r*f
            tally["two-mask"] += 1
        assert d <= B and c == Fraction(relaxed) <= a
        tally["feasible"] += 2
    return tick, tile


def compare_summary(rows, totals):
    banks = {r["bank"]: r["raw"] for r in rows}
    counts = dict(n=len(rows), acquisition_s=fsum(r["acquisition_s"] for r in rows),
                  checked_masks=sum(1+r["g"] for r in rows), queries=12*len(rows),
                  precheck=sum(r["bound"] < r["raw"] for r in rows),
                  unique_raw=sum(banks.values()), distinct_banks=len(banks))
    for key in ("g", "points", "mean_points", "raw", "bound", "sketch", "full", "curve"):
        counts[key] = sum(r[key] for r in rows)
    for key in ("raw", "bound", "full", "curve"):
        counts["less_than_"+key] = sum(r["sketch"] < r[key] for r in rows)
    for key in ("offset_bits", "change_bits", "sketch"):
        v = [r[key] for r in rows]
        counts[key+"_range"] = [min(v), median(v), max(v)]
    assert counts == totals


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
        pin, path = line.split(maxsplit=1)
        assert digest(Path(path).read_bytes()) == pin, path
    report = json.loads((root/"reports/pack.json").read_bytes())
    timing = (root/"reports/pack-clock.json").read_bytes()
    assert digest(timing) == report["clock"] and report["fixed_bytes"] == fixed
    clock = json.loads(timing)
    capture_data = (tables/"capture.json").read_bytes()
    cap = json.loads(capture_data)
    assert len(cap["banks"]) == len(set(cap["banks"].values())) == 96
    scripts = {p: digest((shared/p).read_bytes()) for p in
               ("measure_shared.py", "capture_shared.py", "measurement.py", "frontier.py", "dyadic.py")}
    assert scripts["capture_shared.py"] == cap["capture_sha256"]
    logs = [json.loads(line) for p in sorted(tables.glob("quant*.out")) for line in p.read_bytes().splitlines()]
    results = report["records"]
    assert len(logs) == len(results) == len(clock["packets"]) == len(clock["timings"]) == 168
    assert {p.name for p in sketches.glob("*.q4")} == {f"projection-{i:03}.q4" for i in range(168)}
    tally, codes, original = Counter(), {}, []
    for i, (log, rec) in enumerate(zip(logs, results, strict=True)):
        key = f"projection-{i:03}"
        assert log["file"] == key+".json.gz"
        compressed = (tables/log["file"]).read_bytes()
        assert digest(compressed) == log["sha256"] == rec["archive"]
        raw = gzip.decompress(compressed)
        assert len(compressed) == log["compressed_bytes"] and len(raw) == log["source_bytes"]
        record = json.loads(raw)
        assert i == log["pos"] == rec["pos"] == record["pos"]
        assert record["run"]["capture"] == digest(capture_data)
        assert scripts.items() <= record["run"]["source"].items()
        layer, name = layers[i//7], list(families)[i%7]
        assert layer == rec["layer"] == record["layer"] and name == rec["name"] == record["name"]
        group, m, k = families[name]
        bank = f"b{layer:02}_{group}"
        assert bank == rec["bank"] == record["bank"]
        costs = record["costs"]
        assert codes.setdefault(bank, costs["x_sha256"]) == costs["x_sha256"]
        assert costs["sizes"] == [m, k, 32, 32] and len(costs["rows"]) == m
        assert rec["shape"] == [m,k] and rec["raw"] == 2*32*k*2
        assert record["cost_s"] == rec["acquisition_s"] >= 0
        g, e = (m+63)//64, 2*(k-1).bit_length()
        a, b = 1046 + (32*m-1).bit_length() + e, 517 + e
        bound = fixed + space(2*a) + space(2*g*b)
        assert g == rec["g"] and bound == rec["bound"] < rec["raw"]
        packet = (sketches/(key+".q4")).read_bytes()
        assert digest(packet) == rec["sha256"] == clock["packets"][i]
        offset, increments, fmt = decode(packet, m, k, g, bound)
        assert len(packet) == rec["sketch"]
        assert fmt == tuple(rec[x] for x in ("offset_bits","change_bits","offset_unit","change_unit"))
        assert fmt[0]+fmt[2]+532 <= a and fmt[1]+fmt[3]+313 <= b
        tiled = record["results"]["tiled"]
        tick, tile = check_objective(costs, tiled, offset, increments, tally)
        original.append(tiled)
        pts = tiled["deterministic"]
        assert len(pts) == rec["points"] and len(tiled["expected"]) == rec["mean_points"]
        full = [v*tick for t in tile for choice in t for v in choice]
        curve = [v*tick for x,y,_ in pts for v in (x,y)]
        assert rec["full"] == fixed + space(4*g*widths(full)[1])
        assert rec["curve"] == fixed + space(2*len(pts)*widths(curve)[1]) + space(g*len(pts))
    assert set(codes) == set(cap["banks"])
    for bank in codes:
        entries = [r for r in results if r["bank"] == bank]
        assert sum(r["bound"] for r in entries) < entries[0]["raw"]
    compare_summary(results, report["all"])
    assert set(report["family"]) == set(families)
    for name in families:
        compare_summary([r for r in results if r["name"] == name], report["family"][name])
    stages = report["reported_s"]
    for t in clock["timings"]:
        assert set(t) == set(stages) and all(isfinite(v) and v >= 0 for v in t.values())
    assert all(stages[k] == fsum(t[k] for t in clock["timings"]) for k in stages)
    assert fsum(stages.values()) <= report["total_s"] == clock["total_s"]
    print("Passed 168 of 168 packets, 24 layers, 7 families, 96 distinct capture bank hashes")
    for k in ("g", "points", "mean_points", "queries", "raw", "unique_raw", "bound", "sketch", "full", "curve"):
        print(k, report["all"][k])
    for k, v in sorted(tally.items()):
        print(k, v)
    print("sketch <= stored curve (position, sketch, curve)",
          [(r["pos"], r["sketch"], r["curve"]) for r in results if r["sketch"] <= r["curve"]])
    fields = ("shape", "g", "offset_bits", "change_bits", "bound", "sketch", "full", "curve")
    print("position 9", {k: results[9][k] for k in fields})
    print("capture seconds", cap["total_s"])
    print("original cost table seconds", report["all"]["acquisition_s"])
    for k in ("group_s", "expected_s", "deterministic_s", "queried_s", "witness_s"):
        print("original tile", k, fsum(r[k] for r in original))
    for k in sorted(stages):
        print("supplement", k, stages[k])
    print("supplement summed stages", fsum(stages.values()))
    print("supplement total", report["total_s"])


if __name__ == "__main__":
    main()
