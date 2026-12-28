"""Read-only W4 transfer audit. Run from the project root with Python 3.11."""
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import accumulate
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median
import struct

ROOT = Path("artifacts/tc-overnight")
S = ROOT / "shared"
SPEC = {
    "q_proj": ("self_attn", "qkv", 896, 896),
    "k_proj": ("self_attn", "qkv", 128, 896),
    "v_proj": ("self_attn", "qkv", 128, 896),
    "o_proj": ("self_attn", "o", 896, 896),
    "gate_proj": ("mlp", "gate_up", 4864, 896),
    "up_proj": ("mlp", "gate_up", 4864, 896),
    "down_proj": ("mlp", "down", 896, 4864),
}
LAYERS = [0, 12, *range(1, 12), *range(13, 24)]
TRIALS = ("uniform7", "uniform8", "tile", "row")
METHODS = TRIALS + ("frontier", "tile_all", "row_all")
PAYLOAD = (0, 4, 7, 16)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def inputs():
    manifest = Path(__file__).with_name("inputs.sha256")
    pins = {}
    for line in manifest.read_text().splitlines():
        h, name = line.split("  ")
        p = Path(name)
        assert p not in pins and digest(p) == h, name
        pins[p] = h
    assert len(pins) == 536
    assert pins[ROOT / "reports/transfer.json"] == "ca7e134c7d3582193e63051ec5f7e1fdf2b9029e5053c2024b47e765ee684055"
    assert pins[S / "theory/low-bits.md"] == "ad1ac493495d3538524825ca5cada7b65a609c623d018ac3f71a5c97b3315140"
    print("Verified input files", len(pins))
    pins = {p: h for p, h in pins.items() if p.suffix != ".md"}
    assert len({p.name for p in pins}) == len(pins)
    return {p.name: h for p, h in pins.items()}


def sweep_packet():
    """One scale-1 row per mask. 16 ones or minus sevens, then 16 ones."""
    ranks = [[], [], [], []]
    tags = bytearray(32768)
    for mask in range(65536):
        tag = min(mask.bit_count(), 3)
        tags[mask // 2] |= tag << (4 * (mask % 2))
        if tag in (1, 2):
            i = (mask & -mask).bit_length() - 1
            j = mask.bit_length() - 1
            assert len(ranks[tag]) == (i if tag == 1 else i + j * (j - 1) // 2)
        ranks[tag].append(mask)
    assert list(map(len, ranks)) == [1, 16, 120, 65399]
    assert tuple((len(group) - 1).bit_length() for group in ranks) == PAYLOAD
    prefix = b"\x01" + struct.pack("<e", 1) * 65536
    low = (sum(1 << (3*i) for i in range(8))).to_bytes(3, "little") * (32 * 65536 // 8)
    data = bytearray(prefix + low + tags)
    for tag in (1, 2, 3):
        bits = n = 0
        for rank, mask in enumerate(ranks[tag]):
            bits |= (mask if tag == 3 else rank) << n
            n += PAYLOAD[tag]
            while n >= 8:
                data.append(bits & 255)
                bits >>= 8
                n -= 8
        assert n == 0
    assert len(data) < len(prefix) + 16 * 65536
    return bytes(data)


def scalar():
    outcomes = set()
    for r in range(8):
        for flag in range(1 + int(r != 0)):
            z = r - 8 * ((r >= 4) ^ flag)
            assert z % 8 == r and flag == (z < -4 or z > 3)
            outcomes.add(z)
    assert outcomes == set(range(-7, 8))
    for h in range(1, 0x7c00):
        code = h.to_bytes(2, "little")
        units = struct.unpack("<e", code)[0] * 2**24
        assert units.is_integer() and struct.pack("<e", units / 2**24) == code
    assert [(4*x - (-4)*x)**2 for x in (1, 2)] == [64, 256]
    for div, want in [(7, [7, 3, 3]), (8, [7, 4, 4])]:
        scale = Fraction(7, div)
        assert struct.unpack("<e", struct.pack("<e", scale))[0] == scale
        z = [min(7, round(x / scale)) for x in (7, Fraction(13, 4), Fraction(13, 4))]
        assert z == want
        count = sum(v >= 4 for v in z)
        size = measure(1, 16, 50 + PAYLOAD[count])
        assert size == ((10, False) if div == 7 else (11, True))
    assert measure(1, 16, 57) == (11, True)  # tie after padding
    packet = sweep_packet()
    print("Scalar words 15, positive finite scales 31743, masks 65536, block bits 50 54 57 66")
    print("Boundary /7 10 bytes, /8 11 bytes, tag 2 rounds to direct")
    print("All-mask packet bytes and SHA-256", len(packet), sha256(packet).hexdigest())


def measure(m, k, bits):
    padded = -(-bits // 8)
    direct = m*k // 2
    return 1 + 2*m + min(direct, padded), padded >= direct


def tile_check(rows, stored):
    """Induct over 64-row groups, retaining the smallest mask at equal losses."""
    states = [(0, 0, 0)]
    for i in range(0, len(rows), 64):
        candidates = []
        for side in (0, 1):
            a = sum(r[side][0] for r in rows[i:i+64])
            b = sum(r[side][1] for r in rows[i:i+64])
            candidates.extend((y+b, x+a, mask | (side << (i//64))) for y, x, mask in states)
        states = []
        for pt in sorted(candidates):
            if not states or pt[1] < states[-1][1]:
                states.append(pt)
    exposed = []
    for pt in states:
        while len(exposed) >= 2:
            x, y = exposed[-2:]
            if (x[1]-y[1]) * (pt[0]-y[0]) > (y[1]-pt[1]) * (y[0]-x[0]):
                break
            exposed.pop()
        exposed.append(pt)
    assert stored["width"] == 64 and stored["completed"]
    for pts, field, label in ((states, "deterministic", "deterministic"), (exposed, "expected", "mixed")):
        assert [[b, a, f"{mask:x}"] for b, a, mask in pts] == stored[field]
        serialized = "".join(f"{b} {a} {mask:x}\n" for b, a, mask in pts)
        assert sha256(serialized.encode()).hexdigest() == stored[label + "_sha256"]
    middle = (states[0][0] + states[-1][0]) // 2
    return [pt[2] for pt in states], max(p for p in states if p[0] <= middle)[2]


def row_check(rows, cert):
    """Bound each supplied leaf by its recorded price, using sorted prefix sums."""
    mask = int(cert["proof"]["candidate"], 16)
    assert 0 <= mask < 1 << len(rows)
    chosen = [r[(mask >> i) & 1] for i, r in enumerate(rows)]
    a, b = map(sum, zip(*chosen))
    result = cert["check"]
    assert result["status"] == "exact" and result["lower"] == result["first"] == a
    assert result["second"] == b
    starts = [min(r, key=lambda p: p[::-1]) for r in rows]
    base_a, base_b = map(sum, zip(*starts))
    steps = [(d-y, x-c) for r, (x, y) in zip(rows, starts) for c, d in r if c < x]
    steps.sort(key=lambda p: Fraction(p[1], p[0]), reverse=True)
    costs = list(accumulate((c for c, g in steps), initial=0))
    gains = list(accumulate((g for c, g in steps), initial=0))
    assert Fraction(cert["budget"]) == base_b + Fraction(costs[-1], 2) >= b
    limit, gain = costs[-1] // 2, base_a-a
    tree, seen = cert["proof"]["tree"], set()
    queue = [(0, {})]
    while queue:
        i, forced = queue.pop()
        assert 0 <= i < len(tree) and i not in seen
        seen.add(i)
        item = tree[i]
        if isinstance(item, list):
            label, start = item
            j = label-1
            assert 0 <= j < len(steps) and j not in forced and start > i
            for flag in (0, 1):
                queue.append((start+flag, forced | {j: flag}))
        elif item == -1:
            assert sum(steps[j][0] * flag for j, flag in forced.items()) > limit
        else:
            if item == 0:
                pivot, den, num = len(steps), 1, 0
            else:
                pivot = -item-2
                assert 0 <= pivot < len(steps)
                den, num = steps[pivot]
            # Unrestricted positive reduced gains are exactly the prefix, up to zero ties.
            bound = num * (limit-costs[pivot]) + den * gains[pivot]
            for j, flag in forced.items():
                c, g = steps[j]
                bound += (flag - int(j < pivot)) * (den*g - num*c)
            assert bound < den * (gain+1)
    assert len(seen) == len(tree)
    return mask


def valid_hash(value):
    return len(value) == 64 and bytes.fromhex(value).hex() == value


def measured_case(i, pins, cap, quant, tree, rec, tally):
    name, layer = list(SPEC)[i % 7], LAYERS[i // 7]
    path, group, m, k = SPEC[name]
    table = S / "tables" / f"projection-{i:03d}.json.gz"
    proof = S / "midpoints" / f"midpoint-{i:03d}.json"
    assert pins[table.name] == quant["sha256"] == rec["table"]
    assert pins[proof.name] == tree["sha256"] and tree["bytes"] == proof.stat().st_size
    assert quant["file"] == table.name and table.stat().st_size == quant["compressed_bytes"]
    data = gzip.decompress(table.read_bytes())
    assert len(data) == quant["source_bytes"]
    old, cert = json.loads(data), read(proof)
    assert cert["table"] == rec["table"] and cert["pos"] == i
    run = rec["run"]
    sources = run["sources"]
    assert len(sources) == 16 and {"low_bits.py", "measure_low_bits.py"} <= sources.keys()
    for files in (sources, old["run"]["source"], cert["sources"]):
        assert files == {f: pins[f] for f in files}
    for r in (rec, old):
        assert (r["pos"], r["name"], r["layer"]) == (i, name, layer)
        assert r["tensor"] == f"model.layers.{layer}.{path}.{name}.weight"
        assert r["bank"] == f"b{layer:02d}_{group}" and r["bank"] in cap["banks"]
        assert r["run"]["first"] <= i < r["run"]["through"]
    for field in ("checkpoint", "revision", "data_sha256", "draw_sha256", "guard_sha256",
                  "label_ids", "threads", "panels_sha256", "numpy", "torch"):
        assert run[field] == old["run"][field] == cap[field]
    assert run["threads"] == 1 and run["capture"] == old["run"]["capture"] == pins["capture.json"]
    assert cap["capture_sha256"] == pins["capture_shared.py"]
    assert cap["guard_sha256"] == pins["night_guard.py"] and cap["data_sha256"] == pins["night_data.py"]
    assert run["tree_log"] == pins["tree01.out"] and run["activation"] == cap["activation_sha256"]
    assert run["table_bytes"] == 196882 and 0 < run["table_s"] < run["setup_s"]
    assert 0 <= run["checks_s"] < run["setup_s"] and rec["peak_kib"] > 0
    assert old["w_bits"] == m*(4*k+16) and old["x_bits"] == 64*(8*k+16)
    costs = old["costs"]
    assert costs["sizes"] == [m, k, 32, 32] and valid_hash(costs["x_sha256"])
    assert len(costs["rows"]) == m == len(costs["pieces"])*128
    for j, piece in enumerate(costs["pieces"]):
        assert piece["first"] == 128*j and piece["count"] == 128 and len(piece["choices"]) == 2
        assert all(valid_hash(option["code_sha256"]) for option in piece["choices"])
    assert rec["codes_checked"] == 2 * len(costs["pieces"])

    tiles, tm = tile_check(costs["rows"], old["results"]["tiled"])
    rm = row_check(costs["rows"], cert)
    assert rec["masks"] == dict(row=hex(rm), tile=hex(tm))
    tally["proof_nodes"] += len(cert["proof"]["tree"])
    assert len(rec["profiles"]) == 2
    paired = []
    totals, wraps = [], []
    for r in rec["profiles"]:
        assert len(r["tags"]) == len(r["exceptions"]) == m
        counts = []
        for v, ex in zip(r["tags"], r["exceptions"]):
            assert len(v) == 4 and sum(v) == k // 16
            assert all(type(n) == int and n >= 0 for n in v + [ex])
            d = [v[1]+v[2]+v[3], v[2]+v[3], v[3]]
            extra = ex - sum(d)
            assert 0 <= extra <= 13 * v[3]
            counts.append((*d, extra))
        paired.append(counts)
        totals.append(list(map(sum, zip(*r["tags"]))))
        wraps.append(sum(r["exceptions"]))
    # Charge increments when a block crosses 1, 2 or 3 exceptions.
    def bits(d):
        return 50*(k//16) + 4*d[0] + 3*d[1] + 9*d[2]

    for x, y in zip(*paired):
        assert all(a <= b for a, b in zip(x, y))
        tally["rows"] += 1
        tally["ties"] += bits(x) == bits(y)
        tally["same_count"] += sum(x) == sum(y)
    low, high = ([bits(d) for d in side] for side in paired)
    delta = [hi-lo for lo, hi in zip(low, high)]
    block = [sum(delta[j:j+64]) for j in range(0, m, 64)]
    base = sum(low)

    def amount(mask, inc):
        assert 0 <= mask < 2**len(inc)
        return base + sum(v for j, v in enumerate(inc) if mask & (1 << j))

    bodies = dict(uniform7=base, uniform8=sum(high), row=amount(rm, delta), tile=amount(tm, block),
                  tile_all=base+sum(max(v, 0) for v in block),
                  row_all=base+sum(max(v, 0) for v in delta),
                  frontier=max(amount(x, block) for x in tiles))
    assert bodies["tile_all"] == bodies["row_all"] == bodies["uniform8"]
    by, direct = {}, {}
    for key, value in bodies.items():
        by[key], direct[key] = measure(m, k, value)
    masks = [0, (1 << m)-1, sum(((tm >> (j//64)) & 1) << j for j in range(m)), rm]
    raw = 2*m + m*k//2
    seen = {}
    assert set(rec["trials"]) == set(TRIALS)
    elapsed = 0
    for n, label in enumerate(TRIALS):
        t = rec["trials"][label]
        assert t["reference_first"] == ((i+n) % 2 == 0)
        tally["raw_first"] += t["reference_first"]
        assert (t["raw"]["mode"], t["raw"]["bytes"]) == (-1, raw)
        assert (t["charged"]["mode"], t["charged"]["bytes"]) == (int(not direct[label]), by[label])
        x, y = t["raw"], t["charged"]
        assert x["words"] == y["words"] and valid_hash(x["words"])
        assert valid_hash(x["wire"]) and valid_hash(y["wire"])
        if m == 128 and n < 2:
            assert x["words"] == costs["pieces"][0]["choices"][n]["code_sha256"]
            tally["direct_digest"] += 1
        key = masks[n]
        fingerprint = (x["words"], x["wire"], y["wire"])
        tally["duplicate_masks"] += key in seen
        assert seen.setdefault(key, fingerprint) == fingerprint
        durations = [t["assemble_s"]] + [packet[f] for packet in (x, y)
                                          for f in ("pack_s", "unpack_s", "verify_s")]
        assert all(isfinite(v) and v >= 0 for v in durations)
        elapsed += sum(durations)
    assert elapsed <= rec["transfer_s"] + 1e-7
    return dict(activations=old["x_bits"]//8, bodies=bodies, bytes=by, checks=rec["codes_checked"],
                direct=direct, k=k, layer=layer, m=m, name=name, points=len(tiles), pos=i, raw=raw,
                receipt=pins[f"lowbits-{i:03d}.json"], scalebytes=2*m, totals=totals, wraps=wraps)


def aggregate(rows):
    weights = sum(r["k"] * r["m"] for r in rows)
    raw = sum(r["raw"] for r in rows)
    scales = sum(r["scalebytes"] for r in rows)
    methods = {}
    for label in METHODS:
        total = sum(r["bytes"][label] for r in rows)
        rate = [Fraction(8*(r["bytes"][label] - r["scalebytes"]), r["m"]*r["k"]) for r in rows]
        fit = {str(q/4): sum(4*x <= q for x in rate) for q in (13, 14, 15)}
        floats = list(map(float, rate))
        methods[label] = dict(bytes=total, byte_savings=raw-total, bpc=8*(total-scales)/weights,
                              fits=fit, range=[min(floats), median(floats), max(floats)],
                              raw_fallback=sum(r["direct"][label] for r in rows))
    return dict(n=len(rows), raw=raw, scale=scales, weights=weights, methods=methods,
                wraps=[sum(r["wraps"][j] for r in rows) for j in (0, 1)],
                recipes_with_wraps=[sum(r["wraps"][j] > 0 for r in rows) for j in (0, 1)],
                **{f: sum(r[f] for r in rows) for f in ("points", "checks", "activations")})


def timing(records):
    batches = {}
    names = ("read", "encode", "profile", "check", "transfer", "wall")
    for r in records:
        batch = r["run"]
        key = (batch["first"], batch["through"])
        assert batches.setdefault(key, batch) == batch
        v = [r[n+"_s"] for n in names]
        assert all(isfinite(t) and t >= 0 for t in v) and sum(v[:-1]) <= v[-1] + 1e-7
    assert list(batches) == [(0, 42), (42, 168)]
    totals = {n: fsum(r[n+"_s"] for r in records) for n in names}
    setup = fsum(x["setup_s"] for x in batches.values())
    trials = [t for r in records for t in r["trials"].values()]
    result = dict(invocations_with_records=len(batches), setup_s=setup, stage_s=totals,
                  setup_plus_wall_s=setup+totals["wall"], peak_kib=max(r["peak_kib"] for r in records),
                  table_s=fsum(x["table_s"] for x in batches.values()),
                  assemble_s=fsum(t["assemble_s"] for t in trials))
    for kind in ("raw", "charged"):
        result[kind] = {f: fsum(t[kind][f] for t in trials) for f in ("pack_s", "unpack_s", "verify_s")}
    return result


def logs(paths):
    lines = [json.loads(line) for p in paths for line in p.read_text().splitlines()]
    assert [r["pos"] for r in lines] == list(range(168))
    return lines


def main():
    pins = inputs()
    scalar()
    report = read(ROOT / "reports/transfer.json")
    cap = read(S / "tables/capture.json")
    quant = logs(sorted((S / "tables").glob("quant*.out")))
    trees = logs([S / "midpoints/tree01.out"])
    records = [read(p) for p in sorted((S / "transfer").glob("lowbits-*.json"))]
    assert len(records) == 168
    tally = Counter()
    rows = [measured_case(i, pins, cap, quant[i], trees[i], r, tally) for i, r in enumerate(records)]
    times = timing(records)
    totals = aggregate(rows)
    families = {name: aggregate([r for r in rows if r["name"] == name]) for name in SPEC}
    assert dict(rows=rows, scheduled=168, missing=[], summary=totals, families=families, times=times) == report
    print("Verified all report fields for", len(rows), "projections,", len(families), "families")
    print("Measured Python and NumPy", sorted({(r["run"]["python"], r["run"]["numpy"]) for r in records}))
    print("Tiled points", totals["points"], "row proof nodes", tally["proof_nodes"])
    print("Ordered rows", tally["rows"], "equal cost", tally["ties"], "equal exceptions", tally["same_count"])
    print("Piece checks recorded", totals["checks"], "whole-word hashes linked directly", tally["direct_digest"])
    print("Paired trials", 4*len(rows), "raw first", tally["raw_first"], "repeated masks", tally["duplicate_masks"])
    print("Weights", totals["weights"], "scales in bytes", totals["scale"], "A8 bytes", totals["activations"])
    print("Raw bytes", totals["raw"], "bare three-bit and scale bytes", 3*totals["weights"]//8+totals["scale"])
    print("Out-of-range integers /7 and /8", *totals["wraps"])
    print("Method, bytes with scales, savings, fits at 3.25 3.50 3.75, direct fallbacks")
    for name, m in totals["methods"].items():
        print(name, m["bytes"], m["byte_savings"], *m["fits"].values(), m["raw_fallback"])
    over = [r for r in rows if 16*(r["bytes"]["row_all"]-r["scalebytes"]) > 7*r["k"]*r["m"]]
    bad, = over
    allowance = 7*bad["k"]*bad["m"]//16 + bad["scalebytes"]
    print("Over 3.50 plus scales, layer", bad["layer"], bad["name"], "cap", allowance, "all",
          bad["bytes"]["row_all"], "stored tiled", bad["bytes"]["frontier"])
    print("All-mask misses at 3.50 including scales, by position",
          [r["pos"] for r in rows if 16*r["bytes"]["row_all"] > 7*r["k"]*r["m"]])
    print("Times in seconds", json.dumps(times, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
