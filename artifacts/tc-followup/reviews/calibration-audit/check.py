"""Small independent checks on closed-form counts, packed summaries and saved clocks."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from json import loads
from math import comb, factorial, fsum
from pathlib import Path
import re
from struct import Struct


if not __debug__:
    raise RuntimeError("Enable assertions")

X = Path("artifacts/tc-followup")
C = X / "calibration"
S = X / "serving"
R = X / "reviews"
REPORT = X / "reports/calibration.md"
TICK = 1 << 532
HEADER = Struct(">4sIIIHHHH")


def links():
    assert sha256(REPORT.read_bytes()).hexdigest() == (
        "3d838ba236a9a4958870a70bae05d12f15087a243e6cf4ce8585bd52dd51c91d")
    first = REPORT.read_text().replace(
        "The [96-bank comparison](../frontier/README.md) uses one activation bit per task and projection. "
        "Its fused policy also requires all consumers of a bank to agree.",
        "This differs from the [96-bank comparison](../frontier/README.md) requiring common "
        "activation choices across consumers.")
    assert sha256(first.encode()).hexdigest() == (
        "6e224650505d78a6e1c60dbd9a3a1dec8b8c866cc88ea398d41058372ad2ebf4")
    refs = re.findall(r"\]\(([^)]+)\)", REPORT.read_text())
    for link in refs:
        path, _, anchor = link.partition("#")
        doc = REPORT.parent / path
        assert doc.is_file()
        if anchor:
            titles = re.findall(r"^#{1,6} (.+)$", doc.read_text(), re.M)
            assert anchor in [re.sub("[^a-z0-9 -]", "", s.lower()).replace(" ", "-") for s in titles]
    print("Resolved links and heading fragments", len(refs), sum("#" in s for s in refs))


def bits():
    g = 76
    assert 2 * (1038 + 488*g) + (factorial(g)-1).bit_length() == 76622
    assert g * 1277318 < 2 * 80192465
    pairs = [(8, 10), (8, 12), (9, 11)]
    choices = [(sum(p for p, _ in t), sum(a for _, a in t))
               for size in range(4) for t in combinations(pairs, size)]
    assert [max(a for p, a in choices if p <= b) for b in (8, 16, 17, 25)] == [12, 22, 23, 33]

    # Use the audited mean contributions, rounded down, and a full 27 units of slack.
    rows = 52*g
    residual = 12*Q(7, 4096)**2 + Q(7, 32)**2 + (
        11*32*g//16 + 38*(64*Q(3, 10) + Q(3, 10)**2))/rows
    assert residual == Q(894831263, 1363148800) < Q(657, 1000)
    width = 1199 + (7_057_383_733 + 251_730_424)//10**6 - 27
    assert width == 8481
    scale = 52 * 1024 * 2**83
    a = Q(1, 4096) + Q(1, 128) + 1 + 4*Q(63, 64) + 12*Q(127, 64)
    h = Q(15533, 512) - Q(1, 128) + 4*Q(63*967, 64**2) + 12*Q(127*7, 64**2)
    shifts = 2*h*scale
    digits = 2**77 + 2*scale*Q(347, 832)*a - 1 - 2*scale//65536
    assert shifts.denominator == digits.denominator == 1
    lower = int(shifts) * g * int(digits)**(g-1) * width * rows * 2**80
    assert lower**2 * 10**12 // (factorial(g) * 2**15558) == 1005351509378
    assert lower**2 * 10**12 // 2**15927 == 1576430579281

    # Enlarge the audited per-task capacities using their rounded-up mean widths.
    n = 12353460929649064460021830041021
    c = 95457234448929085294630646160896
    face = n**g - (n-1)**g
    vectors = n**g + c*face
    u, v = [vectors * 2**80 * w for w in (36767911, 36766238)]
    assert u*v * 10**6 < 957120 * 2**15928
    repeats = comb(n+g-1, g) - comb(n, g) + c*(comb(n+g-2, g-1) - comb(n-1, g-1))
    assert u * (v//factorial(g) + 2**138 * repeats) * 10**6 < 610393 * 2**15559
    assert (v*face-1).bit_length() == 15717
    assert ((v-1).bit_length(), (v*factorial(g)-1).bit_length()) == (7964, 8334)

    # Recover conservative lower counts from the rounded-down window transcript.
    f, free = [1], [1]
    for k in range(g):
        f.append(sum(comb(k, i)*f[i]*free[k-i] for i in range(k+1)))
        free.append(sum(comb(k, i)*(1+(i >= 2))*free[i]*free[k-i] for i in range(k+1)))
    transcript = (R / "window-check/check.txt").read_text()
    assert f"Weighted permutations {f[g]}\n" in transcript
    assert "rounded down, required bits 1101791 8358" in transcript
    n2 = 1101791 * 2**8357 // (10**6 * f[g])
    assert n2 > 2**7963 and n2*factorial(g) > 2**8333 and n2*f[g] > 2**8357
    print("Priced and price-only widths 15928 15559, mask bounds 8358 15717, priorities 8334 7964")


def frame_size(m, k):
    a = 1046 + (32*m-1).bit_length() + 2*(k-1).bit_length()
    b = 517 + 2*(k-1).bit_length()
    g = (m+63)//64
    if (m, k) == (4864, 896):
        assert 2*a + 2*g*b == 83792
    return 56 + (2*a+7)//8 + (2*g*b+7)//8


def boundary():
    # Measure errors in units of 127 * 2^(i-4) / 1024. Drop common powers of two.
    def stream(values, signed=False):
        shift = min((v & -v).bit_length()-1 for v in values if v)
        width = max(abs(v).bit_length() for v in values) - shift + signed
        return (len(values)*width+7)//8

    for g, sizes in ((4, (244, 320)), (5, (452, 389))):
        weights = [127**2 * 4**i for i in range(g)]
        total = sum(weights)
        # Four errors in weight-major order for each task.
        offsets, terms = [], []
        for errors in ((0, 56, 896, 945), (128, 120, 0, 7)):
            a, b, c, d = (v*v for v in errors)
            offsets.append(4*total*a)
            terms.extend(4*w*(c-a) for w in weights)
            terms.extend([total*(b-a)]*4)
            terms.extend(4*[w*(a+d-b-c) for w in weights])
        table = 56 + stream(offsets) + stream(terms, True)
        losses, masks = [], []
        for w in range(2**g):
            rest = sum(v for i, v in enumerate(weights) if w >> i & 1)
            switched = total-rest
            cost = min((128**2*switched, 0), (120**2*switched+7**2*rest, 240))
            losses.extend([4*896**2*rest, 4*cost[0]])
            masks.append(w + (cost[1] << g))
        assert all(losses[i] < losses[i+2] and losses[i+1] > losses[i+3]
                   for i in range(0, len(losses)-2, 2))
        assert (56 + stream(losses) + stream(masks), table) == sizes
    print("Boundary list/table bytes 244/320 and 452/389")


def unpack(wire, kind, shape):
    tag, m, k, count, s, a, t, b = HEADER.unpack_from(wire)
    g = m//64
    assert tag == kind and [m, k] == shape and m % 64 == 0
    assert kind == b"SWF1" or count == g
    lengths = {b"SWF1": (2*count, count), b"SWB1": (2, 10*g+8), b"Q4E1": (2, 2*g)}
    start = HEADER.size
    streams = []
    for n, step, width in zip(lengths[kind], (s, t), (a, b), strict=True):
        stop = start + (n*width+7)//8
        body = wire[start:stop]
        values = []
        for i in range(n):
            bit = width*i
            raw = int.from_bytes(body[bit//8:(bit+width+7)//8], "little")
            x = (raw >> (bit % 8)) & ((1 << width)-1)
            if streams and kind != b"SWF1":
                assert x != 1
                x = (-1 if x & 1 else 1) * (x >> 1)
            values.append(x << step)
        assert int.from_bytes(body, "little") >> (width*n) == 0
        streams.append(values)
        start = stop
    assert sha256(wire[:start]).digest() == wire[start:start+32]
    return streams[0], streams[1], start+32


def check_costs(pair, summary, original, packed, curves, packet):
    shape = summary["shape"]
    g = shape[0]//64
    base, values, size = unpack(packed, b"SWB1", shape)
    assert len(packed) == size
    w, x, mix = values[:2*g], values[2*g:2*g+8], values[2*g+8:]
    assert len(mix) == sum(bool(h) for h in mix) == summary["nonzero"] == 8*g
    for j in range(5):
        off, delta, size = unpack(packet, b"Q4E1", shape)
        if j == 0:
            assert sha256(packet[:size]).hexdigest() == original["sha256"]
        for task in range(2):
            block = 4*task+j-1
            assert off[task] == base[task] + (x[block] if j else 0)
            for i in range(g):
                assert delta[2*i+task] << 219 == w[2*i+task] + (mix[8*i+block] if j else 0)
        packet = packet[size:]
    assert not packet

    failures = 0
    for selected in ([], range(g), range(0, g, 2), range(1, g, 2)):
        for task in range(2):
            shifts = [sum(mix[8*i+4*task+j] for i in selected) for j in range(4)]
            for mask in range(16):
                failures += bool(sum(h for j, h in enumerate(shifts) if mask >> j & 1))
    assert failures == summary["errors"] and summary["masks"] == 128

    costs, labels, size = unpack(curves, b"SWF1", shape)
    assert size == len(curves)
    new = [list(row) for row in zip(costs[::2], costs[1::2], labels, strict=True)]
    assert new == pair["new"] and len(new) == summary["n_new"]
    old = pair["old"]
    assert len(old) == summary["n_old"]
    for knots in (old, new):
        assert all(b < d and a > c for (b, a, _), (d, c, _) in zip(knots, knots[1:]))
        for b, a, label in knots:
            active = [i for i in range(g) if label >> i & 1]
            for task, loss in enumerate((a, b)):
                total = base[task] + sum(w[2*i+task] for i in active)
                for j in range(4*task, 4*task+4):
                    if label >> (g+j) & 1:
                        total += x[j] + sum(mix[8*i+j] for i in active)
                assert loss == total
    assert all(label < 1 << g for _, _, label in old)
    assert new[0][0] <= old[0][0]
    budgets = {b for b, _, _ in old+new if b >= old[0][0]}
    gains = [min(a for b, a, _ in old if b <= t)-min(a for b, a, _ in new if b <= t)
             for t in budgets]
    assert min(gains) >= 0 and sum(v > 0 for v in gains) == summary["better"]
    if summary["pos"] == 9:
        assert summary["name"] == "v_proj" and summary["layer"] == 12
        assert round(Q(new[0][0], TICK), 5) == Q("54.15777")
        for ceiling, price, weight, activation in (("54.2", "53.55", 0, 61), ("54.4", "51.17", 1, 204)):
            a, z = min((a, z) for b, a, z in new if b <= Q(ceiling)*TICK)
            assert (round(Q(a, TICK), 2), z % 2**g, z >> g) == (Q(price), weight, activation)
    return "improved" if max(gains) else ("feasible" if new[0][0] < old[0][0] else "same")


def screen(out, rec):
    n, m = out["weights"], out["branches"]
    assert out["work"] == m*(2*n-1) + n*(m*(m+1)//2-1) <= 50_000_000
    assert out["peak"] == 2*m*n <= 1_000_000
    for k in ("work", "peak"):
        assert rec["curve"][k] == rec["table"][k] <= out[k]
    g = rec["shape"][0]//64
    h = out["counts"][-1]
    assert rec["knots"] <= h <= n
    assert out["bound"] == 56 + (2*h*out["width"]+7)//8 + ((g+8)*h+7)//8
    assert rec["curve"]["bytes"] <= out["bound"] < out["table"] == rec["table"]["bytes"]
    if rec["i"] == 131:
        remaining = set(range(n))
        trace = []
        for support, pattern in out["rules"]:
            remaining = {w for w in remaining if any((w >> j ^ pattern >> k) & 1
                                                     for k, j in enumerate(support))}
            trace.append((len(support), len(remaining)))
        assert trace[-3:] == [(2, 232), (3, 216), (3, 204)]
        assert (out["bound"], out["table"]) == (7808, 8052)


def worker(report, repair, search, ledger):
    charge = 2*fsum(search[i][0] for i in range(14, 168))
    assert round(charge, 6) == 0.513584
    old = report["comparison"]["time"]
    assert abs(2*old["charges"]["search_s"] - charge) < 1e-10
    for name, expected in (("dense", 111.091), ("guard", 111.256)):
        method = old["methods"][name]
        assert method["actual"] == {"dense": 308}
        assert round(fsum(method["charges"]["total"]) + charge, 3) == expected
    totals = defaultdict(Counter)
    routes = Counter()
    misses = Counter()
    wins = 0
    for layer in sorted(set(range(24)) - {0, 12}):
        data = (C / "repair" / f"measure-{layer:02}.json.gz").read_bytes()
        assert sha256(data).hexdigest() == repair["layers"][str(layer)]["receipt"]
        record = loads(decompress(data))
        assert record["clip"] == ledger[f"{C}/clipping/layer-{layer:02}.json.gz"]
        for file in ("repair_run.py", "repair.py", "repair.cpp", "calibrate.py", "centers.py",
                     "block_search.py", "tiles.cpp"):
            assert record["code"][file] == sha256((C / file).read_bytes()).hexdigest()
        for name, entry in record["rows"].items():
            i = entry["pos"]
            summary = report["all"]["maps"][i]
            assert (layer, name, entry["bank"]) == (summary["layer"], summary["name"], summary["bank"])
            assert entry["shape"] == summary["shape"] and len(entry["passes"]) == 2
            assert (entry["match"]["table"], record["clip"]) == search[i][1:]
            m, k = summary["shape"]
            for turn, both in enumerate(entry["passes"]):
                assert [a["method"] for a in both] == ["compact", "repair"][::(-1)**((turn+i)%2)]
                by_method = {a["method"]: a for a in both}
                assert by_method["compact"]["cache_miss"] == by_method["repair"]["cache_miss"]
                misses[turn] += by_method["compact"]["cache_miss"]
                for method, rec in by_method.items():
                    if i == 153:
                        assert rec["actual"] == "fallback" and rec["seconds"]["rejected"] > 0
                    else:
                        a, b = rec["extra"]["trailing"]
                        assert [a, b] == by_method["compact"]["extra"]["trailing"]
                        use = method == "repair" and 128*a+m*b <= m*k
                        assert rec["actual"] == ("repair" if use else "compact")
                    t = rec["seconds"]
                    assert abs(t["through"] + t["direct_check"] - t["total"]) < 1e-10
                    totals[i, method].update(t)
                routes[turn, by_method["repair"]["actual"]] += 1
                wins += by_method["repair"]["seconds"]["total"] < by_method["compact"]["seconds"]["total"]
    assert wins == 289 and misses == {0: 88, 1: 88}
    for t in (0, 1):
        assert [routes[t, k] for k in ("repair", "compact", "fallback")] == [147, 6, 1]
    assert sum(totals[i, "repair"]["total"] < totals[i, "compact"]["total"] for i in range(14, 168)) == 149
    delta = {k: totals[150, "repair"][k]-totals[150, "compact"][k] for k in ("original", "losses", "total")}
    assert delta["original"] < 0 < delta["losses"] and round(delta["total"], 6) == 0.017723
    combined = []
    for method, expected in (("compact", (12.908310, 9.255452, 22.677346)),
                             ("repair", (11.021921, 9.269933, 20.805438))):
        a, b = [fsum(totals[i, method][k] for i in range(14, 168)) for k in ("through", "direct_check")]
        combined.append(a+b+charge)
        assert tuple(round(v, 6) for v in (a, b, combined[-1])) == expected
    assert round(100*(1-combined[1]/combined[0]), 4) == 8.2545
    print("Resident comparison calls 308, wins 289, paired wins 149, saving percent 8.2545")


def measurements():
    ledger = {p: d for d, p in (s.split() for s in (C / "clipping.sha256").read_text().splitlines())}

    def read(path):
        data = path.read_bytes()
        assert sha256(data).hexdigest() == ledger[str(path)]
        return data

    report = loads(read(C / "report.json"))
    assert round(loads(read(C / "qwen-capture.json"))["all_s"], 3) == 27.349
    original = loads((X / "../tc-overnight/reports/pack.json").read_bytes())["records"]
    repair = loads((C / "repair_summary.json").read_bytes())
    receipts = loads((S / "saved/pairs.json").read_bytes())["rows"]
    cases = loads((S / "bound/cases.json").read_bytes())
    screens = {(k["i"], k["rotation"]): k["out"] for k in cases}
    pairs = {(k["i"], k["rotation"]): k for k in receipts}
    assert len(screens) == len(pairs) == 336 and pairs.keys() == screens.keys()
    maps = report["all"]["maps"]
    assert len(maps) == len(original) == 168
    assert frame_size(64, 2) > 256 and 10*frame_size(4864, 896) == 105300
    bank_sizes, search = {}, {}
    bounds, outcomes, stages = Counter(), Counter(), Counter()
    data = {k: (S / "saved" / (k + ".bin")).read_bytes() for k in ("table", "curve")}
    offset = Counter()
    for i, (r, orig) in enumerate(zip(maps, original, strict=True)):
        assert i == r["pos"] and all(r[k] == orig[k] for k in ("pos", "bank", "name", "shape", "layer"))
        m, k = r["shape"]
        assert orig["bound"] == frame_size(m, k)
        assert bank_sizes.setdefault(r["bank"], 128*k) == 128*k
        bounds[r["bank"]] += 5*orig["bound"]
        proof = read(C / "curves" / f"solve-{i:03}.json.gz")
        assert sha256(proof).hexdigest() == repair["cases"][str(i)]["search"]
        solved = loads(decompress(proof))
        assert solved["outcome"] == "ok" and solved["inputs"]["pos"] == i
        pins = solved["inputs"]
        for file in ("search.py", "block_search.py"):
            assert pins["code"][file] == ledger[str(C / file)]
        search[i] = solved["search_s"], pins["table"], pins["source"]
        packet = read(C / "packets" / f"{i:03}.q5")
        assert sha256(packet).hexdigest() == r["wire"]
        wires = {}
        for kind, buf in data.items():
            left = offset[kind]
            offset[kind] += pairs[i, 0][kind]["bytes"]
            wires[kind] = buf[left:offset[kind]]
            for turn in (0, 1):
                meta = pairs[i, turn]
                assert meta["original"] == len(packet) == r["bytes"]
                assert meta[kind]["digest"] == sha256(wires[kind]).hexdigest()
                assert meta[kind]["bytes"] == len(wires[kind])
                assert meta["knots"] == r["n_new"] and meta["queries"] == 4*meta["knots"]-1
        outcomes[check_costs(solved["curve"], r, orig, wires["table"], wires["curve"], packet)] += 1
        assert screens[i, 0] == screens[i, 1]
        screen(screens[i, 0], pairs[i, 0])
        stages[len(screens[i, 0]["counts"])] += 1
    assert len(bounds) == 96 and sum(bank_sizes.values()) == 23199744
    assert all(bounds[b] < bank_sizes[b] for b in bounds)
    assert [sum(r[k] for r in original) for k in ("sketch", "curve")] == [115420, 28058]
    assert [sum(r[k] for r in maps) for k in ("nonzero", "errors", "masks", "n_old", "n_new")] == [
        38016, 15120, 21504, 540, 577]
    assert outcomes == {"improved": 163, "feasible": 2, "same": 3}
    assert stages == {1: 165, 2: 2, 3: 1}
    assert sum(1 for r in receipts if not r["rotation"] and
               (r["limit"] is None or r["limit"] >= r["table"]["bytes"])) == 16
    assert offset == {k: len(v) for k, v in data.items()} == {"table": 535379, "curve": 29908}
    for group, expected in ((range(14), (48508, 45172, 2113)), (range(14, 168), (527146, 490207, 27795))):
        assert (sum(maps[i]["bytes"] for i in group),
                *(sum(pairs[i, 0][k]["bytes"] for i in group) for k in data)) == expected
    print("Verified 96 banks, 840 frames, 540 fixed and 577 expanded-menu witnesses")
    print("Common-domain gains 163, feasibility only 2, same 3, screen stages 165 2 1")
    worker(report, repair, search, ledger)
    assert sum(r["queries"] for r in receipts)*2 == 8560
    for k, expect in (("table", 453505930), ("curve", 307120093)):
        assert sum(sum(r[k]["ns"].values()) for r in receipts if r["i"] >= 14) == expect
    for turn, expect in enumerate((0.063580, 0.063386)):
        ns = sum(r["screen"] for r in cases if r["i"] >= 14 and r["rotation"] == turn)
        assert round(ns/10**9, 6) == expect
    print("Table and list bytes 535379 29908, comparison service seconds 0.453506 0.307120")


if __name__ == "__main__":
    links()
    bits()
    boundary()
    measurements()
