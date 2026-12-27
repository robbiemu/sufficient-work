"""Independent receipt audit. No model, worker, calibration or search imports."""
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from math import fsum, isfinite, prod
from pathlib import Path
from statistics import median
from struct import pack

HERE = Path(__file__).resolve().parent
CAL = HERE.parents[1] / "calibration"
PRIOR = CAL.parents[1] / "tc-overnight"
DIRS = (CAL, CAL.parent/"plans", CAL.parent/"worker", PRIOR/"t", PRIOR/"checks", PRIOR/"shared")
LAYERS = (0, 12, *range(1, 12), *range(13, 24))
MAPS = (("q", "qkv", 896, 896), ("k", "qkv", 128, 896), ("v", "qkv", 128, 896),
        ("o", "o", 896, 896), ("gate", "gate_up", 4864, 896),
        ("up", "gate_up", 4864, 896), ("down", "down", 896, 4864))
METHODS = ("compact", "repair")
PHASES = {"weight", "activation", "kernel", "original", "losses", "packets"}


def digest(data):
    return sha256(data).hexdigest()


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data), digest(data)


def sources(names):
    hashes = {}
    for name in names:
        path, = (folder/name for folder in DIRS if (folder/name).is_file())
        hashes[name] = digest(path.read_bytes())
    return hashes


def frame(rows, m, k, switch):
    # Form two offsets and all signed changes directly from four-cell tiles.
    start = [0, 0]
    steps = []
    for row in rows:
        for task in range(2):
            cells = [(cell[0][j == switch], cell[1][j == switch])
                     for j, cell in enumerate(row[4*task:4*task+4])]
            start[task] += sum(a for a, b in cells)
            delta, rem = divmod(sum(b-a for a, b in cells), 1 << 219)
            assert rem == 0
            steps.append(delta)

    def stream(values, signed):
        shift = min(((n & -n).bit_length()-1 for n in values if n), default=0)
        nums = [n >> shift for n in values]
        if signed:
            nums = [2*abs(n)+(n < 0) for n in nums]
        width = max(1, max(nums).bit_length())
        bits = sum(n << (width*i) for i, n in enumerate(nums))
        return shift, width, bits.to_bytes((width*len(nums)+7)//8, "little")

    u, w, a = stream(start, False)
    v, h, b = stream(steps, True)
    payload = pack(">4sIIIHHHH", b"Q4E1", m, k, m//64, u, w, v, h) + a + b
    return payload + sha256(payload).digest()


def decisions(i, name, m, k, row, layer_pin, saved, base_hash, solver):
    rows, check = row["blocks"], row["check"]
    assert len(rows)*64 == m and all(len(r) == 8 for r in rows)
    assert all(len(c) == 2 and all(len(p) == 2 and all(type(v) is int and v >= 0 for v in p)
                                 for p in c) for r in rows for c in r)
    table = digest(json.dumps(rows, separators=(",", ":")).encode())
    frames = [frame(rows, m, k, j) for j in (-1, 0, 1, 2, 3)]
    hashes = list(map(digest, frames))
    assert b"".join(frames) == (CAL/"packets"/f"{i:03}.q5").read_bytes()
    assert hashes == check["packets"]["hashes"] and hashes[0] == base_hash
    assert table == check["table"]
    assert saved["match"] == dict(product=check["product"], table=table, packets=hashes)
    reservation, _ = read(CAL/"curves"/f"reservation-{i:03}.json")
    solve, pin = read(CAL/"curves"/f"solve-{i:03}.json.gz")
    assert reservation == solve["inputs"] == dict(code=solver, source=layer_pin, table=table,
        pos=i, name=name, work=50_000_000, slots=1_000_000)
    assert solve["outcome"] == "ok" and solve["search_s"] > 0
    assert solve["meter"]["used"] <= reservation["work"] and solve["meter"]["peak"] <= reservation["slots"]
    for label in ("old", "new"):
        knots = solve["curve"][label]
        assert knots and all(a < d and b > e for (a,b,_), (d,e,_) in zip(knots, knots[1:]))
        for second, first, bits in knots:
            assert 0 <= bits < 1 << (len(rows) + (8 if label == "new" else 0))
            totals = [0, 0]
            for g, r in enumerate(rows):
                for j, c in enumerate(r):
                    totals[j//4] += c[bits >> g & 1][bits >> (len(rows)+j) & 1]
            assert totals == [first, second]
    return solve, pin


def charges(u, m, k, check, miss, search):
    s, z, method = u["seconds"], u["extra"], u["method"]
    fallback = check["arithmetic"]["exact_gemms"] == 6
    assert u["cache_miss"] is miss and (z is None) == fallback
    phases = PHASES | ({"rejected", "decision"} if fallback else set())
    assert set(s) == phases | {"through", "direct_check", "total"}
    assert all(isfinite(t) and t >= 0 for t in s.values())
    through = fsum(s[key] for key in phases)
    total = through + s["direct_check"]
    assert abs(through-s["through"]) < 1e-10 and abs(total-s["total"]) < 1e-10
    assert u["cross_check_s"] >= 0 and u.get("census_s", 0) >= 0
    bill = dict(s, search=search, combined=total+search, inter_method=u["cross_check_s"],
                census=u.get("census_s", 0), miss=int(miss))
    bill["calls_"+u["actual"]] = 1
    if fallback:
        assert u["actual"] == "fallback" and miss and s["rejected"] > 0 and u["census_s"] > 0
        return bill, None
    assert check["arithmetic"]["exact_gemms"] == 4
    assert z["width"] == check["arithmetic"]["digit_bits"] == (53-(k-1).bit_length())//2
    assert z["unit"] == check["unit"] and -266 <= z["unit"] <= -48
    a, b = z["trailing"]
    w, x = z["rows"]
    assert 0 <= w <= m and 0 <= x <= 64 and w <= a <= w*k and x <= b <= x*k
    cost = 128*a + m*b
    allow = method == "repair" and cost <= m*k
    assert u["actual"] == z["used"] == ("repair" if allow else "compact")
    assert z["dense_shape"] == ([m,64,k] if allow else [m+w,64+x,k])
    assert z["repair_products"] == (cost if allow else 0)
    assert set(z["seconds"]) == {"stack", "decision", "dot", "finish"}
    assert min(z["seconds"].values()) >= 0 and fsum(z["seconds"].values()) <= s["original"]
    assert (z["activation_split"] > 0) == miss and 0 <= z["activation_split"] <= s["activation"]
    assert 0 < z["weight_split"] <= s["weight"]
    bill.update(dense=prod(z["dense_shape"]), corrections=z["repair_products"],
                split=z["activation_split"] + z["weight_split"])
    bill.update({"target_"+k: t for k,t in z["seconds"].items()})
    return bill, (a, b, w, x)


def reconcile(label, pairs, expected):
    totals = []
    for j, method in enumerate(METHODS):
        e = expected[method]
        sums = {k: fsum(p[j].get(k, 0) for p in pairs) for k in set().union(*(p[j] for p in pairs))}
        assert all(abs(sums[k]-t) < 1e-9 for k, t in e["seconds"].items())
        assert sums["miss"] == e["miss"] and abs(sums.get("split",0)-e["split_s"]) < 1e-9
        assert {k[6:]:v for k,v in sums.items() if k.startswith("calls_")} == e["actual"]
        target = {k[7:]:v for k,v in sums.items() if k.startswith("target_")}
        if target:
            target.update(dense_macs=sums["dense"], repairs=sums["corrections"])
        assert target.keys() == e["target"].keys()
        assert all(abs(target[k]-v) < 1e-9 for k,v in e["target"].items())
        totals.append(sums["combined"])
        if label.endswith(" all"):
            for keys in (("through", "direct_check", "search", "original", "rejected"),
                         ("inter_method", "census", "miss", "dense", "corrections")):
                print(label, method, *[f"{k}={sums.get(k,0):.9f}".rstrip("0").rstrip(".") for k in keys])
    ratios = [a["combined"]/b["combined"] for a,b in pairs]
    wins = sum(r > 1 for r in ratios)
    assert len(pairs) == expected["n"] and wins == expected["faster"]
    assert abs(median(ratios)-expected["median_ratio"]) < 1e-10
    assert abs(1-totals[1]/totals[0]-expected["reduction"]) < 1e-10
    print(label, len(pairs), "repair wins", wins, "compact and repair seconds",
          *(f"{x:.9f}" for x in totals), "reduction", f"{1-totals[1]/totals[0]:.6%}")


def main():
    report, _ = read(CAL/"repair_summary.json")
    build, build_pin = read(CAL/"repair"/"build.json")
    kernel, _ = read(CAL/"kernel-build.json")
    capture, _ = read(CAL/"qwen-capture.json")
    pins, _ = read(CAL.parent/"plans"/"qwen-pins.json")
    assert capture["scripts"] == sources(("night_data.py", "make_panels.py", "capture_shared.py",
                                         "get_extra.py", "recover_qwen.py", "qwen-pins.json"))
    assert capture["banks"] == pins["validation"] and capture["threads"] == 1
    assert [u["rows"] for u in capture["inputs"]] == [32, 32]
    assert build_pin == report["build"] and kernel["source"] == digest((CAL/"tiles.cpp").read_bytes())
    core = sources(("repair_run.py", "repair.py", "repair.cpp", "test_repair.py"))
    assert core == build["code"]
    common = sources(("calibrate.py", "centers.py", "block_search.py", "lattice.py", "int_products.py",
        "tiles.cpp", "dyadic.py", "loss_sketch.py", "frontier.py", "recover_qwen.py", "capture_shared.py",
        "night_data.py", "night_guard.py", "one_cpu.sh", "qwen-pins.json"))
    common["inputs"] = capture["digest"]
    solver = sources(("search.py", "block_search.py", "frontier.py", "loss_sketch.py", "night_guard.py"))
    print("Capture, kernel build, repair build with tests, repair build process including imports",
          *(f"{v:.9f}" for v in (capture["all_s"], kernel["time"], build["build"]+build["tests"], build["through"])))
    banks, visits, routes, activation, fraction = {}, {}, {}, {}, {}
    for title, layers in (("development", LAYERS[:2]), ("comparison", LAYERS[2:])):
        groups, setup, counts = defaultdict(list), set(), Counter()
        for layer in layers:
            old, pin = read(CAL/"clipping"/f"layer-{layer:02}.json.gz")
            new, stamp = read(CAL/"repair"/f"measure-{layer:02}.json.gz")
            assert old["number"] == new["number"] == layer and new["clip"] == pin
            choice = {} if layer in (0,12) else sources(("clip-choice.json",))
            assert old["code"] == {**common, **choice, "tiles.so": kernel["binary"]}
            assert new["code"] == dict(common, **core, tiles=kernel["binary"], build=build_pin)
            clock = report["layers"][str(layer)]
            assert clock["inputs"] == pin and clock["receipt"] == stamp
            assert all(clock[k] == new[k] > 0 for k in ("through", "setup", "read", "peak"))
            setup.add(new["setup"])
            counts["read"] += new["read"]
            spent = new["read"]
            seen = set()
            assert len(old["rows"]) == len(new["rows"]) == 7
            for tag, group, m, k in MAPS:
                name, bank, i = tag+"_proj", f"b{layer:02}_{group}", len(routes)
                row, saved = old["rows"][name], new["rows"][name]
                assert row["bank"] == saved["bank"] == bank and row["pos"] == saved["pos"] == i
                assert row["shape"] == saved["shape"] == [m, k] and len(saved["passes"]) == 2
                assert banks.setdefault(bank, row["check"]["x"]) == row["check"]["x"]
                sol, key = decisions(i, name, m, k, row, pin, saved, pins["sketches"][i], solver)
                counts["blind"] += sol.get("blind_s", 0)
                for label in ("old", "new"):
                    counts[label] += len(sol["curve"][label])
                shapes = set()
                for r, pair in enumerate(saved["passes"]):
                    order = METHODS if (r+i)%2 == 0 else METHODS[::-1]
                    assert tuple(u["method"] for u in pair) == order
                    bills = {}
                    for u in pair:
                        b, tails = charges(u, m, k, row["check"], bank not in seen, sol["search_s"])
                        shapes.add(tails)
                        spent += b["total"] + b["inter_method"] + b["census"]
                        bills[u["method"]] = b
                        if u["method"] == "repair":
                            assert routes.setdefault(i, u["actual"]) == u["actual"]
                    visits[i, r] = bills["compact"], bills["repair"]
                    for g in (str(r), "all", str((m,k)), routes[i]):
                        groups[g].append(visits[i, r])
                seen.add(bank)
                counts[routes[i]] += 1
                tails, = shapes
                assert report["cases"][str(i)] == dict(name=name, shape=[m,k], actual=routes[i], layer=layer,
                    search=key, counts=list(tails) if tails else None)
                if routes[i] == "fallback":
                    counts["fallback_macs"] += 2*row["check"]["arithmetic"]["exact_gemms"]*64*m*k
                else:
                    a, b, w, x = tails
                    assert activation.setdefault(bank, (b,x)) == (b,x)
                    fraction[i] = (128*a+m*b)/(m*k)
            assert len(seen) == 4 and spent <= new["through"]
            counts["unassigned"] += new["through"] - spent
        startup, = setup
        counts["outside_methods_in_layers"] = (counts["unassigned"] + counts["read"] +
            fsum(b["inter_method"]+b["census"] for pair in groups["all"] for b in pair))
        print(title, "one setup", f"{startup:.9f}", *[f"{k}={round(v,9)}" for k,v in sorted(counts.items())])
        assert groups.keys() == report["results"][title].keys()
        for g in sorted(groups):
            reconcile(title+" "+g, groups[g], report["results"][title][g])
    assert set(banks) == set(capture["banks"]) and len(banks) == 96 and len(routes) == 168
    assert [i for i in routes if routes[i] == "fallback"] == [153]
    below = max((f,i) for i,f in fraction.items() if i >= 14 and f <= 1)
    above = min((f,i) for i,f in fraction.items() if i >= 14 and f > 1)
    for f,i in (below, above):
        print("Closest to guard threshold, map", i, routes[i], "fraction of allowance", f"{f:.9f}")

    def gap(i, r, k="combined"):
        a, b = visits[i, r]
        return a[k]-b[k]

    for first, method in enumerate(METHODS):
        group = [gap(i, (i+first)%2) for i in range(14,168)]
        print("Comparison", method, "first, repair wins", sum(d > 0 for d in group), "saved", f"{fsum(group):.9f}")
    for route in ("repair", "compact", "fallback"):
        ids = [i for i in range(14,168) if routes[i] == route]
        wins = [sum(gap(i,0,k)+gap(i,1,k) > 0 for i in ids) for k in ("original", "combined")]
        changed = sum(gap(i,0)*gap(i,1) < 0 for i in ids)
        print("Comparison", route, len(ids), "paired wins on target and overall", *wins, "sign changes", changed)
    print("Map 150 savings on target, losses, total",
          *(f"{gap(150,0,k)+gap(150,1,k):.9f}" for k in ("original", "losses", "combined")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
