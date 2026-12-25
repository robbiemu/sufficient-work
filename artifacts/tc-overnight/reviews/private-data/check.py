"""Independent certificate checks for the pinned joint menus. Run at project root."""
from bisect import bisect_right, insort
from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import pairwise, product
import json
from math import fsum, gcd, isfinite, isqrt
from pathlib import Path
from statistics import median

A = Path("artifacts/tc-overnight")
S = A / "shared"
P = S / "private"
T = S / "tables"
ALL = ["00", "01", "10", "11"]
UNIFORM = ["00", "11"]
N = 168
MEMORY, WORK = 1_000_000, 50_000_000
PRIMES = (65521, 65519, 65497)
METRICS = ("improves", "strict_both_feasible", "mixed_possible", "mixed_required",
           "lower_price", "lower_threshold", "policy_tie", "weight_tie",
           "midpoint_improved", "midpoint_mixed")
NAMES = [f"{k}_proj" for k in ("q", "k", "v", "o", "gate", "up", "down")]
LAYERS = [0, 12] + [j for j in range(1, 24) if j != 12]
STAGES = ("read", "encode", "eligibility", "verify", "costs", "assemble", "solve_and_check")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def restrict(table):
    """The cheaper option in first loss eliminates any strictly dearer one in both."""
    af = bf = 0
    free = []
    for x, y in table:
        assert x[0] != y[0] and x[1] != y[1]  # A measured property, not a general rule.
        l, r = sorted((x, y))
        if l[1] < r[1]:
            af += l[0]
            bf += l[1]
        else:
            free.append((l, r))
    assert len(free) <= 12
    return af, bf, free


def half(choices):
    return sorted(((sum(b for a, b in side), sum(a for a, b in side))
                   for side in product(*choices)), reverse=True)


def rectangle(left, right, amax, bmax):
    """Count all pairs under two simultaneous bounds, without forming their product."""
    j = count = 0
    firsts = []
    for b, a in left:  # descending second loss, so the right allowance increases
        while j < len(right) and right[j][0] + b <= bmax:
            insort(firsts, right[j][1])
            j += 1
        count += bisect_right(firsts, amax - a)
    return count


def prefix_charge(table, amax, bmax):
    """Independently count the report's proof calls from viable prefix slacks."""
    amin, bmin = map(sum, zip(*[(min(a, c), min(b, d)) for (a, b), (c, d) in table]))
    slacks = [(amax - amin, bmax - bmin)]
    calls = 1
    for (a, b), (c, d) in table:
        calls += 2 * len(slacks)
        moves = [(max(a-c, 0), max(b-d, 0)), (max(c-a, 0), max(d-b, 0))]
        slacks = [(x-u, y-v) for x, y in slacks for u, v in moves if x >= u and y >= v]
    assert len(slacks) == 1
    return calls


def certify(table, pts):
    """Each claimed constant-price interval must admit exactly its saved mask at or below price."""
    assert pts and all(x[0] < y[0] and x[1] > y[1] for x, y in pairwise(pts))
    assert pts[0][0] == sum(min(x[1], y[1]) for x, y in table)
    assert pts[-1][1] == sum(min(x[0], y[0]) for x, y in table)
    top = sum(max(x[1], y[1]) for x, y in table)
    af, bf, free = restrict(table)
    left, right = half(free[::2]), half(free[1::2])[::-1]
    calls = 0
    for j, (b, a, word) in enumerate(pts):
        mask = int(word, 16)
        assert format(mask, "x") == word and 0 <= mask < 1 << len(table)
        chosen = [t[(mask >> i) & 1] for i, t in enumerate(table)]
        assert [a, b] == list(map(sum, zip(*chosen)))
        hi = pts[j + 1][0] - 1 if j + 1 < len(pts) else top
        assert hi >= b and rectangle(left, right, a-af, hi-bf) == 1
        calls += prefix_charge(table, a, hi)
    return len(free), calls


def records(i, meta, cap, pins, setups, tree):
    old = T / f"projection-{i:03d}.json.gz"
    shear = S / "shears" / f"shear-tile-{i:03d}.json"
    extra = P / f"private-{i:03d}.json"
    reserve = P / f"private-reserve-{i:03d}.json"
    assert meta["file"] == old.name and old.stat().st_size == meta["compressed_bytes"]
    raw = gzip.decompress(old.read_bytes())
    assert len(raw) == meta["source_bytes"]
    t, s, p = json.loads(raw), load(shear), load(extra)
    assert p["table"] == s["table"] == meta["sha256"] == sha(old)
    assert s["phase"] == "tile" and p["shear"] == sha(shear)
    assert load(reserve) == dict(pos=i, memory=MEMORY, work=WORK, driver=pins[2]["measure_private.py"])
    assert load(T/f"reserved-{i:03d}.json") == dict(pos=i, slots=MEMORY, cap=WORK, sources=pins[0])
    layer, name = LAYERS[i//7], NAMES[i%7]
    kind, bank, m, d = cap["layout"][name]
    for j, u in enumerate((t, s, p)):
        run = u["run"]
        assert (u["pos"], u["layer"], u["name"]) == (i, layer, name)
        assert u["tensor"] == f"model.layers.{layer}.{kind}.{name}.weight"
        assert u["bank"] == f"b{layer:02d}_{bank}" and u["bank"] in cap["banks"]
        assert run["capture"] == sha(T / "capture.json") and run["threads"] == 1
        for k in ("checkpoint", "revision", "guard_sha256", "data_sha256", "panels_sha256",
                  "draw_sha256", "numpy", "torch", "label_ids"):
            assert run[k] == cap[k]
        assert run["sources" if j else "source"] == pins[j]
        if j:
            assert run["activation"] == cap["activation_sha256"] and run["tree_log"] == tree
        key = run["first"], run["through"]
        assert 0 <= key[0] <= i < key[1] <= N
        assert setups[j].setdefault(key, run) == run and 0 <= run["checks_s"] <= run["setup_s"]
    assert p["checks"] == s["codes_checked"] == 2 * len(t["costs"]["pieces"])
    assert t["w_bits"] == m*(4*d+16) and t["x_bits"] == 64*(8*d+16)
    assert t["costs"]["sizes"] == [m, d, 32, 32] and m % 128 == 0
    assert len(bytes.fromhex(p["x_alt"])) == 32
    for k in ("ties", "saturated"):
        assert 0 <= p["x_stats"][k] <= 64*d
    return t, s, p, sha(extra), sha(reserve)


def coverage(s, p, m, d):
    """Check rank certificate metadata and the count theorem using the row Gram determinant."""
    g = p["groups"]
    ids, bins, flags = g["ids"], g["bins"], g["active"]
    assert g["zeros"] == [] and p["x_stats"]["zeros"] == 0
    assert sorted(sum(bins, [])) == list(range(64))
    assert ids == sorted({v[0] for v in bins}) and flags == [True]*len(ids) == [True]*len(bins)
    h = [[sum(x < 32 for x in v), sum(x >= 32 for x in v)] for v in bins]
    assert h == g["counts"]
    a, b = zip(*h)
    dot = lambda x, y: sum(u*v for u, v in zip(x, y, strict=True))
    det = dot(a, a)*dot(b, b)-dot(a, b)**2
    assert det >= 0 and sum(a) == sum(b) == 32
    allowed = ALL if det else UNIFORM
    assert allowed == p["allowed"] == g["predicted"] and p["covered"] is True
    pr = g["proof"]
    assert pr["p"] == 65521 and 0 < pr["det"] < pr["p"]
    assert pr["pivots"] == list(range(len(ids))) and len(ids) <= d
    q = s["sparse"]
    assert (q["s"], q["left"], q["right"], q["g"], q["width"]) == (1, d-65, 65, m//64, 64)
    assert d-65 >= q["g"] and max(d, m) <= 5000
    assert [r[0] for r in q["failed"]] == list(PRIMES[:len(q["failed"])])
    if q["certified"]:
        f, v, prime = q["frame"], q["response"], q["prime"]
        assert p["weight"] == "minor" and prime == PRIMES[len(q["failed"])]
        assert f["keep"] == sorted(set(f["keep"])) and set(f["keep"]) <= set(ids)
        assert f["keep"] == ids and f["pivots"] == list(range(len(ids))) and 0 < f["det"] < prime
        assert sorted(f["pivots"] + f["free"]) == list(range(65)) and f["free"]
        assert len(v["pivots"]) == 1 and v["block"] >= q["g"] and 0 < v["det"] == v["pivots"][0] < prime
        assert len(bytes.fromhex(v["residue_sha256"])) == 32 and m*prime**2 + prime < 2**51
    else:
        assert p["pos"] == 87 and p["weight"] == "gram"
        assert q["failed"] == [[prime, "activation minor"] for prime in PRIMES]
        r, x = s["split"]["projection"], s["test"]
        assert (s["split"]["left"], s["split"]["right"]) == (416, 480)
        assert r["keep"] == ids and x["width"] == 64 and x["certified"]
        w, e = map(F, (r["ortho"], r["residual"]))
        assert 0 <= w < F(1, 4) and 0 <= e < F(1, 40)
        assert F(r["error"]) >= w+2*e*(4+e)
        assert F(x["gram_gap"]) >= (F(r["error"])+F(256, 2**38))*F(x["weights_norm"])**2
        assert 0 <= x["remainder"] and 0 < F(x["eigen_lower"]) <= F(x["shift"])-F(x["remainder"])-F(x["gram_gap"])
    return allowed, len(ids)


def costs(t, p):
    orig, ext = t["costs"], p["extra"]
    m, d = orig["sizes"][:2]
    w = (53-(d-1).bit_length())//2
    assert d * (2**w-1)**2 < 2**53 and d * 7 * 127 < 2**53
    assert 127*65504*2**24 < 2**53
    for j, (u, v) in enumerate(zip(orig["pieces"], ext["arithmetic"], strict=True)):
        assert (u["first"], u["count"]) == (128*j, 128)
        assert v == dict(u["arithmetic"], unit=u["unit"]) and v["digit_bits"] == w
    assert len(orig["pieces"])*128 == len(orig["rows"]) == 64*len(ext["tiles"]) == m
    e = min(u["unit"] for u in orig["pieces"])
    assert e == orig["unit"] == ext["unit"] <= -96
    g = gcd(orig["gcd"], ext["gcd"])
    assert g > 0 and p["units"] == {"unit": e, "gcd": g}
    for grid in (orig["rows"], ext["tiles"]):
        assert all(len(a) == 2 and all(len(v) == 2 for v in a) for a in grid)
        vals = [x for a in grid for v in a for x in v]
        assert all(type(x) is int and x >= 0 for x in vals) and gcd(*vals) == 1
    u, v = orig["gcd"]//g, ext["gcd"]//g
    tables = {k: [] for k in ALL}
    for j, new in enumerate(ext["tiles"]):
        rows = orig["rows"][64*j:64*j+64]
        for key in ALL:
            q = [tuple(v*new[h][b] if key[b] == "1" else u*sum(row[h][b] for row in rows)
                       for b in range(2)) for h in range(2)]
            tables[key].append(q)
    old = t["results"]["tiled"]
    assert old["width"] == 64 and old["blocks"] == m//64 and old["completed"]
    saved = old["deterministic"]
    flat = "".join(f"{b} {a} {mask}\n" for b, a, mask in saved)
    assert sha256(flat.encode("ascii")).hexdigest() == old["deterministic_sha256"]
    assert p["result"]["arms"]["00"] == [[u*b, u*a, z] for b, a, z in saved]
    assert saved[0][:2] == old["first"] and saved[-1][:2] == old["last"]
    mid = F(saved[0][0]+saved[-1][0], 2)
    assert F(old["probes"][2][0]) == mid
    return tables, g*F(2)**e, u*mid


def inspect(t, p, allowed, rank, digest, extra_stats):
    tables, tick, mid = costs(t, p)
    if len(allowed) == 2:
        assert rank == 1 and all(a == b for k in allowed for t0 in tables[k] for a, b in t0)
    r = p["result"]
    arms = r["arms"]
    assert r["complete"] is True and sorted(arms) == ALL and sorted(r["stages"]) == ALL[1:]
    total = sum(map(len, arms.values()))
    peak, calls, used = 2048+8*total, 0, total+3
    steps = r["steps"]
    for key, pts in arms.items():
        conflicts, n = certify(tables[key], pts)
        calls += n
        if key == "00":
            assert conflicts == t["results"]["tiled"]["conflicts"]
            continue
        st = r["stages"][key]
        z = st["sizes"]
        assert len(z)-1 == st["conflicts"] == conflicts and z[0] == 1 and z[-1] == len(pts)
        previous = sum(len(arms[j]) for j in ALL if j < key)
        assert all(1 <= v <= 2*u and 3*u + previous <= (MEMORY-2048)//8 for u, v in pairwise(z))
        peak = max(peak, 2048 + previous + max([3*x for x in z[:-1]] or [1]))
        assert st["expanded"] == 2*sum(z[:-1])
        used += st["expanded"]
    assert r["expanded"] == used <= WORK and r["peak"] == peak <= MEMORY
    bounds = sorted({b for k in allowed for b, _, _ in arms[k]} | {mid})
    base = arms["00"]
    out = dict(pos=p["pos"], name=p["name"], layer=p["layer"], sha256=digest, count=allowed,
               complete=True, input_minor=True, covered=True, all_masks=True, allowed=allowed,
               distinct=rank, active=rank, zeros=0, repeated=64-rank, peak=peak, expanded=used,
               arms_kept=total, union=len(steps), verified_nodes=calls, checked_intervals=len(bounds),
               first_threshold=steps[0][0], last_price=steps[-1][1], old_threshold=base[0][0],
               old_price=base[-1][1], tick=str(tick), midpoint=str(mid), ties=[])
    out.update(dict.fromkeys(METRICS, False))
    out["lower_threshold"] = out["first_threshold"] < out["old_threshold"]
    out["lower_price"] = out["last_price"] < out["old_price"]
    assert out["first_threshold"] == min(arms[k][0][0] for k in UNIFORM)
    assert out["last_price"] == min(arms[k][-1][1] for k in UNIFORM)
    found, added = [], set()
    for b in bounds:
        # Direct scan of the certified points feasible at this mark.
        options = {k: min((a, z) for cost, a, z in arms[k] if cost <= b)
                   for k in allowed if arms[k][0][0] <= b}
        best = min(a for a, z in options.values())
        wins = {k: 1 for k, (a, z) in options.items() if a == best}
        assert len({options[k][1] for k in wins}) == 1
        strict = "00" not in wins
        mixed = set(wins).isdisjoint(UNIFORM)
        assert set(options).intersection(UNIFORM)
        if mixed and "00" in options:
            added.add("mixed_with_original_feasible")
        if mixed and set(UNIFORM) <= set(options):
            added.add("mixed_with_both_uniform_feasible")
        if mixed and b < base[0][0]:
            added.add("mixed_below_original")
        if len(wins) > 1:
            out["policy_tie"] = True
            out["ties"].append(dict(bound=str(b), winners=wins))
        if not found or best != found[-1][1]:
            k = min(wins)
            found.append([b, best, k, options[k][1]])
        elif len(wins) > 1:
            added.add("tie_away_from_price_drop")
        out["improves"] |= strict
        out["strict_both_feasible"] |= strict and "00" in options
        out["mixed_required"] |= mixed
        out["mixed_possible"] |= bool(set(wins).difference(UNIFORM))
        if b == mid:
            out.update(midpoint_winners=wins, midpoint_first=best, midpoint_old=options["00"][0],
                       midpoint_improved=strict, midpoint_mixed=mixed)
            if mixed and len(base) == 1:
                added.add("midpoint_mixed_collapsed")
    assert found == steps and out["policy_tie"] == (allowed == ALL)
    if len(base) == 1:
        added.add("collapsed_original")
    if mid.denominator == 2:
        added.add("half_tick_midpoint")
    if len(steps) == 1 and out["mixed_required"]:
        added.add("mixed_required_single_step")
    if out["improves"] and not out["strict_both_feasible"]:
        added.add("feasibility_only")
    if out["mixed_required"] and "mixed_with_original_feasible" not in added:
        added.add("mixed_only_below_original")
    extra_stats.update(added)
    return out


def summary(rows):
    values = [float(1-F(r["midpoint_first"], r["midpoint_old"])) for r in rows if r["midpoint_improved"]]
    counts = {k: sum(r[k] for r in rows) for k in METRICS}
    counts.update({k: sum(r[j] for r in rows) for k, j in (
        ("points", "union"), ("arm_points", "arms_kept"), ("proof_nodes", "verified_nodes"),
        ("events", "checked_intervals"))})
    return dict(counts, n=len(rows), midpoint_choices=Counter("+".join(r["midpoint_winners"]) for r in rows),
                positive_fractional_savings=dict(min=min(values), median=median(values), max=max(values)),
                single_step=sum(r["union"] == 1 for r in rows))


def main():
    # Omitted middle threshold. All low-price masks are relevant to the first interval.
    table = [[(2, 0), (0, 1)], [(1, 0), (0, 2)]]
    certify(table, [[0, 3, "0"], [1, 1, "1"], [3, 0, "3"]])
    assert rectangle(half(table[:1]), half(table[1:])[::-1], 3, 2) == 3
    # A second mask can enter at higher second loss without improving the first loss.
    test = half([[(1, 0), (1, 2)]])
    assert [rectangle(test, [(0, 0)], 1, b) for b in (0, 1, 2)] == [1, 1, 2]
    print("Missing interior point and later tie controls passed")
    # Nonzero distinct columns need not be independent. On rows of magnitude 1 or 2,
    # the adjacent half scales for /127 have spacing c * 2^-17.
    words = []
    for c in (1, 2):
        scale = F(129*c, 2**14)
        assert abs(scale - F(c, 127)) < F(c, 2**18)
        assert F(253, 2) < c/scale < F(255, 2)
        words.append((127*scale, F(127*c, 128)))
    assert words[0] == (F(16383, 16384), F(127, 128))
    assert words[1] == tuple(2*x for x in words[0])
    print("Dependent repeated columns give proportional distances under both recipes")
    assert all(all(p % i for i in range(2, isqrt(p)+1)) for p in PRIMES)
    report = A / "reports/private.json"
    assert sha(report) == "763cb512df0b6b2027605bd2f6fe6deaf9469257bef59a44f7fbe21907ac7998"
    data = load(report)
    assert data["plan"] == sha(A / "plans/private-menus.md")
    assert data["scheduled"] == data["completed"] == data["covered"] == len(data["rows"]) == N
    assert not any(data[k] for k in ("capped", "not_covered", "unreserved", "interrupted"))
    cap = load(T / "capture.json")
    assert cap["draw_sha256"] == sha(A / "plans/draws.json")
    tree = sha(S / "midpoints/tree01.out")
    base = [A / "t/night_data.py", A / "checks/night_guard.py", A / "checks/one_cpu.sh"]
    base += [S / f"{k}.py" for k in ("capture_shared", "measure_shared", "dyadic", "frontier", "measurement")]
    tile = base + [S / f"{k}.py" for k in ("measure_shear", "shear_rank", "shear_bound",
                                           "measure_tree", "price_tree", "budget")]
    joint = tile + [S / "measure_private.py", S / "joint_menu.py"]
    pins = [{p.name: sha(p) for p in files} for files in (base, tile, joint)]
    assert cap["capture_sha256"] == pins[0]["capture_shared.py"]
    quant = [json.loads(line) for q in sorted(T.glob("quant*.out")) for line in q.read_text().splitlines()]
    assert [r["pos"] for r in quant] == list(range(N))
    assert len(list(P.glob("private-*.json"))) == 2*N == len(data["reservations"])*2
    setups = [{}, {}, {}]
    rows, banks, counts, reserves = [], {}, Counter(), {}
    arm_counts = Counter()
    durations = defaultdict(list)
    kinds = Counter()
    max_rss = 0
    for i, meta in enumerate(quant):
        t, s, p, dg, reserves[str(i)] = records(i, meta, cap, pins, setups, tree)
        fingerprint = (t["costs"]["x_sha256"], p["x_alt"], p["x_stats"], p["groups"])
        assert banks.setdefault(t["bank"], fingerprint) == fingerprint
        allowed, rank = coverage(s, p, *t["costs"]["sizes"][:2])
        kinds[p["weight"]] += 1
        if i in (0, 1, 2):
            assert p["bank"] == "b00_qkv" and p["groups"]["counts"] == [[32, 32]]
        arm_counts.update({k: len(v) for k, v in p["result"]["arms"].items()})
        row = inspect(t, p, allowed, rank, dg, counts)
        assert row == data["rows"][i], (i, [(k, v, row[k]) for k, v in data["rows"][i].items() if row[k] != v])
        rows.append(row)
        max_rss = max(max_rss, p["peak_kib"])
        assert fsum(p[k+"_s"] for k in STAGES) <= p["wall_s"]
        assert p["extra"]["target_s"]+p["extra"]["decoded_s"] <= p["costs_s"]
        for k in (*STAGES, "wall"):
            durations[k].append(p[k+"_s"])
        for k in ("target_s", "decoded_s"):
            durations[k].append(p["extra"][k])
        durations["shear"].append(s["wall_s"])
        durations["original"].append(meta["wall_s"])
        durations["original_costs"].append(t["cost_s"])
        durations["original_tile"].append(t["results"]["tiled"]["total_s"])
        durations["codechecks"].append(p["checks"])
    for group in setups:
        assert [i for a, b in sorted(group) for i in range(a, b)] == list(range(N))
    assert data["reservations"] == reserves
    assert set(banks) == set(cap["banks"]) and len(banks) == data["distinct_banks"]
    assert sum(r["repeated"] for r in rows) == data["duplicate_columns"]
    assert sum(r["allowed"] == ALL for r in rows) == data["all_four"]
    assert sum(r["expanded"] for r in rows) == data["expanded"]
    assert max(r["peak"] for r in rows) == data["peak"]
    assert summary(rows) == data["exact"]
    assert {k: summary([r for r in rows if r["name"] == k]) for k in NAMES} == data["names"]
    assert all(isfinite(x) and x >= 0 for values in durations.values() for x in values)
    setup = [fsum(u["setup_s"] for u in group.values()) for group in setups]
    times = {k: fsum(v) for k, v in durations.items()}
    assert data["time"] == dict(stage_s={k: times[k] for k in (*STAGES, "wall")},
        setup_s=setup[2], invocations_with_records=len(setups[2]), peak_kib=max_rss,
        setup_plus_wall_s=setup[2]+times["wall"], target_s=times["target_s"], decoded_s=times["decoded_s"])
    print("Pinned private report", sha(report))
    print("Receipts verified", N, "banks", len(banks), "weight sources", sorted(kinds.items()))
    print("Uniform only", [r["pos"] for r in rows if r["allowed"] == UNIFORM])
    print("All four", data["all_four"], "duplicate column occurrences", data["duplicate_columns"])
    print("Weight code checks", int(times["codechecks"]), "arm curves", 4*N)
    print("Steps per arm", sorted(arm_counts.items()))
    print("Tie marks", sum(len(v["ties"]) for v in rows))
    print("Expansion sum", data["expanded"], "maximum", max(r["expanded"] for r in rows),
          "peak reservation", data["peak"], "max calls", max(r["verified_nodes"] for r in rows))
    print("Complete summary", json.dumps(data["exact"], sort_keys=True))
    print("Further distinctions", json.dumps(counts, sort_keys=True))
    print("Restricted to 167 weight minors", json.dumps(summary([r for r in rows if r["pos"] != 87]), sort_keys=True))
    print("Family counts verified", len(data["names"]))
    for i in (0, 8):
        v = load(P/f"private-{i:03d}.json")
        print("Projection", i, "tick", rows[i]["tick"], "midpoint", rows[i]["midpoint"], "arms", v["result"]["arms"])
    print("Gram fallback position 87", rows[87]["name"], "eigenvalue floor",
          load(S / "shears/shear-tile-087.json")["test"]["eigen_lower"])
    print("Capture seconds", round(cap["total_s"], 6))
    print("Setups in original, tile, joint order", [round(x, 6) for x in setup])
    print("Seconds", {k: round(v, 6) for k, v in sorted(times.items()) if k != "codechecks"})
    print("Joint times", json.dumps(data["time"], sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()

