"""Independent offline audit of the two shear reports. Run from the project root."""
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import fsum, isfinite, isqrt, prod
from pathlib import Path
from statistics import median


if not __debug__:
    raise RuntimeError("enable assertions")

ROOT = Path("artifacts/tc-overnight")
S = ROOT / "shared"
D = S / "shears"
T = S / "tables"
M = S / "midpoints"
P = (65521, 65519, 65497)
RADII = [0.25, 0.5, 1, 2, 4, 8, 16]
N = 168
BATCH = ("tile", "row", "thin")
ORIGINAL = ("capture_shared.py", "dyadic.py", "frontier.py", "measure_shared.py",
            "measurement.py", "night_data.py", "night_guard.py", "one_cpu.sh")
MID = ("budget.py", "frontier.py", "measure_tree.py", "night_guard.py",
       "one_cpu.sh", "price_tree.py")
SHEAR = set(ORIGINAL + MID + ("measure_shear.py", "shear_rank.py", "shear_bound.py"))
DIMS = (("q", "qkv", 896, 896), ("k", "qkv", 128, 896), ("v", "qkv", 128, 896),
        ("o", "o", 896, 896), ("gate", "gate_up", 4864, 896),
        ("up", "gate_up", 4864, 896), ("down", "down", 896, 4864))
ORDER = [0, 12] + [i for i in range(1, 24) if i != 12]
assert all(all(p % j for j in range(2, isqrt(p) + 1)) for p in P)
assert 8192 * max(P)**2 + max(P) < 2**45


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def valid_hash(s):
    return len(s) == 64 and bytes.fromhex(s).hex() == s


def unique(items, limit):
    assert items == sorted(set(items))
    assert all(type(i) is int and 0 <= i < limit for i in items)


def summary(values):
    return dict(min=min(values), median=median(values), max=max(values))


def filename(phase, i):
    return D / f"shear-{phase}-{i:03d}.json"


def source_hash(name):
    files = [p / name for p in (S, ROOT / "t", ROOT / "checks") if (p / name).is_file()]
    assert len(files) == 1
    return digest(files[0])


CAP = read(T / "capture.json")
CAPHASH = digest(T / "capture.json")
TREE = digest(M / "tree01.out")
SRC = {name: source_hash(name) for name in SHEAR}
META = {key: CAP[key] for key in ("checkpoint", "data_sha256", "draw_sha256", "guard_sha256",
                                  "label_ids", "panels_sha256", "revision", "threads", "torch")}
assert META["threads"] == 1 and META["draw_sha256"] == digest(ROOT / "plans/draws.json")
assert META["data_sha256"] == SRC["night_data.py"] and META["guard_sha256"] == SRC["night_guard.py"]
assert CAP["capture_sha256"] == SRC["capture_shared.py"] and valid_hash(CAP["activation_sha256"])
assert len(CAP["banks"]) == 96 and all(map(valid_hash, CAP["banks"].values()))
TABLES = [v for log in sorted(T.glob("quant*.out")) for v in lines(log)]
MIDS = lines(M / "tree01.out")
assert all([r["pos"] for r in rows] == list(range(N)) for rows in (TABLES, MIDS))


def setup(meta, seconds):
    assert all(meta[k] == v for k, v in META.items())
    assert 0 <= meta["checks_s"] + meta["tokenizer_s"] <= seconds and isfinite(seconds)


def midpoint(rows):
    # Extremes of the efficient second-cost interval, with ties broken toward lower cost.
    lo = sum(min(a[1], b[1]) for a, b in rows)
    hi = sum(min(a, b)[1] for a, b in rows)
    return F(lo + hi, 2)


def evaluate(rows, mask):
    assert 0 <= mask < 1 << len(rows)
    return [sum(row[(mask >> i) & 1][k] for i, row in enumerate(rows)) for k in (1, 0)]


def targets(i):
    layer = ORDER[i // 7]
    name, bank, m, k = DIMS[i % 7]
    mod = "self_attn" if i % 7 < 4 else "mlp"
    tag = dict(pos=i, layer=layer, name=name + "_proj", bank=f"b{layer:02d}_{bank}",
               tensor=f"model.layers.{layer}.{mod}.{name}_proj.weight")
    log = TABLES[i]
    assert log["file"] == f"projection-{i:03d}.json.gz"
    packed = (T / log["file"]).read_bytes()
    assert sha256(packed).hexdigest() == log["sha256"] and len(packed) == log["compressed_bytes"]
    raw = gzip.decompress(packed)
    assert len(raw) == log["source_bytes"]
    old = json.loads(raw)
    assert all(old[key] == value for key, value in tag.items()) and tag["bank"] in CAP["banks"]
    u = old["run"]
    setup(u, u["setup_s"])
    assert u["source"] == {key: SRC[key] for key in ORIGINAL}
    assert u["capture"] == CAPHASH and u["numpy"] == CAP["numpy"]
    assert old["w_bits"] == m * (4*k + 16) and old["x_bits"] == 64 * (8*k + 16)
    c = old["costs"]
    assert c["sizes"] == [m, k, 32, 32] and valid_hash(c["x_sha256"])
    assert len(c["pieces"]) == m // 128
    for j, block in enumerate(c["pieces"]):
        assert (block["first"], block["count"]) == (128*j, 128)
        assert len(block["choices"]) == 2
        assert all(valid_hash(z["code_sha256"]) for z in block["choices"])
    rows = c["rows"]
    assert len(rows) == m
    tiles = [[[sum(row[h][j] for row in rows[t:t+64]) for j in (0, 1)]
              for h in (0, 1)] for t in range(0, m, 64)]
    # Read the recorded staircase at its independently computed midpoint.
    curve = old["results"]["tiled"]
    q = midpoint(tiles)
    points = curve["deterministic"]
    assert curve["completed"] and curve["width"] == 64
    assert all(x[0] < y[0] and x[1] > y[1] for x, y in zip(points, points[1:]))
    b, a, mask = max(p for p in points if p[0] <= q)
    tile = int(mask, 16)
    assert evaluate(tiles, tile) == [b, a] and str(a) == curve["probes"][2][2]
    # Independently evaluate the stored proof mask, without redoing any search.
    dp = M / f"midpoint-{i:03d}.json"
    assert MIDS[i]["sha256"] == digest(dp) and MIDS[i]["bytes"] == dp.stat().st_size
    mid = read(dp)
    assert mid["pos"] == i and mid["table"] == log["sha256"]
    assert mid["sources"] == {key: SRC[key] for key in MID}
    check = mid["check"]
    row = int(mid["proof"]["candidate"], 16)
    assert check["status"] == "exact" and check["lower"] == check["first"]
    assert midpoint(rows) == F(mid["budget"]) >= check["second"]
    assert evaluate(rows, row) == [check["second"], check["first"]]
    return tag, m, k, dict(tile=tile, row=row)


def frame(f, p, right, s):
    for key, limit in (("keep", 64), ("pivots", right), ("free", right)):
        unique(f[key], limit)
    assert len(f["keep"]) == len(f["pivots"]) and 0 < f["det"] < p
    assert set(f["free"]) == set(range(right)) - set(f["pivots"])
    assert s <= len(f["free"]) < p


def rank_test(sp, m, k, phase):
    width = 64 if phase == "tile" else 1
    g = m // width
    s = 1 if width == 64 else min(j for j in range(1, 65) if j * (k - 64 - j) >= m)
    wide = phase == "wide"
    if wide:
        left = (m+s-1)//s
        assert sp["rank"] == s and left < k - 64 - s and left*s >= m
        failed = sp["failures"]
    else:
        left = k - 64 - s
        assert (sp["s"], sp["width"], sp["g"]) == (s, width, g)
        failed = sp["failed"]
    assert (sp["left"], sp["right"]) == (left, k-left) and s*left >= g
    assert [p for p, _ in failed] == list(P[:len(failed)])
    assert all(why in ("activation minor", "response pivot") for _, why in failed)
    result = dict(rank=s, failures=failed)
    if not sp["certified"]:
        assert len(failed) == 3
        return result
    p = P[len(failed)]
    assert sp["prime"] == p
    f = sp["frame"]
    frame(f, p, k-left, s)
    z = sp["response"]
    assert z["block"] == 384 and len(z["pivots"]) == (g+383)//384
    assert all(0 < d < p for d in z["pivots"]) and prod(z["pivots"]) % p == z["det"] != 0
    assert valid_hash(z["residue_sha256"])
    return dict(result, prime=p, minor=z["det"], activation_rank=len(f["keep"]))


def size_test(rec, m, k, mask):
    width = 64 if rec["phase"] == "tile" else 1
    g = m // width
    x, cut = rec["test"], rec["split"]
    n = (k-64)//2
    assert (cut["left"], cut["right"]) == (n, k-n)
    assert max(m,k) <= 5000 and x["width"] == width and x["certified"]
    proj = cut["projection"]
    unique(proj["keep"], 64)
    o, h, error = (F(proj[t]) for t in ("ortho", "residual", "error"))
    assert 0 <= o < F(1, 4) and 0 <= h < F(1, 40)
    assert error >= o + 2*h*(4+h)
    # Interpret stored binary64 scalars exactly. Recheck the unpadded implications.
    f = {key: F(val) for key, val in x.items() if isinstance(val, float)}
    gamma = F(1, 2**38)
    eg, ed = f["gram_gap"], f["target_gap"]
    assert 0 < f["max_weight"] <= f["weights_norm"]
    assert F(1, 2**60) <= f["min_scale"] <= f["max_scale"] <= 2**70
    assert (error+256*gamma)*f["weights_norm"]**2 <= eg < 1 and 0 < ed < 1
    shift, rem, lam = f["shift"], f["remainder"], f["eigen_lower"]
    assert shift in (F(1, 4), F(1, 16), F(1, 64), F(1, 256), F(1, 4096))
    assert F(1, 2**40) < lam <= shift-rem-eg
    a, b, c = f["rhs_norm"], f["gram_norm"], f["x_norm"]
    assert min(a, b, c) > 0 and rem > 8*gamma*b
    r = f["inverse_residual"]
    assert r >= 4*gamma*(a+b*c)+ed+eg*c
    dot = f["estimate2"]
    gap = (2*gamma*a+ed+r)*c + 2*gamma*abs(dot)
    assert 0 < f["lower"]**2 <= f["squared_lower"] <= dot-gap
    assert dot+gap+r*r/lam <= f["squared_upper"] <= f["upper"]**2
    yes = [R for R in RADII if F(R) > f["upper"]]
    no = [R for R in RADII if F(R) < f["lower"]]
    assert len(yes)+len(no) == len(RADII) and x["yes"] == yes and x["no"] == no
    w = x["witness"]
    assert int(w["mask_hex"], 16) == mask and w["cap"] == yes[0]
    eps = F(w["epsilon"])
    assert eps > 0 and eps**2*g < (w["cap"]-f["upper"])**2 * lam
    assert 0 < w["measured_norm"] < w["cap"] and 0 <= w["fixed_residual"] < 1e-12
    for wrong, margin, deviation in (("wrong", "min_scaled_margin", "max_scaled_error"),
                                     ("factored_wrong", "factored_min", "factored_error")):
        assert w[wrong] == 0 and 0 < w[margin] <= float(2*eps)
        assert 0 <= F(w[deviation]) < eps and abs(F(w[margin])-eps) <= F(w[deviation])
    assert 0 < x["solve_s"] + x["verified_s"] <= x["solve_and_verify_s"]
    assert x["normalize_s"] + x["solve_and_verify_s"] <= x["elapsed_s"]
    assert 0 < x["witness_s"] <= rec["materialize_s"]
    return dict(lower=x["lower"], upper=x["upper"], all_strict=yes, excluded=no,
                estimate_squared=x["estimate2"], eigen_lower=x["eigen_lower"],
                projection_rank=len(proj["keep"]), solve_s=x["solve_s"],
                verification_s=x["verified_s"], witness=w)


def times(records, keys, total):
    for r in records:
        assert all(0 <= r[k+"_s"] < 10000 for k in keys)
        assert fsum(r[k+"_s"] for k in keys) <= r[total+"_s"] < 10000
    return {k: fsum(r[k+"_s"] for r in records) for k in keys}


def stage(phase, info, report):
    paths = [filename(phase, i) for i in range(N)]
    assert paths == sorted(D.glob(f"shear-{phase}-*.json"))
    records = [read(path) for path in paths]
    clocks = times(records, ("read","encode","check","measured","get_mask","materialize"), "wall")
    clocks["wall"] = fsum(z["wall_s"] for z in records)
    # Charge each contiguous invocation once, independent of how many rows it produced.
    at, starts = 0, []
    while at < N:
        u = records[at]["run"]
        end = u["through"]
        assert u["first"] == at < end <= N and all(z["run"] == u for z in records[at:end])
        setup(u, u["setup_s"])
        assert u["capture"] == CAPHASH and u["tree_log"] == TREE and u["sources"] == SRC
        assert u["activation"] == CAP["activation_sha256"] and u["numpy"] == CAP["numpy"]
        starts.append(u["setup_s"])
        at = end
    peak = max(z["peak_kib"] for z in records)
    assert 0 < peak < 8388608
    timing = dict(invocations_with_records=len(starts), peak_kib=peak, setup_s=fsum(starts),
                  setup_plus_wall_s=fsum(starts)+clocks["wall"], stage_s=clocks)
    count = 0
    details = []
    for i, (path, rec) in enumerate(zip(paths, records, strict=True)):
        tag, m, k, mask = info[i]
        assert rec["phase"] == phase and all(rec[key] == v for key, v in tag.items())
        assert rec["table"] == TABLES[i]["sha256"] and rec["codes_checked"] == m//64
        count += rec["codes_checked"]
        detail = dict(pos=i, layer=tag["layer"], name=tag["name"], sha256=digest(path))
        subtotal = 0
        if phase != "row":
            detail["sparse"] = rank_test(rec["sparse"], m, k, phase)
            subtotal += rec["rank_s"]
        if phase != "thin":
            detail["size"] = size_test(rec, m, k, mask[phase])
            subtotal += rec["build_s"] + rec["test"]["elapsed_s"]
        assert 0 < subtotal <= rec["measured_s"]
        details.append(detail)
    computed = dict(scheduled=N, completed=N, missing=[], rows=details, times=timing, code_checks=count)
    if phase != "row":
        sparse = [z["sparse"] for z in details]
        passed = [z for z in sparse if "minor" in z]
        ids = [i for i, z in enumerate(sparse) if "minor" not in z]
        computed["sparse"] = dict(certified=len(passed), unknown=ids,
                                  rank_cap=Counter(str(z["rank"]) for z in passed),
                                  primes=Counter(str(z["prime"]) for z in passed),
                                  rank_test_s=fsum(z["rank_s"] for z in records))
        print(phase, "rank successes", len(passed), "unresolved", ids)
    if phase != "thin":
        tests = [r["test"] for r in records]
        radius = []
        for value in RADII:
            y = sum(t["upper"] < value for t in tests)
            n = sum(t["lower"] > value for t in tests)
            assert y + n == N
            radius.append(dict(radius=value, all_strict=y, excluded=n, uncertain=0, missing=0))
        groups = sum(m // tests[i]["width"] for i, (_,m,_,_) in enumerate(info))
        computed["size"] = dict(
            certified=N, unknown=[], radius=radius, upper=summary([t["upper"] for t in tests]),
            max_gap=max(t["upper"]-t["lower"] for t in tests),
            solve_s=fsum(t["solve_s"] for t in tests),
            verification_s=fsum(t["verified_s"] for t in tests),
            build_s=fsum(z["build_s"] for z in records),
            witness_count=N, witness_over_cap=0, wrong_direct=0, wrong_factored=0,
            checked_groups=groups, residual=summary([t["witness"]["fixed_residual"] for t in tests]))
        print(phase, "strict", [z["all_strict"] for z in radius],
              "max upper", max(t["upper"] for t in tests), "groups", groups)
    assert computed == report
    print(phase, "setups", len(starts), "weight code checks", count,
          "setup plus item walls %.6f s" % timing["setup_plus_wall_s"])
    return records


def followup(driver, fields, limit):
    file = D / (driver + ".json")
    data = read(file)
    assert data["activation"] == CAP["activation_sha256"] and data["sources"] == SRC
    assert data["code"] == digest(S / (driver + ".py"))
    setup(data["run"], data["setup_s"])
    assert 0 < data["peak_kib"] < 8388608
    parts = times(data["results"], ("read", "encode", "check", *fields), "all")
    assert data["setup_s"] + fsum(z["all_s"] for z in data["results"]) <= data["wall_s"] < limit
    return data, dict(parts, wall=data["wall_s"], setup=data["setup_s"],
                      sha256=digest(file), peak_kib=data["peak_kib"])


def supplements(info, runs):
    d, dt = followup("deficiency", ("basis", "response"), 120)
    o, ot = followup("obstruction", ("fixed", "wider"), 240)
    assert o["previous"] == dt["sha256"] and o["checked"] == N
    assert d["checked"] == dict(tile=N, thin=N)
    original, recheck, thin = {}, [], {}
    for phase in ("tile", "thin"):
        failures = []
        for i, r in enumerate(runs[phase]):
            sp = r["sparse"]
            if sp["certified"]:
                continue
            failures.append(i)
            if phase == "thin":
                thin[i] = sp
            if all(t == "activation minor" for _, t in sp["failed"]):
                recheck.append((phase, i))
        original[phase] = failures
    assert original == d["failures"] and recheck == [("tile", 87), ("thin", 87)]
    span = []
    for (phase,i), r in zip(recheck, d["results"], strict=True):
        path = filename(phase,i)
        assert r["source"] == path.name and r["pos"] == i and r["parent"] == digest(path)
        _, m, k, _ = info[i]
        result = rank_test(r["sparse"], m, k, phase)
        f = r["frame"]
        unique(f["basis"], 64)
        unique(f["pivots"], 64 + result["rank"])
        assert len(f["basis"]) == len(f["pivots"]) == f["rank"] == result["activation_rank"]
        assert f["columns"] == f["nonzero_distinct"] == 64 and f["rank"] < 64
        assert valid_hash(f["echelon"]) and r["sparse"]["frame"]["keep"] == f["basis"]
        assert r["sparse"]["frame"]["pivots"] == f["pivots"]
        span.append(dict(pos=i, phase=phase, dim=f["rank"], distinct=64, **result))
        if phase == "thin":
            thin[i] = r["sparse"]
        print("basis", phase, i, "dimension", f["rank"], "response", result["minor"])
    todo = [i for i, f in thin.items() if not f["certified"]]
    assert all(all(t == "response pivot" for _,t in thin[i]["failed"]) for i in todo)
    assert todo == [r["pos"] for r in o["results"]]
    rows, blocked, open_ids, new, other = [], [], [], [], []
    worse, better = [], []
    for r in o["results"]:
        i = r["pos"]
        path = filename("thin",i)
        assert r["source"] == path.name and r["parent"] == digest(path)
        tag, m, k, _ = info[i]
        s = thin[i]["s"]
        z = r["fixed"]
        for key in ("zero_delta", "zero_left", "in_span", "blocked"):
            unique(z[key], m)
        assert not z["zero_left"] and not z["in_span"] and z["exact_tests"] == 0
        assert z["blocked"] == z["zero_delta"]
        screen = z["screen"]
        unique(screen["pivots"], 64+s)
        assert screen["p"] == P[0] and 0 < screen["det"] < P[0]
        assert len(screen["pivots"]) == (1 if i in (0,1) else 64)
        if s == 1:
            ft = runs["tile"][i]["sparse"]["frame"]
            assert all(screen[t] == ft[t] for t in ("pivots", "det"))
        w = rank_test(r["wider"], m, k, "wide")
        (new if "minor" in w else other).append(i)
        row = dict(pos=i, layer=tag["layer"], name=tag["name"], rank=s, larger=w.get("minor"),
                   zero_left=0, in_span=0, zero_delta=len(z["zero_delta"]), blocked=len(z["blocked"]))
        if z["blocked"]:
            blocked.append(i)
            j = z["blocked"][0]
            twice = F(z["twice_constant"])
            assert twice != 0 and (twice * (1 << 157)).denominator == 1
            bit = int(twice < 0)
            mask = int(z["excluded_mask"], 16)
            assert z["first"] == j and z["bit"] == bit and ((mask >> j) & 1) != bit
            assert mask == (0 if bit else 1 << j)
            row.update(first=j, bit=bit, excluded=hex(mask))
            # Post hoc comparison only for the first fixed bit saved per projection.
            raw = gzip.decompress((T / TABLES[i]["file"]).read_bytes())
            costs = json.loads(raw)["costs"]
            choices = costs["rows"][j]
            deltas = [a-b for a, b in zip(choices[bit], choices[1-bit], strict=True)]
            if i == 39:
                assert (j, twice) == (4413, F(-1781,8388608))
                assert costs["gcd"] * F(2)**costs["unit"] == F(2)**-106
                assert deltas == [93555407595940466599207238631424,
                                  83885274108673831807363863019520]
            assert min(deltas) > 0 or max(deltas) < 0
            conflict = min(deltas) > 0
            assert ((info[i][3]["row"] >> j & 1) != bit) == conflict
            (worse if conflict else better).append(i)
        else:
            open_ids.append(i)
        rows.append(row)
    yes = N - len(todo)
    print("original support after basis", yes, "certified", len(blocked), "blocked",
          sum(x["blocked"] for x in rows), "rows, unresolved", open_ids)
    print("changed split", len(new), "certified", len(set(new) & set(blocked)),
          "among blocked, unresolved", other)
    print("first forced bit strictly worse for both products", worse)
    print("first forced bit strictly better for both products", better)
    print("altered split passes within the strictly worse set", sorted(set(worse) & set(new)))
    print("supplement walls %.6f s and %.6f s" % (dt["wall"], ot["wall"]))
    return dict(original=original, span=span, rows=rows, inconclusive=len(todo),
                original_yes=yes, original_no=len(blocked),
                total_blocked=sum(r["blocked"] for r in rows), wider_succeeds=len(new),
                costs=dict(deficiency=dt, obstruction=ot))


def examples():
    # 64 rows in 130 coordinates. Each original row has distinct coordinates (8, 1).
    # Exact binary16 scale and W4 clipping. All other entries are zero.
    sc = F(585,512)
    assert abs(F(8,7)-sc) < F(1,2048)
    u = [min(round(x/sc),7)*sc for x in (8,1)]
    v = [min(x,7) for x in (8,1)]
    assert u == [F(4095,512), sc] and v == [7,1]
    def diff(dy):
        return sum((x-b)**2-(x-a)**2 for x,a,b in zip((8,1+dy),u,v))
    assert diff(0) == F(128407,131072) and diff(-8) == diff(0)-2*F(73,64) < 0
    # Example A picks x_i=1 for each requested bit one and 0 otherwise.
    # Every column of B is 127*(e65+e130). The new direction has entries -1,1,...,1.
    right = [-1]+[1]*65
    assert 127*(right[0]+right[-1]) == 0
    assert (127*u[1]-127)**2 > 0 == (127*v[1]-127)**2
    assert pow(73*pow(64,-1,P[0]),64,P[0]) == 1807
    # Example B uses active input indices 2,...,65 and H supported there and at 66.
    # The first 64 columns omit row 64. Columns 2,...,65 give a diagonal minor.
    response = [8*(v[1]-u[1])]*64
    left = list(range(2,66))
    assert len(set(left) & set(range(1,65))) == 63
    assert prod(response) == F(73,64)**64 and diff(-8) < 0 < diff(0)
    print("W4A8 controls, fixed bit 0, altered split determinant 1807 mod 65521, leading rank 63 of 64")


def main():
    shear = read(ROOT / "reports/shear.json")
    assert shear["plan"] == digest(ROOT / "plans/shear.md")
    assert set(shear["phases"]) == set(BATCH)
    info = [targets(i) for i in range(N)]
    runs = {phase: stage(phase,info,shear["phases"][phase]) for phase in BATCH}
    assert all(t["split"] == r["split"] and t["test"]["upper"] < r["test"]["lower"]
               for t,r in zip(runs["tile"],runs["row"],strict=True))
    support = supplements(info, runs)
    assert support == read(ROOT / "reports/support.json")
    total = fsum(x["times"]["setup_plus_wall_s"] for x in shear["phases"].values())
    total += fsum(x["wall"] for x in support["costs"].values())
    print("combined receipt clocks %.6f s" % total)
    examples()
    print("PASS for archived receipts. Raw factors, kernels and worker clocks were not rerun.")


if __name__ == "__main__":
    main()
