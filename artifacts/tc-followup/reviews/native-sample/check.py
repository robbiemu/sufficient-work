"""Scalar receipt audit and sixteen small equal-price spectral cross-checks."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import median
import sys

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

X = Path(__file__).resolve().parents[2]
C = X / "calibration"
NIGHT = X.parent / "tc-overnight"
LAYERS = (0, 12, *range(1, 12), *range(13, 24))
MAPS = (("q", "qkv", 896, 896), ("k", "qkv", 128, 896), ("v", "qkv", 128, 896),
        ("o", "o", 896, 896), ("gate", "gate_up", 4864, 896), ("up", "gate_up", 4864, 896),
        ("down", "down", 896, 4864))
SAMPLES = (*range(14), 101, 157)
METHODS = ("flat", "cubic")


def read(name):
    raw = (C / name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw), sha256(raw).hexdigest()


def pins(code):
    roots = (C, X / "plans", X / "worker", NIGHT / "shared", NIGHT / "checks", NIGHT / "t")
    for name, digest in code.items():
        path, = [p / name for p in roots if (p / name).is_file()]
        assert sha256(path.read_bytes()).hexdigest() == digest, name


def step(word):
    assert type(word) is int and 0 <= word < 65536
    e, j = divmod(word, 256)
    return F((256 + j) << e, 1 << 136)


def verify(method, m, energies, column, entry, row):
    fmt, trial = entry["format"], entry["trial"]
    word = fmt["word"]
    u = F(347 * (256*m - 1).bit_length(), 250*m)
    if method == "cubic":
        u = min(u, F({128: 434, 896: 473, 4864: 505}[m]**2, 10000*m))
    alpha = 1 / (8 + 1568 / (m*u))
    required = max(energies)*alpha**2
    assert required > F(8 * 2429, 8000 * 254**2) * column
    s2 = 2*m*step(word)**2
    assert 2*m*step(word-1)**2 < required <= s2
    bits = 16 + m + 64*m*4 + 64**2*8
    screen = 4096*s2 <= min(energies)
    assert 256*s2 <= min(energies) and bits < 1024*m
    assert fmt == dict(method=method, u=str(u), alpha=str(alpha), V="127", W="7", a="3",
                       width=64, bits=4, payload=bits, raw=1024*m, small=True, sign_bits=m,
                       states=1, shift_bits=0, binding="weight", available=True, word=word,
                       step=str(step(word)), sigma2=str(s2), guaranteed=screen, constant_exceeds=False)
    assert trial["index"] == [64, 4, word]
    cert, n, w = trial["cert"], trial["numeric"], trial["trial"]
    lo, hi = F(cert["lower"]), F(cert["upper"])
    assert F(cert["eta"]) >= 1 and 64*s2/min(energies) <= lo <= hi
    assert cert["tight"] and hi-lo <= F(1, 100000)
    verdict = "yes" if 4*hi <= 1 else "no" if 4*lo > 1 else "unknown"
    assert verdict == cert["resolved"] == "yes"
    assert w["price"] == n["price"] and 0 <= w["price"] <= 2**42
    assert 0 <= n["rank"] <= 64 and 0 <= n["equal_rank"] <= 64 and 2 <= n["evaluations"] <= 46
    assert w["Q"][0] + w["X"][0] >= 0
    for field in ("Q", "X"):
        assert len(w[field][1]) == 64*n["rank"] and all(type(y) is int for y in w[field][1])
    t = F(w["price"], 2**42)

    def blend(values):
        a, b = map(F, values)
        return t*a + (1-t)*b

    priced = blend(n["losses"]) / blend(energies)
    equal = max(F(p)/e for p, e in zip(n["equal"], energies, strict=True))
    assert 0 < equal < F(1, 4) and isclose(equal, row["equal"], rel_tol=1e-13)
    for p, e, v in zip(n["losses"], energies, n["ratios"], strict=True):
        assert 0 < v < 0.25 and isclose(F(p)/e, v, rel_tol=1e-12)
    assert isclose(priced, n["relative"], rel_tol=1e-12)
    assert isclose(priced, row["minimax"], rel_tol=1e-12)
    assert lo-F(1, 10**10) <= priced <= hi+F(1, 10**10)
    assert row == dict(screen=screen, word=word, size=bits, raw=1024*m, small=True, m=m, shift=0,
                       price=float(t), binding="weight", rank=n["rank"], low=float(lo), high=float(hi),
                       gap=float(hi-lo), verdict=verdict, minimax=row["minimax"], equal=row["equal"])
    return lo, hi


def sample(i, gram, E, entry, record, out):
    z = record["result"]
    fmt, num = entry["format"], entry["trial"]["numeric"]
    assert z["valid"] is True and z["decode_errors"] == 0 and z["bits"] == fmt["payload"]
    assert z["word"] == fmt["word"] and z["rank"] == num["equal_rank"]
    assert set(z["tests"]) == {"left", "right", "inverse", "balance", "product", "support", "restore"}
    assert all(0 <= v < 1e-8 for v in z["tests"].values()) and z["tests"]["restore"] == 0
    for k in ("inner", "outer"):
        assert len(z[k]) == 1 and 0 <= z[k][0] <= 1
    for k in ("losses", "bias", "fixed", "realized"):
        assert len(z[k]) == 2 and all(isfinite(v) and v >= 0 for v in z[k])
    assert abs(sum(z["losses"])/(2*z["support"])-1) < 1e-8
    err = max(abs(p/q-1) for p, q in zip(z["losses"], num["equal"], strict=True))
    assert err < 1e-8
    assert out == dict(i=i, valid=True, outer=z["outer"][0], inner=z["inner"][0],
                       trial_counts=[1, 1], error=max(z["tests"].values()), pair_error=err,
                       all_plus=max(z["fixed"]), all_plus_pair=z["fixed"],
                       realized=[v/float(e) for v, e in zip(z["realized"], E, strict=True)])

    # In the right singular frame the bias uses r^2 and the ridge loss uses r.
    G = np.zeros((64, 64))
    G[np.triu_indices(64)] = np.ldexp(np.array(gram["numerators"], float), gram["powers"])
    G += np.triu(G, 1).T
    lam, V = np.linalg.eigh(G)
    s2 = float(F(fmt["sigma2"]))
    active = lam > 2*s2
    assert active.sum() == z["rank"]
    scale = np.sqrt(np.maximum(1., lam/(2*s2)))
    mass = (V**2).reshape(2, 32, 64).sum(axis=1)
    bias = mass @ (lam/scale**2)
    loss = mass @ (lam/scale) + s2*scale.sum()
    for expected, recorded in ((bias, z["bias"]), (loss, z["losses"]), (loss, num["equal"]),
                               (loss.mean(), z["support"])):
        np.testing.assert_allclose(expected, recorded, rtol=1e-9, atol=0)


def groups(s, label, bounds):
    over = [(F(s["rows"][label][str(i)]["minimax"])-hi, i) for i, (_, hi) in enumerate(bounds)]
    excess, position = max(over)
    assert 0 < excess < F(2, 10**15)
    print(label, "numerical estimates above exact upper", sum(v > 0 for v, _ in over),
          "largest excess", f"{float(excess):.9g}", "at", position)
    for group, ix in (("all", range(168)), ("development", range(14)), ("comparison", range(14, 168))):
        rows = {i: s["rows"][label][str(i)] for i in ix}
        g = s["summary"][label][group]
        assert g["maps"] == g["small"] == g["equal_meets"] == len(ix)
        assert g["verdict"] == {"yes": len(ix)} and g["missed"] == []
        assert g["screen_fail"] == [i for i in ix if not rows[i]["screen"]]
        assert g["screen"] == len(ix)-len(g["screen_fail"])
        for dst, src in (("bits", "size"), ("raw", "raw"), ("signs", "m"), ("shifts", "shift")):
            assert g[dst] == sum(r[src] for r in rows.values())
        for k in ("rank", "price", "minimax", "equal"):
            v = [r[k] for r in rows.values()]
            assert g[k] == [min(v), median(v), max(v)]
        high, worst = max((bounds[i][1], i) for i in ix)
        gap = max(bounds[i][1]-bounds[i][0] for i in ix)
        assert (g["worst"], g["largest_upper"], g["gap"]) == (worst, float(high), float(gap))
        print(label, group, "screen", g["screen"], "brackets", len(ix), "worst", worst,
              "upper", f"{float(high):.12g}", "gap", f"{float(gap):.12g}", "bits", g["bits"], "raw", g["raw"])


def audit(emit):
    s, digest = read("native_summary.json")
    a, pin = read("native-sample.json")
    old, _ = read("finite_summary.json")
    capture, _ = read("qwen-capture.json")
    build, _ = read("kernel-build.json")
    choice, choice_pin = read("clip-choice.json")
    assert capture["banks"] == read("../plans/qwen-pins.json")[0]["validation"]
    assert pin == s["sample_digest"]
    assert len(s["code"]) == 12 and len(a["code"]) == 23
    pins(s["code"])
    pins(a["code"])
    assert set(a["rows"]) == set(s["samples"]) == set(map(str, SAMPLES))
    assert set(a["inputs"]) == {"0", "12", "14", "22"}
    assert set(s["inputs"]) == set(map(str, LAYERS))
    assert set(s["maps"]) == set(map(str, range(168)))
    assert all(s["rows"][k].keys() == s["maps"].keys() for k in METHODS)
    assert set(s["rows"]) == set(s["summary"]) == set(METHODS)
    clock = Counter(sample_setup=a["setup"], sample_total=a["seconds"])
    bounds = {k: [] for k in METHODS}
    hashes = []
    for offset, j in enumerate(LAYERS):
        src, p = read(f"clipping/layer-{j:02}.json.gz")
        gram, q = read(f"lattice-gram/gram-{j:02}.json.gz")
        receipt, r = read(f"native-prices/native-{j:02}.json.gz")
        assert src["number"] == gram["layer"] == j and gram["pin"] == p
        assert src["code"]["inputs"] == capture["digest"] and src["code"]["tiles.so"] == build["binary"]
        assert src["code"]["tiles.cpp"] == build["source"]
        assert src["code"].get("clip-choice.json") == (choice_pin if offset >= 2 else None)
        assert src["plan"] == (choice["thresholds"] if offset >= 2 else None)
        assert all(src["code"][k] == v for k, v in gram["code"].items() if k != "product_gram.py")
        assert all(a["code"][k] == v for k, v in gram["code"].items())
        assert receipt["inputs"] == dict(layer=j, clip=p, gram=q, code=s["code"])
        assert s["inputs"][str(j)] == dict(clip=p, gram=q, receipt=r)
        assert [old["inputs"][str(j)][k] for k in ("clip", "gram")] == [p, q]
        if str(j) in a["inputs"]:
            bank = a["inputs"][str(j)]
            assert (bank["clip"], bank["gram"]) == (p, q) and bank["read"] > 0
            clock["read"] += bank["read"]
        assert len(receipt["results"]) == len(src["rows"]) == len(gram["data"]) == 7
        clock["generation"] += receipt["seconds"]
        used = 0.
        for i, (name, bank, m, d) in enumerate(MAPS, 7*offset):
            k, pos = name+"_proj", str(i)
            row, g, result = src["rows"][k], gram["data"][k], receipt["results"][k]
            meta = row["lattice"]
            assert g["pos"] == row["pos"] == i and row["shape"] == [m, d] and meta["m"] == m
            assert row["bank"] == f"b{j:02}_{bank}" and row["bank"] in capture["banks"]
            assert s["maps"][pos] == dict(layer=j, name=k)
            assert old["maps"][pos] == dict(layer=j, name=k, same_header=False)
            for tag, fee in (("1", 0), ("space", 0), ("4", 16)):
                base = old["rows"][tag][pos]
                assert (base["m"], base["raw"], base["shift"]) == (m, 1024*m, fee)
                assert base["size"] == result["cubic"]["format"]["payload"] + fee
            assert len(g["numerators"]) == 2080 and g["powers"] == meta["exponent"] == 2*row["check"]["unit"]
            diag = [g["numerators"][n*(129-n)//2] for n in range(64)]
            assert min(diag) >= 0 and max(diag) == meta["largest_column_sq"]
            assert [sum(diag[:32]), sum(diag[32:])] == meta["frobenius_sq"]
            unit = F(2)**g["powers"]
            E = [unit*v for v in meta["frobenius_sq"]]
            assert min(E) > 0 and set(result) == set(METHODS)
            for label in METHODS:
                entry = result[label]
                bounds[label].append(verify(label, m, E, max(diag)*unit, entry, s["rows"][label][pos]))
                raw = json.dumps(entry["trial"]["trial"], sort_keys=True, separators=(",", ":")).encode()
                hashes.append(f"{sha256(raw).hexdigest()}  {i:03}/{label}\n")
                for stage in ("estimate", "exact"):
                    seconds = entry["trial"][stage+"_seconds"]
                    assert seconds > 0
                    used += seconds
                    clock[label+"_"+stage] += seconds
            assert result["cubic"]["format"]["word"] < result["flat"]["format"]["word"]
            assert bounds["cubic"][i][1] < bounds["flat"][i][0]
            if i in SAMPLES:
                rec = a["rows"][pos]
                assert (rec["key"], rec["layer"]) == (k, j)
                sample(i, g, E, result["cubic"], rec, s["samples"][pos])
                times = {h: rec["result"][h] for h in ("table", "assemble", "decode")}
                assert min(times.values()) >= 0 and 0 < sum(times.values()) < rec["sample_time"]
                assert rec["proof_time"] > 0
                clock.update(times, reconstruction=rec["sample_time"], regenerate=rec["proof_time"])
        assert used < receipt["seconds"] and receipt["peak"] > 0

    manifest = "".join(hashes).encode("ascii")
    if emit:
        sys.stdout.buffer.write(manifest)
        return
    print("summary", digest, "sample", pin, "worker NumPy", a["numpy"])
    print(len(hashes), "ordered proposal hashes", sha256(manifest).hexdigest())
    for label in METHODS:
        groups(s, label, bounds[label])
    for label, missed in (("1", [101, 157]), ("space", [157])):
        assert [i for i in range(168) if old["rows"][label][str(i)]["verdict"] != "yes"] == missed
    print("DCT inputs match. Cubic steps are smaller. Each cubic upper endpoint lies below the basic lower.")
    samples = [s["samples"][str(i)] for i in SAMPLES]
    maxima = {k: max(y[k] for y in samples) for k in ("error", "pair_error", "inner", "outer")}
    failed = [y["i"] for y in samples if y["all_plus"] > 1]
    assert failed == [4, 11] and max(max(y["realized"]) for y in samples) < .25
    assert s["sample_summary"] == dict(n=16, valid=16, first_try=16, invalid=[], realized_fail=[],
                                       all_plus_fail=failed, **maxima)
    print("16 valid first attempts, all-plus failures", failed, "maxima", maxima)
    print("Independent equal-price losses and bias from 16 small Grams agree within 1e-9 relative.")
    print("Position, all-plus weight ratio, draw ratios 1 and 2")
    for y in samples:
        print(y["i"], *(f"{v:.9f}" for v in (y["all_plus_pair"][0], *y["realized"])))
    assert s["timing"] == dict(clock) and a["peak"] > 0
    for total, parts in (("generation", ("flat_exact", "cubic_exact", "flat_estimate", "cubic_estimate")),
                         ("sample_total", ("sample_setup", "read", "regenerate", "reconstruction")),
                         ("reconstruction", ("table", "assemble", "decode"))):
        remainder = clock[total]-sum(clock[k] for k in parts)
        assert remainder > 0
        print(total, f"{clock[total]:.9f}", *[f"{k} {clock[k]:.9f}" for k in parts],
              "remainder", f"{remainder:.9f}")


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--trial-hashes"])
    audit(bool(sys.argv[1:]))
