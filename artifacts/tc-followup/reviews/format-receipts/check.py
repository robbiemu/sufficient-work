"""Independent scalar checks on the archived receipts. No matrix certificates are replayed."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from math import isclose, isfinite
from pathlib import Path
from subprocess import run, PIPE
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Assertions required")

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "calibration"
LAYERS = [0, 12, *range(1, 12), *range(13, 24)]
MAPS = [("q", 896), ("k", 128), ("v", 128), ("o", 896),
        ("gate", 4864), ("up", 4864), ("down", 896)]
FEES = {"rotated": 0, "4": 16, "1": 0, "2": 14, "space": 0}


def load(path):
    raw = (C / path).read_bytes()
    data = gzip.decompress(raw) if path.endswith(".gz") else raw
    return json.loads(data), sha256(raw).hexdigest()


def replay():
    with TemporaryDirectory(dir=HERE) as td:
        for name, target, flags in (("rotation", "tmp1", []), ("finite", "tmp2", ["--finite"])):
            path = Path(td) / target
            run([sys.executable, "-B", C / "format_summary.py", C, path, *flags],
                check=True, stdout=PIPE)
            assert path.read_bytes() == (C / f"{name}_summary.json").read_bytes()
            print(name, "summary reproduced", sha256(path.read_bytes()).hexdigest())
    test = run([sys.executable, "-B", C / "test_finite.py"], check=True, stdout=PIPE)
    assert test.stdout == (C / "test_finite.txt").read_bytes()
    print("test_finite.py matched its transcript")


def step(word):
    assert type(word) is int and 0 <= word < 65536
    return F((256 + (word & 255)) << (word >> 8), 1 << 136)


def envelope(env):
    a = F(env["left"])
    b, h = [list(map(F, env[key])) for key in ("right", "residual")]
    assert len(b) == len(h) == 2 and min(a, *b, *h) >= 0
    # Validate the saved sum of upper roots using only scalar inequalities.
    u = F(env["bound"])
    x, y = a * max(b), 64 * max(h)
    def enough(z):
        t = z*z - x - y
        return z >= 0 and t >= 0 and t*t >= 4*x*y
    assert enough(u) and not enough(u - F(9, 1 << 96))
    return u


def verify(label, m, E, column, entry, row, env):
    case, trial = entry["format"], entry["trial"]
    word = case["word"]
    assert case["available"] and trial["index"] == [64, 4, word]
    assert (case["width"], case["bits"]) == (64, 4)
    n = 1 if label == "space" else int(label) if label != "rotated" else None
    inv = F(1, n) if n else F(0)
    a = 1 + 2*inv**2
    W, V = (15 - inv)/2, (255 - inv)/2
    if n:
        assert case["states"] == n and case["shift_bits"] == FEES[label]
        assert [F(case[k]) for k in ("W", "V", "a")] == [W, V, a]
    p, q = a*m/12, a*32/12
    u, v = F(347*(256*m-1).bit_length(), 125*m), F(347*14, 250*64)
    assert max(u, v) < 1 and W**2 >= p*u and case["refined"]
    P = 64*W**2/(p*u)
    need = 64*max(E)/(64+P)**2
    if label == "space":
        upper = envelope(env)
        need = max(min(upper**2, j*max(E))/(j+P)**2 for j in range(1, 65))
    assert need > v*q*column/(4*V**2) and case["binding"] == row["binding"] == "weight"
    s2 = p*q*step(word)**2
    assert word > 0 and p*q*step(word-1)**2 < need <= s2
    assert word == row["word"] and step(word) == F(case["step"]) and s2 == F(case["sigma2"])
    assert case["guaranteed"] == row["screen"] == (4096*s2 <= min(E))
    assert case["constant_exceeds"] == (256*s2 > min(E))
    assert case["sign_bits"] == row["m"] == m and row["shift"] == FEES[label]
    bits = 16 + m + FEES[label] + 64*m*4 + 64*64*8
    assert case["payload"] == row["size"] == bits < 1024*m == row["raw"] == case["raw"]
    assert case["small"] and row["small"]

    cert, num = trial["cert"], trial["numeric"]
    lo, hi = F(cert["lower"]), F(cert["upper"])
    assert F(cert["eta"]) >= 1 and 64*s2/min(E) <= lo <= hi
    assert hi-lo <= F(1, 100000) and cert["tight"]
    verdict = "yes" if 4*hi <= 1 else "no" if 4*lo > 1 else "unknown"
    assert verdict != "unknown" and verdict == row["verdict"] == cert["resolved"]
    assert [float(lo), float(hi), float(hi-lo)] == [row[k] for k in ("low", "high", "gap")]
    t = F(num["price"], 1 << 42)
    assert 0 <= t == row["price"] <= 1 and trial["trial"]["price"] == num["price"]
    L = list(map(F, num["losses"]))
    value = (t*L[0] + (1-t)*L[1])/(t*E[0] + (1-t)*E[1])
    assert lo - F(1, 10**10) <= value <= hi + F(1, 10**10)
    assert all(isclose(value, v, rel_tol=1e-10) for v in (num["relative"], row["minimax"]))
    equal = max(F(y)/e for y, e in zip(num["equal"], E, strict=True))
    assert isclose(equal, row["equal"], rel_tol=1e-12) and (4*equal <= 1) == (verdict == "yes")
    return lo, hi


def sample(z, entry, E, row):
    case, num = entry["format"], entry["trial"]["numeric"]
    assert z["valid"] and z["bits"] == case["payload"] and z["decode_errors"] == 0
    assert z["rank"] == num["equal_rank"] and z["word"] == case["word"]
    assert set(z["tests"]) == {"balance", "inverse", "left", "product", "restore", "right", "support"}
    assert all(0 <= t < 1e-8 for t in z["tests"].values())
    for k in ("inner", "outer"):
        assert len(z[k]) == 1 and 0 <= z[k][0] == row[k] <= 1
    assert all(isfinite(u) and u >= 0 for k in ("bias", "realized", "losses") for u in z[k])
    err = max(abs(v/w - 1) for v, w in zip(z["losses"], num["equal"], strict=True))
    assert err == row["pair_error"] < 1e-8 and abs(sum(z["losses"])/(2*z["support"])-1) < 1e-8
    assert row["realized"] == [v/float(e) for v, e in zip(z["realized"], E, strict=True)]


def audit(emit=False):
    rot, _ = load("rotation_summary.json")
    fin, _ = load("finite_summary.json")
    examples, pin = load("finite-sample.json")
    assert pin == fin["sample_digest"] and len(examples["code"]) == 21
    assert set(rot["rows"]) == {"rotated"} and set(fin["rows"]) == {"4", "1", "2", "space"}
    endpoints = {k: [] for k in FEES}
    hashes = []
    for j, layer in enumerate(LAYERS):
        old, a = load(f"clipping/layer-{layer:02}.json.gz")
        gram, b = load(f"lattice-gram/gram-{layer:02}.json.gz")
        cont, c = load(f"rotated/bound-{layer:02}.json.gz")
        alt, d = load(f"finite-prices/finite-{layer:02}.json.gz")
        assert old["number"] == gram["layer"] == layer and gram["pin"] == a
        assert cont["inputs"] == dict(layer=layer, clip=a, gram=b, code=rot["code"])
        assert alt["inputs"] == dict(layer=layer, clip=a, gram=b, code=fin["code"], seed=c)
        for s, h, base in ((rot, c, None), (fin, d, c)):
            assert s["inputs"][str(layer)] == dict(clip=a, gram=b, receipt=h, seed=base)
        if j < 2:
            pins = examples["inputs"][str(layer)]
            assert (pins["clip"], pins["gram"]) == (a, b)
            assert all(examples["code"][k] == v for k, v in gram["code"].items())
        for i, (name, m) in enumerate(MAPS, j*7):
            key, pos = name + "_proj", str(i)
            data, g, result = old["rows"][key], gram["data"][key], alt["results"][key]
            meta = data["lattice"]
            assert data["pos"] == g["pos"] == i and meta["m"] == data["shape"][0] == m
            assert rot["maps"][pos] == dict(name=key, layer=layer)
            assert fin["maps"][pos] == dict(name=key, layer=layer, same_header=False)
            assert meta["exponent"] == g["powers"] and len(g["numerators"]) == 2080
            diag = [g["numerators"][k*(129-k)//2] for k in range(64)]
            assert min(diag) >= 0 and max(diag) == meta["largest_column_sq"]
            assert [sum(diag[:32]), sum(diag[32:])] == meta["frobenius_sq"]
            unit = F(2)**g["powers"]
            E = [unit*z for z in meta["frobenius_sq"]]
            assert min(E) > 0
            cases = result["cases"]
            assert result["same"] is False and cases["space"]["format"]["word"] < cases["1"]["format"]["word"]
            entries = dict(cases, rotated=cont["results"][key])
            assert entries.keys() == FEES.keys()
            for label in FEES:
                entry = entries[label]
                row = (rot if label == "rotated" else fin)["rows"][label][pos]
                bounds = verify(label, m, E, max(diag)*unit, entry, row, result["envelope"])
                endpoints[label].append(bounds)
                payload = json.dumps(entry["trial"]["trial"], sort_keys=True, separators=(",", ":")).encode()
                hashes.append(f"{sha256(payload).hexdigest()}  {i:03}/{label}\n")
            assert endpoints["space"][-1][1] < endpoints["1"][-1][0]
            if j < 2:
                example = examples["rows"][pos]
                assert (example["key"], example["layer"]) == (key, layer)
                sample(example["result"], cases["4"], E, fin["samples"][pos])

    assert len(hashes) == 840
    manifest = "".join(hashes).encode("ascii")
    if emit:
        sys.stdout.buffer.write(manifest)
        return
    print("840 proposal hashes", sha256(manifest).hexdigest())
    for label, bounds in endpoints.items():
        s = rot if label == "rotated" else fin
        rows = s["rows"][label]
        assert len(bounds) == len(rows) == 168
        for group, indices in (("all", range(168)), ("development", range(14)), ("comparison", range(14, 168))):
            record = s["summary"][label][group]
            passed = [i for i in indices if 4*bounds[i][1] <= 1]
            missed = [i for i in indices if 4*bounds[i][0] > 1]
            failed = [i for i in indices if not rows[str(i)]["screen"]]
            verdicts = Counter(rows[str(i)]["verdict"] for i in indices)
            assert dict(verdicts) == record["verdict"] and len(passed) == record["equal_meets"]
            assert missed == record["missed"] and failed == record["screen_fail"]
            assert record["screen"] + len(failed) == record["small"] == record["maps"] == len(indices)
            worst = max(indices, key=lambda i: bounds[i][1])
            width, widest = max((bounds[i][1]-bounds[i][0], i) for i in indices)
            assert worst == record["worst"] and float(bounds[worst][1]) == record["largest_upper"]
            assert float(width) == record["gap"]
            for k, field in (("size", "bits"), ("shift", "shifts"), ("m", "signs"), ("raw", "raw")):
                assert sum(rows[str(i)][k] for i in indices) == record[field]
            print(label, group, "screen", record["screen"], "yes", len(passed), "no", missed,
                  "bits", record["bits"], "max upper", worst, f"{float(bounds[worst][1]):.12g}",
                  "max gap", widest, f"{float(width):.12g}")
    z = list(fin["samples"].values())
    assert len(z) == 14
    print("N4 development maxima", *(f"{max(x[k] for x in z):.12g}" for k in ("inner", "outer", "error", "pair_error")),
          "draw ratio", f"{max(max(x['realized']) for x in z):.12g}")
    for i in (101, 157):
        print("position", i, "one state then subspace",
              *(f"{float(x):.12g}" for k in ("1", "space") for x in endpoints[k][i]))


if __name__ == "__main__":
    if sys.argv[1:] == ["--trial-hashes"]:
        audit(emit=True)
    else:
        assert len(sys.argv) == 1
        replay()
        audit()
