"""Read the archived receipts without importing the experiment or running a solver."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import fsum, isclose, ldexp
from pathlib import Path
import gzip
import json


X = Path(__file__).resolve().parents[2]
C = X / "calibration"
OLD = X.parent / "tc-overnight"
SUMMARY = "62adb1d261b367a20f0da87f61d5ced8fe6bd3ce6c1fa248af97ae34570773bb"
ORDER = [0, 12, *range(1, 12), *range(13, 24)]
SHAPES = [("q", "qkv", 896, 896), ("k", "qkv", 128, 896), ("v", "qkv", 128, 896),
          ("o", "o", 896, 896), ("gate", "gate_up", 4864, 896),
          ("up", "gate_up", 4864, 896), ("down", "down", 896, 4864)]
FORMATS = [(r, b) for r in (64, 256) for b in (4, 6, 8)]
QUARTER = F(1, 4)


def read(path):
    return json.loads(path.read_bytes())


def receipt(path):
    raw = (C / path).read_bytes()
    return json.loads(gzip.decompress(raw)), sha256(raw).hexdigest()


def hashes(stamps):
    for name, digest in stamps.items():
        src, = [p / name for p in (C, X / "plans", X / "worker", OLD / "checks",
                                   OLD / "shared", OLD / "t") if (p / name).is_file()]
        assert sha256(src.read_bytes()).hexdigest() == digest


def passes(energy, s2, width, k):
    """Compare [r s² + k f(E/k)]/E to 1/4 using integers and rationals."""
    if energy <= k*s2:
        return False
    gap = energy - 4*(width-k)*s2
    return gap >= 0 and gap**2 >= 64*k*energy*s2


def header_boundary():
    """Both tasks have a single nonzero column, 256 e_1."""
    p, width, a = F(128, 12), 64, 256
    gamma2 = F(347*16, 250*width)
    threshold = gamma2*128*a/(3*15**2)
    assert threshold > 16 and 4*width*threshold**2 > a**2
    d = F(3, 2)
    s2 = p*F(32, 12)*d**2
    assert s2 == 64 and s2 < threshold**2
    # A flat unit vector has squared coordinates 1/64.
    assert 31*p/width <= F(15, 2)**2
    assert 64*31/p/width <= (255*d/2)**2
    loss = width*s2 + 31*s2 + (a-8*31)**2 + 64*31
    assert loss/a**2 == F(127, 1024) < QUARTER
    print("Same format, all admitted steps fail, smaller legal step yields", loss/a**2)


def check_header(meta, energy, test, r, b):
    m = meta["m"]
    unit = F(2)**meta["exponent"]
    gamma2 = min(1, F(347*(4*r*(m+64)-1).bit_length(), 250*r))
    weight = unit*meta["largest_row_sq"]*(gamma2*m/(3*(2**b-1)**2))**2
    active = unit*meta["largest_column_sq"]*gamma2*F(32, 12*255**2)
    assert test["available"] and [test["width"], test["bits"]] == [r, b]
    assert test["binding"] == ("weight" if weight > active else "activation")
    assert F(test["gamma2"]) == gamma2
    word = test["word"]
    assert 0 < word < 65536
    def step(u):
        exponent, fraction = divmod(u, 256)
        return F(256 + fraction, 256)*F(2)**(exponent-128)
    scale = F(m*32, 12**2)
    s2 = scale*step(word)**2
    assert scale*step(word-1)**2 < max(weight, active) <= s2
    assert s2 == F(test["sigma2"]) and step(word) == F(test["step"])
    slack = min(energy)/4 - r*s2
    assert test["constant_exceeds"] == (slack < 0)
    assert test["guaranteed"] == (slack >= 0 and slack**2 >= 256*s2*max(energy))
    bits = 16 + m*r*b + 2*32*r*8
    raw = 2*32*m*16
    assert (test["payload"], test["raw"], test["small"]) == (bits, raw, bits < raw)
    return s2


def audit():
    assert sha256((C / "summary.json").read_bytes()).hexdigest() == SUMMARY
    summary = read(C / "summary.json")
    pins = read(X / "plans/qwen-pins.json")
    capture = read(C / "qwen-capture.json")
    build = read(C / "kernel-build.json")
    hashes(capture["scripts"])
    assert pins["validation"] == capture["banks"] and len(pins["validation"]) == 96
    assert all(pins[k] == capture[k] for k in ("draw_sha256", "training", "four"))
    manifest = {p: h for h, p in (x.split() for x in (C / "clipping.sha256").read_text().splitlines())}
    assert set(summary["cases"]) == set(map(str, range(168)))
    assert set(summary["inputs"]) == set(map(str, range(24)))
    clocks = defaultdict(list)
    setups = defaultdict(set)
    rows, samples, deltas = [], [], []
    for index, layer in enumerate(ORDER):
        clip_path = f"clipping/layer-{layer:02}.json.gz"
        clip, hp = receipt(clip_path)
        gram, hg = receipt(f"lattice-gram/gram-{layer:02}.json.gz")
        saved, hv = receipt(f"brackets/interval-{layer:02}.json.gz")
        assert hp == gram["pin"] == manifest["artifacts/tc-followup/calibration/" + clip_path]
        assert layer == clip["number"] == gram["layer"] == saved["inputs"]["layer"]
        assert (hp, hg) == (saved["inputs"]["clip"], saved["inputs"]["gram"])
        assert dict(saved["inputs"], pin=hv) == summary["inputs"][str(layer)]
        hashes(gram["code"])
        hashes(saved["inputs"]["code"])
        common = dict(gram["code"], inputs=capture["digest"])
        common["tiles.so"] = build["binary"]
        assert common.pop("product_gram.py") == saved["inputs"]["code"]["product_gram.py"]
        if index >= 2:
            common["clip-choice.json"] = sha256((C / "clip-choice.json").read_bytes()).hexdigest()
        assert clip["code"] == common and common["tiles.cpp"] == build["source"]
        assert set(clip["rows"]) == set(gram["data"]) == set(saved["trials"]) == {
            name + "_proj" for name, *_ in SHAPES}
        setups["development" if index < 2 else "comparison"].add(clip["setup"])
        setups["gram"].add(gram["setup"])
        clocks["gram_elapsed"].append(gram["seconds"])
        clocks["gram_read"].append(gram["read"])
        clocks["make"].append(saved["seconds"])
        for position, (name, bank, m, d) in enumerate(SHAPES, 7*index):
            name += "_proj"
            src = clip["rows"][name]
            exact = gram["data"][name]
            trials = saved["trials"][name]
            meta = src["lattice"]
            assert src["pos"] == position == exact["pos"]
            assert src["shape"] == [m, d] and meta["m"] == m
            assert src["bank"] == f"b{layer:02}_{bank}" and src["bank"] in pins["validation"]
            assert src["check"]["packets"]["hashes"][0] == pins["sketches"][position]
            assert meta["exponent"] == exact["powers"] == 2*src["check"]["unit"]
            upper = exact["numerators"]
            assert len(upper) == 2080 and all(type(v) is int for v in upper)
            diag = [upper[64*j - j*(j-1)//2] for j in range(64)]
            assert min(diag) >= 0 and max(diag) == meta["largest_column_sq"]
            totals = [sum(diag[:32]), sum(diag[32:])]
            assert min(totals) > 0 and totals == meta["frobenius_sq"]
            energy = [t*F(2)**exact["powers"] for t in totals]
            precise = [ldexp(float(v), exact["powers"]) for v in upper]
            delta = max(abs(x-y) for x, y in zip(precise, meta["small_gram"], strict=True))
            deltas.append(delta/max(map(abs, precise)))
            assert deltas[-1] == exact["delta"] < 1e-10
            clocks["screen_and_samples"].append(src["lattice_seconds"])
            for k in ("product", "gram"):
                clocks[k].append(exact[k])
            cases = summary["cases"][str(position)]
            assert set(cases) == {f"{r}/{b}" for r, b in FORMATS}
            assert ("samples" in meta) == (index < 2)
            for (r, b), test, trial in zip(FORMATS, meta["tests"], trials, strict=True):
                s2 = check_header(meta, energy, test, r, b)
                assert trial["index"] == [r, b, test["word"]]
                cert = trial["cert"]
                lo, hi = F(cert["lower"]), F(cert["upper"])
                assert r*s2/min(energy) <= lo <= hi and cert["tight"] and hi-lo <= F(1, 100000)
                yes = hi <= QUARTER
                assert yes != (lo > QUARTER)
                assert cert["resolved"] == ("yes" if yes else "no")
                assert not test["guaranteed"] or yes
                assert not test["constant_exceeds"] or not yes
                lower = passes(min(energy), s2, r, 1)
                upper_ok = passes(min(energy), s2, r, 64)
                assert upper_ok <= yes <= lower
                for k in ("exact", "estimate"):
                    clocks[k].append(trial[k + "_seconds"])
                numeric = trial["numeric"]
                eq = max(v/float(e) for v, e in zip(numeric["equal"], energy, strict=True))
                fmt = f"{r}/{b}"
                c = cases[fmt]
                assert (c["i"], c["layer"], c["name"], c["shape"]) == (position, layer, name, [m, d])
                assert (c["verdict"], c["low"], c["high"], c["gap"], c["equal_relative"]) == (
                    cert["resolved"], float(lo), float(hi), float(hi-lo), eq)
                assert (c["word"], c["bits"], c["raw"], c["small"], c["screen"], c["constant"]) == (
                    test["word"], test["payload"], test["raw"], test["small"],
                    test["guaranteed"], test["constant_exceeds"])
                rows.append(dict(test, i=position, fmt=fmt, yes=yes, low=lo, high=hi,
                                 gap=hi-lo, scalar=upper_ok or not lower, equal=eq))
                if index < 2 and r == 64:
                    sample, = [s for s in meta["samples"] if s["bits"] == b]
                    assert sample["valid"] and len(sample["attempts"]) == 1
                    assert max(sample["attempts"][0]) <= 1 and sample["positive"] == numeric["equal_rank"]
                    assert max(sample[k] for k in ("error", "left", "right")) < 1e-8
                    samples.extend(abs(x/y-1) for x, y in zip(sample["losses"], numeric["equal"], strict=True))
    assert len(samples) == 84 and max(samples) < 1e-8 and max(deltas) == summary["max_discrepancy"]
    print("42 development samples, max relative difference from priced losses", max(samples))
    print("168 maps, max normalized Gram difference", max(deltas))
    assert all(len(stamps) == 1 for stamps in setups.values())
    assert sorted(setups["gram"]) == summary["gram_setups"]
    print("Setup seconds", {k: round(next(iter(v)), 6) for k, v in setups.items()},
          "capture seconds", round(capture["all_s"], 6))
    assert set(clocks) == set(summary["clocks"])
    for k, terms in clocks.items():
        assert min(terms) >= 0 and isclose(fsum(terms), summary["clocks"][k], rel_tol=1e-13)
    print("Nested clocks in seconds", {k: round(fsum(v), 6) for k, v in clocks.items()})
    report(rows, summary)


def report(rows, summary):
    print("group format sufficient constant yes no equal small_yes scalar_yes scalar_no")
    for group, first, last in (("all", 0, 168), ("development", 0, 14), ("comparison", 14, 168)):
        for r, b in FORMATS:
            fmt = f"{r}/{b}"
            g = [x for x in rows if first <= x["i"] < last and x["fmt"] == fmt]
            expected = summary["groups"][group][fmt]
            assert len(g) == expected["n"] == expected["available"] == last-first
            assert float(max(x["gap"] for x in g)) == expected["width_max"]
            for field in ("raw", "payload", "small"):
                assert sum(x[field] for x in g) == expected[field]
            yes = sum(x["yes"] for x in g)
            assert Counter("yes" if x["yes"] else "no" for x in g) == expected["count"]
            values = [sum(x["guaranteed"] for x in g), sum(x["constant_exceeds"] for x in g),
                      sum(x["equal"] <= .25 for x in g), sum(x["small"] and x["yes"] for x in g)]
            assert values == [expected[k] for k in ("admitted_quarter", "impossible_constant",
                                                    "equal_both", "small_yes")]
            print(group, fmt, *values[:2], yes, len(g)-yes, *values[2:],
                  *(sum(x["scalar"] and x["yes"] == verdict for x in g) for verdict in (True, False)))
    yes = sum(x["yes"] for x in rows)
    print("Overall yes, no, sufficient, constant", yes, len(rows)-yes,
          sum(x["guaranteed"] for x in rows), sum(x["constant_exceeds"] for x in rows))
    scalar = Counter(x["yes"] for x in rows if x["scalar"])
    print("Scalar yes, no, unresolved", scalar[True], scalar[False], len(rows)-scalar.total())
    widest = max(rows, key=lambda x: x["gap"])
    assert widest["gap"] < F(5, 10**10)
    print("Largest gap", widest["i"], widest["fmt"], float(widest["gap"]))
    for label, row in (("Closest yes", max((x for x in rows if x["yes"]), key=lambda x: x["high"])),
                       ("Closest no", min((x for x in rows if not x["yes"]), key=lambda x: x["low"]))):
        print(label, row["i"], row["fmt"], float(row["low"]), float(row["high"]))
    for x in rows:
        if (x["equal"] <= .25) != x["yes"] or (x["fmt"] == "64/6" and not x["yes"]):
            print("Boundary", x["i"], x["fmt"], float(x["low"]), float(x["high"]), x["equal"])
    chosen = [min((x for x in rows if x["i"] == i and x["yes"]), key=lambda x: x["payload"])
              for i in range(168)]
    payload = sum(x["payload"] for x in chosen)
    raw = sum(x["raw"] for x in chosen)
    assert all(x["width"] == 64 and x["payload"]+3 < x["raw"] for x in chosen)
    assert summary["selection"] == dict(counts=Counter(x["fmt"] for x in chosen), n=168,
                                        small=168, payload=payload, raw=raw)
    print("Chosen counts", summary["selection"]["counts"])
    print("Bits before tags, two-bit tags, three-bit tags, raw", payload,
          payload+2*len(chosen), payload+3*len(chosen), raw)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    header_boundary()
    audit()
