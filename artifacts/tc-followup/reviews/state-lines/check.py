"""One panel at a time. Independent decision replay from the archived Gram entries."""
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import copysign, isclose, sqrt
from pathlib import Path
from statistics import median
from subprocess import PIPE, run
from sys import executable
from tempfile import TemporaryDirectory
import gzip
import json

import numpy as np


X = Path("artifacts/tc-followup")
P, S = X / "plans", X / "selection"
R = S / "results"
ORIGINAL = ("easy", "challenge", "openbook", "hellaswag")
TRANSFER = ("common", "quartz", "wiki", "program")
QUERIES = ("single", "average")
LINES = ("offset", "svd", "control")
IDS = list(range(64))
BITS = 384
UNIT = 1 << BITS
TRI = np.triu_indices(68)


@cache
def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    raw = path.read_bytes()
    data = json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)
    for name, stamp in data.get("code", {}).items():
        matches = [d / name for d in (P, S, X / "worker", X.parent / "tc-overnight/checks")
                   if (d / name).is_file()]
        assert len(matches) == 1 and digest(matches[0]) == stamp, (path, name)
    return data


def check(got, expected):
    if isinstance(expected, dict):
        assert got.keys() == expected.keys(), (got.keys(), expected.keys())
        for key, value in expected.items():
            check(got[key], value)
    elif isinstance(expected, (list, tuple)):
        for a, b in zip(got, expected, strict=True):
            check(a, b)
    elif isinstance(expected, float):
        assert isclose(got, expected, rel_tol=1e-10, abs_tol=1e-12), (got, expected)
    else:
        assert got == expected, (got, expected)


def unpack(rows):
    # Include the tiny earlier per-head entries. Check integrality before conversion.
    x = np.ldexp(np.asarray(rows, dtype=float), BITS)
    assert np.isfinite(x).all() and (np.trunc(x) == x).all()
    out = np.empty((*x.shape[:-1], 68, 68), dtype=object)
    out[..., *TRI] = out[..., TRI[1], TRI[0]] = np.frompyfunc(int, 1, 1)(x)
    return out


def energy(g):
    a = g[:64, :64]
    total, mu = 64 * a.trace(), a.sum()
    assert total >= mu >= 0
    return np.array([total, total - mu], dtype=float) / float(4096 * UNIT)


def order(g, n):
    dots = g[:64, 64:64+n].sum(axis=1)
    d = g.diagonal()[:64]
    assert min(d) > 0 and g[64:64+n, 64:64+n].sum() > 0
    # The norm of the query sum is constant across candidates. Preserve the sign.
    keys = [Fraction(v * abs(v), a) for v, a in zip(dots, d, strict=True)]
    assert len(set(keys)) == 64
    return sorted(IDS, key=lambda i: (-keys[i], i))


def measure(a, b, g, draw):
    rank = {i: j for j, i in enumerate(b)}
    wrong = [(u, v) for u, v in combinations(a, 2) if rank[u] > rank[v]]
    sample = set(draw["kendall"][:32])
    count = sum(u in sample and v in sample for u, v in wrong)
    x, y = np.zeros((2, 64), dtype=int)
    x[a[:16]] = 1
    y[b[:16]] = 1

    def cosine(u, v):
        p, t = u @ g[:64, :64], v @ g[:64, :64]
        r, s, w = p @ u, t @ v, p @ v
        assert min(r, s) > 0 and w*w <= r*s
        c = copysign(sqrt((w*w) / (r*s)), w)
        assert (c >= .8) == (w > 0 and 25*w*w >= 16*r*s)
        return c

    hits = int(x @ y)
    m = len(wrong)
    return dict(m=m, tau=(2016 - 2*m) / 2016, overlap=hits, perfect=hits == 16,
                cos=cosine(4*x-1, 4*y-1), raw=cosine(x, y)), count


def gates(a, b, z, sub, draw, previous):
    output = {}
    for name, s, t, good in (("kendall", 0, 32, z["m"] <= 504),
                             ("recall", 9, 22, z["overlap"] >= 12),
                             ("exact", 16, 46, z["perfect"]),
                             ("direction", 16, 46, z["cos"] >= .8),
                             ("thinned", 16, 16, z["cos"] >= .8)):
        shuffle = draw["exact" if name == "direction" else name]
        if s:
            inside = [i for i in shuffle if i in a[:16]][:s]
            outside = [i for i in shuffle if i in a[16:]][:t]
            ids = inside + outside
            accept = max(map(b.index, inside)) < min(map(b.index, outside))
            if name == "thinned":
                accept &= draw["coin"] < 3
        else:
            ids = shuffle[:32]
            accept = sub <= 48
        output[name] = [accept, good, accept and not good, len(ids) if accept else 64]
        if previous:
            d = previous["decision"][name]
            assert d["sample"] == ids
            assert [d[k] for k in ("approved", "good", "wrong", "full")] == output[name]
    return output


def state_row(g, old, draws, panel):
    e = np.array([energy(v) for v in g])
    row = dict(raw=e[:, 0].tolist(), center=e[:, 1].tolist())
    row["mean"] = [v[:64, :64].sum() / (4096*UNIT) for v in g]
    full = g.sum(axis=0)
    for q, n in zip(QUERIES, (1, 4), strict=True):
        key = f"{panel}-{q}"
        b = order(full, n)
        r = dict(full=b, query=[v[64:64+n, 64:64+n].sum() / (UNIT*n*n) for v in g])
        for label, proxy in (("head", g[0]), ("attention45", g[0]+g[11]+g[13])):
            a = order(proxy, n)
            z, sub = measure(a, b, full, draws[key])
            w = np.array([3 if i in a[:16] else -1 for i in IDS])
            assert w @ proxy[:64, :64] @ w > 0
            prev = old[key][label] if old else None
            if prev:
                assert old[key]["full_order"] == b and prev["proxy_order"] == a
                check(z, prev["targets"])
            r[label] = dict(**z, sub=sub, order=a, gates=gates(a, b, z, sub, draws[key], prev))
        row[q] = r
    return row


def state_summary(rows, q):
    info = {}
    for name in ("raw", "center", "mean", "query"):
        data = [r[q][name] if name == "query" else r[name] for r in rows]
        a = np.array([[v[0], v[11]+v[13], sum(v)] for v in data])
        info[name] = dict(absolute=np.median(a, axis=0).tolist(),
                          fraction=np.median(a[:, :2] / a[:, 2, None], axis=0).tolist())
    for mode in ("head", "attention45"):
        t = [r[q][mode] for r in rows]
        counts = {k: np.sum([u["gates"][k] for u in t], axis=0).tolist() for k in t[0]["gates"]}
        info[mode] = dict(n=len(rows), gates=counts,
                          medians=[median(u[k] for u in t) for k in ("tau", "overlap", "cos", "raw")],
                          sample_le_48_49_51=[sum(u["sub"] <= j for u in t) for j in (48, 49, 51)])
    return info


def spectra(g):
    x = np.ldexp(np.asarray(g, dtype=float), -BITS)
    return np.linalg.eigvalsh(x)[..., 0]


def line_energy(g, v, z, key_file, base_hash):
    stats = z["stats"]
    heads = 12 if z["depth"] == 12 else 8
    assert len(stats) == 2 and all(len(block) == heads for block in stats)
    if key_file:
        assert digest(key_file) == z["key_reference"]
        a = read(key_file)
        assert a["reference"] == base_hash and a["depth"] == z["depth"]
        assert (a["key"], a["loss"]) == (z["key"], z["loss"])
        assert a["types"][0] == "all" and a["types"][3] == "rotary"
        previous = np.asarray(a["grams"])[:, :, [0, 3]]
        del a
    else:
        assert z["key_reference"] is None
    for j, block in enumerate(v):
        top = g[-4 + 2*j]
        f = top.trace() / UNIT
        assert min(spectra(block)) >= -1e-10 * f
        low = min(min(spectra(top - block[0] - block[4:])),
                  min(spectra(block[0] - block[1:4]))) / f
        assert low >= -1e-10
        check(low, z["floor"][j])
        measured = np.asarray([r["energies"] for r in stats[j]])
        np.testing.assert_allclose(measured.sum(axis=0).T, [energy(m) for m in block],
                                   rtol=1e-10, atol=1e-12)
        if key_file:
            old = unpack(previous[j])
            assert all(h["old_error"] < 1e-10 for h in stats[j])
            np.testing.assert_allclose(measured[:, :, 0], [energy(m) for m in old[:, 0]],
                                       rtol=1e-10, atol=1e-12)
            both, rot = old.sum(axis=0)
            residual = np.asarray(both - block[0], float)
            diag = np.asarray(block[0].diagonal(), float)
            assert np.max(np.abs(residual) / np.sqrt(np.outer(diag, diag))) < 1e-10
            assert min(spectra(both - rot - block[1:4])) >= -1e-10 * f
    all_heads = stats[0] + stats[1]
    assert all(h["observed"] > 0 and 0 < h["gap"] <= 1 for h in all_heads)
    assert all(0 <= v <= 1 for h in all_heads for v in h["signal"])
    if z["name"] == "step0":
        assert all(not h["offset_sq"] for h in all_heads)
        assert np.array_equal(v[:, [1, 4]], v[:, [3, 6]])
    scale = {k: sum(h[k] for h in all_heads) for k in ("map_sq", "offset_sq")}
    e = [energy(m) for m in v.sum(axis=0)]
    total, head, att = map(energy, (g.sum(axis=0), g[0], g[-4] + g[-2]))
    proj = {}
    for i, label in enumerate(LINES):
        qo = sum(h["observed"] * h["signal"][i] for h in all_heads)
        proj[label] = dict(of_key=(e[1+i]/e[0]).tolist(), of_full=(e[1+i]/total).tolist(),
                           of_query=qo / sum(h["observed"] for h in all_heads),
                           query_gradient=(e[4+i]/total).tolist())
    return dict(absolute=e[0].tolist(), fraction=(e[0]/total).tolist(), readout=(head/total).tolist(),
                attention=(att/total).tolist(), within=(e[0]/att).tolist(), projected=proj, scale=scale,
                offset_fraction=scale["offset_sq"]/sum(scale.values()),
                min_gap=min(h["gap"] for h in all_heads),
                cancellation=max(h["sum_ratio"] for h in all_heads if h["sum_ratio"] is not None),
                offset_eigen=median(h["offset_alignment"] for h in all_heads))


def line_decisions(g, v, draws, panel):
    full, head = g.sum(axis=0), g[0]
    keys = v.sum(axis=0)
    alternatives = dict(head=head, keys=head + keys[0], omit=full - keys[1])
    references = dict(full=full)
    for i, name in enumerate(LINES):
        alternatives[name] = head + keys[1+i]
        # Clear the denominator 256 in the pullback. Overall scale cancels.
        references["scale_" + name] = 256*(full - keys[1+i] - keys[4+i]) + keys[1+i] + 65536*keys[4+i]
    outputs = {}
    for q, n in zip(QUERIES, (1, 4), strict=True):
        d = draws[f"{panel}-{q}"]
        scores = {}
        for name in (*alternatives, *references):
            pilot = name in alternatives
            proxy = alternatives[name] if pilot else full if name == "full" else head
            target = references.get(name, full)
            a, b = order(proxy, n), order(target, n)
            z, sub = measure(a, b, target, d)
            take = pilot and sub <= 48
            scores[name] = dict(z, sample=sub, first=a[:16], second=b[:16], target_ties=0, proxy_ties=0,
                                pilot=pilot, approved=take, wrong=take and z["m"] > 504,
                                paid=32 if take else 64)
        outputs[q] = scores
    return outputs


def line_summary(rows, q):
    assert len(rows) == 4
    e = [r["energy"] for r in rows]
    sums = {k: [median(h[k][i] for h in e) for i in (0, 1)]
            for k in ("absolute", "fraction", "readout", "attention", "within")}
    sums.update(offset_fraction=median(h["offset_fraction"] for h in e),
                gap=min(h["min_gap"] for h in e), sum_ratio=max(h["cancellation"] for h in e))
    for name in LINES:
        hs = [h["projected"][name] for h in e]
        sums[name] = [median(h["of_key"][i] for h in hs) for i in (0, 1)]
        sums[name].append(median(h["of_query"] for h in hs))
    scores = {}
    for mode in rows[0]["queries"][q]:
        t = [r["queries"][q][mode] for r in rows]
        stats = {k: sum(v[k] for v in t) for k in ("approved", "wrong", "paid")}
        stats.update(kendall=sum(v["m"] <= 504 for v in t), exact=sum(v["overlap"] == 16 for v in t),
                     recall=sum(v["overlap"] >= 12 for v in t), direction=sum(v["cos"] >= .8 for v in t),
                     miss_direction=sum(v["approved"] and v["cos"] < .8 for v in t),
                     medians=[median(v[k] for v in t) for k in ("tau", "cos", "raw", "overlap")])
        scores[mode] = stats
    return dict(energy=sums, scores=scores)


def labels(depth):
    return ["head", "embedding", "final"] + [f"{k}{i}" for i in range(depth) for k in ("attn", "mlp")]


def replay(name, pin, folder, key, loss, draws, old, use_line):
    original = folder != "transfer"
    panel = f"{key}-{loss}" if original else key
    path = S / folder / f"{name}-{panel}.json.gz"
    raw = read(path)
    depth = 12 if name == "160" else 6
    assert raw["ids"] == list(range(68)) and raw["key"] == key and raw["groups"] == labels(depth)
    assert len(raw["losses"]) == 68 and np.isfinite(raw["losses"]).all()
    g = unpack(raw["grams"])
    assert g.shape == (len(labels(depth)), 68, 68)
    reference, base = digest(path), digest(path)
    state, final, times = None, None, []
    if original:
        c = raw["checkpoint"]
        assert (c["name"], c["params"], c["pin"]) == (name, 70426624, pin)
        assert raw["loss"] == loss and raw["stop"] is None
        assert c["diffs_from_primary"] == ({} if name == "step143000" else None)
        times = [sum(raw["seconds"].values())]
        state = state_row(g, old, draws, panel)
        state["sha256"] = reference
        if name == "step143000":
            ref = S / "grams" / f"{panel}.json.gz"
            first = read(ref)
            assert first["groups"] == raw["groups"] and first["ids"] == raw["ids"]
            assert first["loss"] == loss and first["key"] == key and first["stop"] is None
            assert first["grams"] == raw["grams"] and first["losses"] == raw["losses"]
            final = dict(grams=True, loss=True)
            base = digest(ref)
    else:
        assert raw["model"] == name
        assert "transfer-inputs.json" in raw["code"]
    if not use_line:
        return state, final, None, None, times
    path = S / "lines" / path.name
    z = read(path)
    assert (z["name"], z["key"], z["loss"], z["depth"]) == (name, key, loss, depth)
    assert (z["source"], z["reference"], z["pin"]) == (folder, reference, pin)
    assert tuple(z["lines"]) == LINES and "key_lines.py" in z["code"]
    v = unpack(z["grams"])
    assert v.shape == (2, 7, 68, 68)
    key_file = None
    if name == "step143000" or not original:
        key_file = S / "keys" / (f"{panel}.json.gz" if original else path.name)
    e = line_energy(g, v, z, key_file, base)
    queries = line_decisions(g, v, draws, panel)
    if state:
        for q in QUERIES:
            assert queries[q]["head"]["first"] == state[q]["head"]["order"][:16]
            assert queries[q]["head"]["approved"] == state[q]["head"]["gates"]["kendall"][0]
    line = dict(id=panel, loss=loss, reference=reference, sha256=digest(path), energy=e, queries=queries)
    fingerprint = [[h[k] for k in ("map_sq", "offset_sq", "gap", "leading", "offset_alignment")]
                   for layer in z["stats"] for h in layer]
    return state, final, line, fingerprint, times + [z["capture"], z["check"]]


def show(name, loss, rows, summary):
    e = summary[f"{loss}-single"]["energy"]
    full = [r["energy"]["projected"]["svd"]["of_full"][0] for r in rows]
    numbers = [e["svd"][0], e["svd"][1], e["offset"][0], e["control"][0],
               e["attention"][0], e["fraction"][0], median(full), min(full), max(full)]
    counts = []
    for q in QUERIES:
        stats = summary[f"{loss}-{q}"]["scores"]["svd"]
        counts.append("/".join(str(stats[k]) for k in ("kendall", "direction", "exact", "approved",
                                                        "wrong", "miss_direction", "paid")))
    print(name, loss, *(f"{100*n:.5f}" for n in numbers), *counts)


def compare_source():
    """Re-run the unmodified numerical reporters in a temporary review directory."""
    def changes(x, y, field=""):
        if isinstance(y, dict):
            for key in y:
                yield from changes(x[key], y[key], key)
        elif isinstance(y, list):
            for a, b in zip(x, y, strict=True):
                yield from changes(a, b, field)
        elif x != y:
            assert type(x) is type(y) is float
            if field == "cos":
                assert (x >= .8) == (y >= .8)
            yield field, abs(x-y), abs(x-y) / max(1.0, abs(y))

    with TemporaryDirectory(dir=Path(__file__).parent) as tmp:
        for script, name in (("state_report.py", "states.json.gz"),
                             ("line_report.py", "lines-report.json.gz")):
            dest = Path(tmp) / name
            run([executable, "-B", S / script, S, P, dest], check=True, stdout=PIPE)
            x, y = read(dest), read(R / name)
            check(x, y)
            diff = list(changes(x, y))
            assert all(r < 1e-12 for _, _, r in diff)
            print(script, "all discrete values match and scaled differences < 1e-12")


def main():
    f, h = R / "states.json.gz", R / "lines-report.json.gz"
    assert digest(f) == "2f13d8fed15644cbb0036e9484793a736e0d667db5725923705bf597af1a3e17"
    assert digest(h) == "8f8adb53665af1bcd2d112ea3ef979637c6250adf48b9e31aea65df699f55ca8"
    states, lines = read(f), read(h)
    early, late = read(P / "pythia.json"), read(P / "late.json")
    pins = early | late
    assert len(early) == 5 and len(late) == 6 and set(states["states"]) == set(pins)
    assert len({v["sha256"] for v in pins.values()}) == 11
    assert set(lines) == set(pins) | {"70", "160"}
    assert states["groups"] == labels(6) and states["gates"] == ["approved", "good", "wrong", "full_rows"]
    assert states["energy"] == ["head", "attention4+5", "total"]
    assert states["medians"] == ["tau", "overlap", "cos", "raw"]
    draws, extra = read(P / "draws.json"), read(P / "transfer-draws.json")
    for d in (*draws.values(), *extra.values()):
        assert d["coin"] in range(40)
        assert all(sorted(d[k]) == IDS for k in ("kendall", "recall", "exact", "thinned"))
    final, params = {}, {}
    costs, captures = [], []
    print("Percent medians across four matched panels. SVD/key raw centered, offset/key, control/key,")
    print("attention/full, keys/full, SVD/full median min max. First and mean query SVD + readout counts")
    print("Kendall/direction/exact/released/wrong-Kendall/released-direction-miss/full-candidates")
    for name in [*sorted(pins, key=lambda s: int(s[4:])), "70", "160"]:
        original = name in pins
        folder = "trajectory" if name in early else "late" if original else "transfer"
        old = read(S / folder / f"{name}.json")["rows"] if name in early else None
        corpora = ORIGINAL if original else TRANSFER
        losses = ("letter", "text") if original else ("response",)
        indices = (2, 3) if old else (2,) if original else (0,)
        all_rows, sums, reports = {}, {}, {}
        stored = {r["id"]: r for r in lines[name]["data"]}
        for loss in losses:
            matched, whole, panel_lines = [], [], []
            for i in indices:
                for corpus in corpora:
                    key = f"{corpus}{i}"
                    panel = f"{key}-{loss}" if original else key
                    state, end, line, fingerprint, times = replay(
                        name, pins.get(name, name), folder, key, loss,
                        draws if original else extra, old, i != 3)
                    if original:
                        costs.append(times.pop(0))
                        all_rows[panel] = state
                        whole.append(state)
                        if i == 2:
                            matched.append(state)
                    if end:
                        final[panel] = end
                    if line:
                        check(line, stored.pop(panel))
                        panel_lines.append(line)
                        captures.append(times)
                        assert params.setdefault(name, fingerprint) == fingerprint
            for q in QUERIES:
                suffix = f"{loss}-{q}"
                reports[suffix] = line_summary(panel_lines, q)
                if original:
                    sums["matched-" + suffix] = state_summary(matched, q)
                    if old:
                        sums["original-" + suffix] = state_summary(whole, q)
            show(name, loss, panel_lines, reports)
        assert not stored and len(lines[name]["data"]) == len(losses)*4
        check(reports, lines[name]["summary"])
        if original:
            check(dict(rows=all_rows, summary=sums, pin=pins[name]), states["states"][name])
    assert len(final) == 16 and len(costs) == 128 and len(captures) == 96
    check(final, states["last"])
    assert params["step143000"] == params["70"]
    print("All state and line summaries agree. Full tables", len(costs), "final duplicates", len(final))
    print("Line tables", len(captures), "linked earlier key tables 16")
    print("Acquisition components in seconds, state totals, line capture and line check",
          *(f"{t:.3f}" for t in (sum(costs), *np.sum(captures, axis=0))))
    for group, panel, q in (("step128000", "openbook2-text", "single"),
                            ("step136000", "challenge2-text", "average"),
                            ("step142000", "openbook2-text", "single"),
                            ("160", "common0", "single")):
        entry = next(v for v in lines[group]["data"] if v["id"] == panel)
        a = entry["queries"][q]["svd"]
        print(group, panel, q, "sample", a["sample"], "total", a["m"], "hits", a["overlap"],
              f"tau {a['tau']:.6f} centered {a['cos']:.6f} raw {a['raw']:.6f}")


if __name__ == "__main__":
    assert __debug__
    main()
    compare_source()
