"""Independent omission decisions. Only Gram positivity reuses a checker."""
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations
import json
from math import isclose, sqrt
from pathlib import Path
import sys

import numpy as np

X = Path(__file__).resolve().parents[2]
S = X / "selection"
sys.path.insert(0, str(X / "scales"))
from positive import positive

IDS = range(64)
UNIT = 1 << 192
FACTORS = (1, 2, 4, 8, 16, 32, 64)


def gram(row):
    a = np.empty((68, 68), dtype=object)
    scaled = np.ldexp(np.asarray(row), 192)
    assert np.isfinite(scaled).all() and np.equal(scaled, np.trunc(scaled)).all()
    i, j = np.triu_indices(68)
    a[i, j] = a[j, i] = list(map(int, scaled))
    return a


def sign(a, b, z):
    """Strict sign of a + b sqrt(z)."""
    assert z > 0
    if a*b >= 0:
        assert a+b
        return 1 if a+b > 0 else -1
    assert a*a != b*b*z
    return 1 if (a > 0) == (a*a > b*b*z) else -1


def enters(cut, r, vv, vq):
    # u = sqrt(r/vv) v with v of squared length vv and hidden query dot vq.
    p, h, a, n = cut
    z, b = r*vv, p*vv
    s = sign(b, vq, z)
    if s*a <= 0:
        return int(s > 0)
    cmp = sign(n*(b*b+vq*vq*z)-a*a*(h+r)*vv*vv, 2*n*b*vq, z)
    return int(s*cmp > 0)


def fails(base, r, vv, vx, vy):
    c, d, xx, yy, xy = base
    x, y, w = (xx+c*c*r)*vv, (yy+d*d*r)*vv, (xy+c*d*r)*vv
    i, j, k, z = 2*c*vx, 2*d*vy, d*vx+c*vy, r*vv
    assert sign(x, i, z) > 0 and sign(y, j, z) > 0
    return sign(w, k, z) < 0 or sign(25*(w*w+k*k*z)-16*(x*y+i*j*z),
                                      50*w*k-16*(x*j+y*i), z) < 0


def certify(cut, base, hidden, r, side):
    """Try a dual bound over the cap, then a strict interior witness."""
    p, h, a, n = cut
    c, d, xx, yy, xy = base
    aa, bb, ab, aq, bq, q = hidden
    t = side*(a*sqrt((h+r)/n)-p)
    # Approximate proposals only. Minimize K + L.u, with L = l x_h + m y_h.
    low, high = 0., 64.
    for _ in range(36):
        s = (low+high)/2
        l, m = 5*s*d-4*s*s*c, 5*s*c-4*d
        ll = l*l*aa+2*l*m*ab+m*m*bb
        lq = side*(l*aq+m*bq)
        lam = 0.
        if -lq*sqrt(r/ll) < t:
            lam = (lq+t*sqrt((q*ll-lq*lq)/(r*q-t*t)))/q
        k = sqrt(r/(ll-2*lam*lq+lam*lam*q))
        x = xx+c*c*r+2*c*k*(side*lam*aq-l*aa-m*ab)
        y = yy+d*d*r+2*d*k*(side*lam*bq-l*ab-m*bb)
        if s*s*x < y:
            low = s
        else:
            high = s
    # Integer certificate for 5ij Z - 2(i^2 X + j^2 Y).
    j = 1 << 25
    i, mu = round(s*j), max(0, round(lam*j*j))
    assert i > 0
    l, m = 5*i*j*d-4*i*i*c, 5*i*j*c-4*j*j*d
    const = 5*i*j*(xy+c*d*r)-2*(i*i*(xx+c*c*r)+j*j*(yy+d*d*r))
    ll, lq = l*l*aa+2*l*m*ab+m*m*bb, side*(l*aq+m*bq)
    vv = ll-2*mu*lq+mu*mu*q
    u, v, z = n*(const-side*mu*p), side*mu*a, (h+r)*n
    if sign(u, v, z) > 0 and sign(u*u+v*v*z-r*vv*n*n, 2*u*v, z) > 0:
        return "s"
    # Nudge toward the intended side, then normalize and test exactly.
    mu += max(1, round(1e-7*sqrt(vv/q)))
    vv = ll-2*mu*lq+mu*mu*q
    assert enters(cut, r, vv, side*(mu*q-lq)) == (side > 0)
    assert fails(base, r, vv, side*mu*aq-l*aa-m*ab, side*mu*bq-l*ab-m*bb)
    return "f"


def inspect(j, selected, others, visible, hidden, dots, full, q, v, sample):
    k = others[15]
    r = hidden[j, j]
    cut = dots[j]-v[j], visible[j, j], dots[k], full[k, k]
    first, branches = 0, ""
    for e in (0, 1):
        winners = others[:16-e]+([j] if e else [])
        weights = np.full((2, 64), -1, dtype=object)
        weights[0, selected] = weights[1, winners] = 3
        c, d = weights[:, j]
        fixed = weights @ visible[:64, :64] @ weights.T
        weights[:, j] = 0
        rest = weights @ hidden[:64, :64] @ weights.T
        aq, bq = weights @ v
        base = (c, d, *(fixed+rest)[[0, 1, 0], [0, 1, 1]])
        geometry = (*rest[[0, 1, 0], [0, 1, 1]], aq, bq, q)
        if sample and e == 0:
            assert k == 31 and set(selected)-set(winners) == {j, 25, 54, 59}
            assert set(winners)-set(selected) == {8, 31, 33, 60}
            aa, bb, ab = geometry[:3]
            vv, vx, vy = aa+bb-2*ab, aa-ab, ab-bb
            assert not enters(cut, r, vv, aq-bq) and fails(base, r, vv, vx, vy)
            ux, uy = vx*sqrt(r/vv), vy*sqrt(r/vv)
            x, y = base[2]+c*c*r+2*c*ux, base[3]+d*d*r+2*d*uy
            z = base[4]+c*d*r+d*ux+c*uy
            print("160-same single all, drop", j, "add", k, "cosine", round(z/sqrt(x*y), 8))
        verdict = "e"
        for f in FACTORS:
            length = f*f*r
            for direction in (-1, 1):
                if enters(cut, length, q, direction*q) != e:
                    continue
                bad = fails(base, length, q, direction*aq, direction*bq)
                if bad and (not first or f < first):
                    first = f
                if f == 1:
                    verdict = "f" if bad else ("?" if verdict == "e" else verdict)
        if verdict == "?":
            verdict = ("a" if set(selected) == set(winners) else
                       certify(cut, base, geometry, r, 2*e-1))
        branches += verdict
    return first, branches


def order(g, n):
    dots = g[:64, 64:64+n].sum(1)
    keys = [Fraction(a*abs(a), g[i, i]) for i, a in enumerate(dots)]
    assert len(set(keys)) == 64
    return sorted(IDS, key=keys.__getitem__, reverse=True), keys, dots


def compare(row, old, full, visible, n):
    hidden = full-visible
    q = hidden[64:64+n, 64:64+n].sum()
    v = hidden[:64, 64:64+n].sum(1)
    order_f, keys, dots = order(full, n)
    order_s = order(visible, n)[0]
    selected = order_s[:16]
    assert old["reference"] == order_f[:16] and old.get("selected", old.get("first")) == selected
    metrics = old.get("target", old)
    dis = sum(keys[i] < keys[j] for i, j in combinations(order_s, 2))
    assert row["discord"] == dis == metrics["m"]
    assert row["hits"] == len(set(selected) & set(order_f[:16])) == metrics["overlap"]
    weights = np.full((2, 64), -1, dtype=object)
    weights[0, selected] = weights[1, order_f[:16]] = 3
    (x, z), (_, y) = weights @ full[:64, :64] @ weights.T
    assert x*y*z and 25*z*z != 16*x*y
    assert row["passed"] == (z > 0 and 25*z*z > 16*x*y) == (metrics["cos"] >= .8)
    assert row["gap"] == (-q < keys[order_f[16]] < keys[order_f[15]] < q)
    critical = []
    for j in IDS:
        others = [k for k in order_f if k != j]
        key = keys[others[15]]
        assert abs(key) != q
        if (key > -q if j in selected else key < q):
            critical.append(j)
        if row["passed"]:
            sample = row["task"] == "160-same" and n == 1 and row["name"] == "all" and j in (21, 51)
            result = inspect(j, selected, others, visible, hidden, dots, full, q, v, sample)
            assert result == (row["factors"][j], row["branches"][j]), (row["task"], j, result)
    assert row["critical"] == critical
    if row["passed"]:
        assert row["same"] == [i for i, code in enumerate(row["branches"]) if "f" in code]


def panel(task, results, archive):
    model, key = task.split("-")
    fresh = key in ("bool", "same", "math", "extract")
    bank = "fresh" if fresh else "transfer"
    ref = S / bank / (task+("-reference-reference" if fresh else "")+".json.gz")
    with gzip.open(ref) as stream:
        groups = [gram(g) for g in json.load(stream)["grams"]]
    with gzip.open(S / "depth" / (task+".json.gz")) as stream:
        lines = [gram(g[0]) for g in json.load(stream)["grams"]]
    atoms = groups[:3]+groups[4::2]+lines+[g-k for g, k in zip(groups[3::2], lines, strict=True)]
    for atom in atoms:
        positive(atom)
    full = sum(groups)
    assert np.array_equal(sum(atoms), full)
    suffix_file = S / "results" / (("fresh-" if fresh else "energy-")+model+".json")
    suffix = json.loads(suffix_file.read_text())["rows"]
    for tag, n in (("single", 1), ("average", 4)):
        saved = archive[model][bank]["rows"][key]["queries"][tag]["test"]
        entry = suffix[tag][key]
        chosen = entry["methods"]["chosen"]
        energy = [g[64:64+n, 64:64+n].sum() for g in groups]
        for raw, value in zip(energy, entry["info"]["energy"], strict=True):
            assert isclose(raw/(UNIT*n*n), value, rel_tol=2e-12, abs_tol=2e-12)
        for depth in range(len(lines)):
            ids = [0] if not depth else [0, 2]+list(range(-2*depth, 0))
            used = sum(energy[i] for i in ids)
            if 10*used >= 9*sum(energy):
                break
        else:
            raise AssertionError("unexpected direct route")
        assert depth == entry["info"]["selected_depth"] == results[task, tag, "suffix"]["depth"]
        assert chosen["pre"] is None and isclose(used/sum(energy), chosen["share"], rel_tol=2e-12)
        for name, part, old in (("head", groups[0], saved["head"]),
                                ("all", groups[0]+sum(lines), saved["all"]),
                                ("suffix", sum(groups[i] for i in ids), chosen)):
            compare(results[task, tag, name], old, full, part, n)
    return len(atoms)


def main():
    rows = json.loads((X / "omission/cases.json").read_text())
    results = {(r["task"], r["tag"], r["name"]): r for r in rows}
    tasks = sorted({r["task"] for r in rows})
    assert len(results) == len(rows) == 6*len(tasks) == 192 and not any(r["direct"] for r in rows)
    with gzip.open(S / "results/depth-report.json.gz") as stream:
        report = json.load(stream)
    print("positive component Grams", sum(panel(task, results, report) for task in tasks))
    print("query proxy rank pass gap perfect_gap perfect critical fixed axial1 axial16 union positions")
    for tag in ("single", "average"):
        for name in ("head", "all", "suffix"):
            group = [r for r in rows if r["tag"] == tag and r["name"] == name]
            good = [r for r in group if r["passed"]]
            perfect = [r for r in good if r["hits"] == 16]
            union = [len(set(r["critical"]) | set(r["same"]) |
                         {i for i, f in enumerate(r["factors"]) if f}) for r in good]
            assert union.count(64) == sum(r["gap"] for r in good)
            print(tag, name, sum(r["discord"] <= 504 for r in group), len(good),
                  sum(r["gap"] for r in good), sum(r["gap"] for r in perfect), len(perfect),
                  sum(len(r["critical"]) for r in good), sum(len(r["same"]) for r in good),
                  *(sum(0 < f <= k for r in good for f in r["factors"]) for k in (1, 16)),
                  sum(union), 64*len(good))
            if tag == "single" and name == "all":
                print("all 64 axial through 8, 16, 64",
                      *(sum(all(0 < f <= k for f in r["factors"]) for r in good) for k in (8, 16, 64)))
    print("fixed length branches", sorted(Counter(b for r in rows if r["passed"]
                                                  for pair in r["branches"] for b in pair).items()))


if __name__ == "__main__":
    assert __debug__
    main()
