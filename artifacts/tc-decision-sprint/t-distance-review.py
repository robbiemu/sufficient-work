"""Small independent replay of the T2 distance calculation. Run from repo root."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import copysign, frexp, isqrt
from pathlib import Path
import platform
from unittest.mock import patch

import numpy as np

import audit_tc_t2_distances as driver
import tc_t2_rank_bound as rank

if not __debug__:
    raise RuntimeError("enable assertions")

CAP = 2**26


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def gram(a):
    cols = list(zip(*a, strict=True))
    return [[sum(s*t for s, t in zip(u, v, strict=True)) for v in cols] for u in cols]


def reference(x, r, q):
    """Exact rational quantization and unbounded Python integer products."""
    m, d = x.shape
    p = min(m, d)
    a = x if m >= d else x.T
    scale = 2**(26-max(0, frexp(max(map(abs, a.ravel().tolist())))[1]))
    y = [[scale*F(t) for t in row] for row in a.tolist()]
    ai = [[int(copysign(int(abs(t)+F(1, 2)), t)) for t in row] for row in y]
    errs = [abs(t-z) for u, v in zip(y, ai, strict=True) for t, z in zip(u, v, strict=True)]
    assert max(errs) <= F(1, 2)
    ni = sum(t != 0 for t in errs)
    qa = q.tolist()
    g = max(sum(map(abs, row)) for row in gram(qa))
    z = [[sum(s*t for s, t in zip(u, v, strict=True)) for v in zip(*qa, strict=True)] for u in ai]
    h = 1
    while any(abs(t) >= CAP*h for u in z for t in u):
        h *= 2
    b = [[(2*t+h)//(2*h) for t in row] for row in z]
    rounding = [abs(t-h*w) for u, v in zip(z, b, strict=True) for t, w in zip(u, v, strict=True)]
    assert 2*max(rounding) <= h
    nb = sum(t != 0 for t in rounding)
    H = gram(b)
    diag = sorted((H[i][i] for i in range(p)), reverse=True)
    off = 2*sum(t*t for i, row in enumerate(H) for t in row[:i])
    R = sum(t*t for t in r.tolist())
    terms = [4*g*scale*scale*R, ni*g, nb*h*h]
    budget = sum(terms)
    for i, v in enumerate(terms):
        for w in terms[:i]:
            fl = isqrt(v*w)
            budget += 2*(fl + (fl*fl < v*w))
    k = 0
    while k < p:
        excess = sum(diag[k:]) - F(budget, 4*h*h)
        if excess < 0 or excess**2 < F(off*k*(p-k), p):
            break
        k += 1
    return dict(rows=m, cols=d, radius2=R, scale=scale, projection_norm2_upper=g,
                divisor=h, error4_upper=budget, round_input_count=ni,
                round_product_count=nb, offdiag2=off, diagonal=diag, energy=sum(diag), lower=k)


def compare(x, r, q):
    with patch.object(np.linalg, "eigh", return_value=(None, q/CAP)):
        actual = rank.rank_bound(x, r)
    assert actual == reference(x, r, q)
    return actual


def numerical():
    # Rank-three projector off-diagonal bound attained, with strictly positive loss.
    x = (4*np.eye(4) - .5).astype(np.float32)
    r = np.ones(4, np.int64)
    a = compare(x, r, CAP*np.eye(4, dtype=np.int64))
    excess = a["diagonal"][-1] - F(a["error4_upper"], 4*a["divisor"]**2)
    assert a["lower"] == 4 and excess > 0 and excess**2 == F(3*a["offdiag2"], 4)
    print("Strict off-diagonal equality, lower", a["lower"])
    # Large Gram values with very small matrices and no wide replay.
    for shape in ((1152, 1), (1, 1024)):
        x = np.full(shape, 1-2.**-24, dtype=np.float32)
        x[::2] *= -1
        a = compare(x, np.full(len(x), 4096, np.int64), np.array([[-CAP]], np.int64))
        assert a["energy"] == max(shape)*(CAP-4)**2
        print("Skinny integer Gram", shape, a["energy"])
    # Known feasible k-planes. All error vectors use at most one coordinate.
    rng = np.random.default_rng(91291)
    count = mixed = 0
    for m, d in ((1, 5), (5, 1), (7, 3), (3, 7), (6, 6), (9, 8), (8, 9)):
        p = min(m, d)
        for k in range(p+1):
            r = rng.integers(1, 257, size=m, dtype=np.int64)
            x = np.zeros((m, d), dtype=np.float32)
            x[:, :k] = rng.uniform(-4096, 4096, (m, k))
            if k < d:
                x[np.arange(m), rng.integers(k, d, size=m)] = np.nextafter(r.astype(np.float32), 0)
            if k:
                x[0, 0] = np.float32(-2.**-149)
                if m > 1:
                    x[1, 0] = -4096
            assert rank.rank_bound(x, r)["lower"] <= k
            for q in (-CAP*np.ones((p, p), np.int64), rng.integers(-CAP, CAP+1, (p, p))):
                a = compare(x, r, q)
                assert a["lower"] <= k
                count += 1
                mixed += int(bool(a["round_input_count"] and a["round_product_count"]))
    assert mixed > 0
    print("Feasible-planes seed 91291, native proposals", count//2,
          "fixed integer proposals", count, "both roundings active", mixed)


def lower(t):
    p = min(t["rows"], t["cols"])
    g, h = t["projection_norm2_upper"], t["divisor"]
    D = t["diagonal"]
    assert D == sorted(D, reverse=True) and len(D) == p and sum(D) == t["energy"]
    A, B, C = (4*g*t["scale"]**2*t["radius2"], g*t["round_input_count"],
               h*h*t["round_product_count"])
    E = A+B+C+2*sum(isqrt(n)+(isqrt(n)**2<n) for n in (A*B, B*C, A*C))
    assert E == t["error4_upper"]
    # Compare the integral gap with the ceiling of the exact positive loss.
    for k in range(p):
        loss2 = (4*h*h)**2*t["offdiag2"]*k*(p-k)
        ceiling = isqrt(loss2//p) + (p*isqrt(loss2//p)**2 < loss2)
        if 4*h*h*sum(D[k:]) < E+ceiling:
            return k
    return p


def receipts():
    root = Path("artifacts/tc-decision-sprint")
    manifest = json.loads((root.parent/"tc_spark_public_trace_manifest.json").read_text())["files"]
    caps = (8, 16, 24, 32, 48, 64, 96, 128, 256)
    assert driver.CAPS == caps
    for name in ("code", "prose"):
        path = root/f"t-adaptive-{name}.json"
        doc = json.loads(path.read_text())
        print(name, digest(path))
        assert doc["script_sha256"] == digest("scripts/audit_tc_t2_adaptive.py")
        assert doc["trace"] == f"head_public_{name}.npz"
        assert doc["input_sha256"] == manifest[doc["trace"]]["sha256"]
        assert doc["query_ids"] == [0, 12, 24, 36] and len(doc["by_cut"]) == 2
        assert all(a == 0 and b > 0 for a, b in doc["thresholds"])
        distance = root/f"t-distances-{name}.json"
        rec = json.loads(distance.read_text())
        print(distance.name, digest(distance))
        assert rec["adaptive_sha256"] == digest(path) and rec["script_sha256"] == digest(driver.__file__)
        assert rec["checker_sha256"] == digest(rank.__file__) and len(rec["by_cut"]) == 2
        assert all(rec[z] == doc[z] for z in ("trace", "input_sha256", "query_ids"))
        for j, case in enumerate(doc["by_cut"]):
            rows = case["pair_radii"]
            assert len(rows) == 1152 and all(len(u) == 4 for u in rows)
            assert all(type(t) is int and 0 <= t <= 256 for u in rows for t in u)
            radii = {i: min(t for t in u if t) for i, u in enumerate(rows) if any(u)}
            assert len(radii) == case["rows"] and sum(t > 0 for u in rows for t in u) == case["pairs"]
            # Feed row IDs in place of features and intercept each subset call.
            def inspect(x, r):
                return dict(rows=len(x), selection=dict(zip(x[:,0].tolist(), r.tolist(), strict=True)),
                            lower=0)
            with patch.object(rank, "rank_bound", side_effect=inspect):
                tests = driver.subsets(np.arange(1152)[:, None], case, 4)["tests"]
            assert [c for t in tests for c in t["caps"]] == list(caps)
            output = rec["by_cut"][j]
            for t, saved in zip(tests, output["tests"], strict=True):
                for cap in t["caps"]:
                    assert t["selection"] == {i: z for i, z in radii.items() if z <= cap}
                assert saved["caps"] == t["caps"] and saved["rows"] == t["rows"] and saved["cols"] == 896
                assert saved["radius2"] == sum(r*r for r in t["selection"].values())
                assert lower(saved) == saved["lower"]
            bounds = [s["lower"] for s in output["tests"]]
            assert output["additional_lower"] == max(0, max(bounds)-4)
            print("cut", j, "pairs", case["pairs"], "rows", len(radii),
                  "sum r^2", sum(z*z for z in radii.values()), "subset sizes", [t["rows"] for t in tests],
                  "dimensions", bounds, "additional", output["additional_lower"])


def malformed():
    x = 3*np.eye(5, dtype=np.float32)
    bad = dict(pair_radii=[[1.5,0,0,0]]*5, rows=5, pairs=5)
    try:
        result = driver.subsets(x, bad, 4)
    except ValueError:
        print("Malformed fractional radius rejected")
    else:
        raise AssertionError(("Malformed radius accepted", result["additional_lower"]))


print("Python", platform.python_version(), "NumPy", np.__version__)
for path in (rank.__file__, driver.__file__, "scripts/test_tc_t2_rank_bound.py"):
    print(Path(path).name, digest(path))
numerical()
receipts()
malformed()
