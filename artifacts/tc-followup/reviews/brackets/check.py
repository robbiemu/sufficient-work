"""Local arithmetic and replay review on small examples and one measured projection."""
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from math import isclose, lcm
from pathlib import Path
from unittest.mock import patch
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CAL = HERE.parents[1] / "calibration"
sys.path.insert(0, str(CAL))
import brackets as job
import validated

sample = runpy.run_path(str(HERE.parent / "interval" / "check.py"))["sample"]


def rejected(f):
    try:
        f()
    except AssertionError:
        return
    raise AssertionError("accepted altered data")


def boundaries():
    _, meta, g = sample((32, 0), (32, 0))
    q, x = [0]*128, [0]*128
    q[0] = x[96] = 1
    x[0] = x[32] = 7
    w = dict(price=2**41, Q=[3, q], X=[0, x])
    a = job.verify(g, meta["tests"][0], w)
    assert a["eta"] is None and a["resolved"] == "yes"
    assert (F(a["lower"]), F(a["upper"])) == (F(361, 4096), F(2861, 16384))
    _, m, z = sample((8, 0), (32, 0))
    empty = dict(price=0, Q=[0, []], X=[0, []])
    b = job.verify(z, m["tests"][0], empty)
    assert b["eta"] is None and b["resolved"] == "no" and F(b["lower"]) == F(361, 256)
    print("No dual", a["resolved"], a["lower"], a["upper"], b["resolved"], b["lower"])

    # Passing six-bit header d=1/4 at m=72, s=1. The header need not be minimal.
    case = dict(meta["tests"][1], word=126*256, step="1/4", sigma2="1",
                guaranteed=False, constant_exceeds=False)
    assert F(meta["tests"][1]["step"]) < F(1, 4)
    k = 2**90
    q, x = [5] + [0]*255, [0]*256
    for i, v in enumerate((4, 2, 2, 2)):
        x[64*i] = x[64*i+32] = v*k
    for delta in (0, 1):
        x[64] = 2*k+delta
        u = job.verify(g, case, dict(price=0, Q=[4, q], X=[90, x]))
        n = 16*k-delta
        _, _, small = sample((n, 0), (n, 0), -90)
        v = job.verify(small, case, empty)
        assert u["eta"] is v["eta"] is None
        assert F(u["upper"]) == F(1, 4) + F(4*k*delta+delta**2, 1024*k*k)
        assert F(v["lower"]) == F(64*k*k, n*n)
        assert float(F(u["upper"])) == float(F(v["lower"])) == 0.25
        assert u["resolved"] == ("unknown" if delta else "yes")
        assert v["resolved"] == ("no" if delta else "unknown")
        print("Quarter boundary", delta, u["resolved"], v["resolved"])

    base = job.cases(meta, g)
    for exponent in (112, 200):
        _, m, z = sample((32, 0), (32, 0), exponent)
        scaled = job.cases(m, z)
        for old, new in zip(base, scaled, strict=True):
            if exponent == 200:
                assert new["cert"]["resolved"] == "unavailable"
                continue
            trial = deepcopy(old["trial"])
            trial["Q"][0] += exponent
            trial["X"][0] -= exponent
            assert new["trial"] == trial and new["cert"] == old["cert"]
            for key in ("equal", "losses"):
                assert new["numeric"][key] == [y*2**(2*exponent) for y in old["numeric"][key]]
    print("Six transports at 2^112 and six unavailable headers at 2^200")

    changed = deepcopy(meta)
    changed["tests"][0]["word"] = 0
    rejected(lambda: job.cases(changed, g, base))
    damaged = deepcopy(base)
    damaged[0]["numeric"]["relative"] = -3
    rejected(lambda: job.cases(meta, g, damaged))
    job.cases(meta, g, damaged, exact_only=True)
    damaged[0]["cert"]["upper"] = "-1"
    rejected(lambda: job.cases(meta, g, damaged, exact_only=True))
    for mode in (False, True):
        replay = job.cases(meta, g, [None]*6, exact_only=mode)
        assert [v["cert"] for v in replay] == [v["cert"] for v in base]
    print("Header, default numeric and exact bound edits rejected")
    print("Original driver regenerates null cases in both modes")
    strict(meta, g, base)


def strict(meta, g, base):
    # Exercise the read boundary with synthetic objects and no receipt files.
    code = job.transport.files()
    code["brackets.py"] = sha256((CAL / "brackets.py").read_bytes()).hexdigest()
    prod = dict(number=0, rows={i: dict(lattice=meta, pos=i) for i in range(7)})
    gram = dict(pin="p", code=code, layer=0, data={i: dict(g, pos=i) for i in range(7)})
    ref = dict(code=code, clip="p", gram="g", layer=0)

    def read(first, inputs=ref):
        records = {i: base for i in range(7)}
        records[0] = first
        out = dict(inputs=inputs, trials=records, seconds=1, peak=1)
        with patch.object(job.transport, "load", side_effect=[(prod, "p"), (gram, "g"), (out, "o")]):
            return validated.read(CAL, 0)[2]["trials"][0]

    with patch.object(job, "numerical", side_effect=AssertionError("unexpected generation")):
        job.cases(meta, g, read(base), exact_only=True)
    for bad in (None, [None]*6, base[:-1]+[None], base[1:]):
        rejected(lambda: read(bad))
    rejected(lambda: read(base, dict(ref, gram="stale")))
    malformed = deepcopy(base)
    malformed[0]["trial"]["X"][1].pop()
    rejected(lambda: read(malformed))
    print("Strict replay rejects missing maps, nulls, short lists, stale binding and short X")


def check_cap(B, unit, t, eta, ss):
    """Strict positivity by an independently proposed integer congruence."""
    prices = [t]*32 + [1-t]*32
    keep = [i for i, p in enumerate(prices) if p]
    d = [ss*eta**2/(unit*prices[i]) for i in keep]
    den = lcm(*(v.denominator for v in d))
    cap = np.diag(np.array([int(v*den) for v in d], dtype=object)) - B[np.ix_(keep, keep)]*den
    # Floating operations propose a square basis only.
    a = cap.astype(float)
    basis = np.linalg.inv(np.linalg.cholesky(a/np.max(np.abs(a))))
    P = np.rint(basis * (2**48 / np.max(np.abs(basis)))).astype(np.int64).astype(object)
    congruent = (P @ cap) @ P.T
    assert np.array_equal(congruent, congruent.T)
    assert all(2*congruent[i, i] > sum(abs(x) for x in row) for i, row in enumerate(congruent))


def header(meta, case, G, unit):
    m, r, bits = meta["m"], case["width"], case["bits"]
    assert meta["largest_column_sq"] == max(G.diagonal())
    gamma2 = min(1, F(347*((4*r*(m+64)-1).bit_length()), 250*r))
    floor = max((gamma2*m/(3*(2**bits-1)**2))**2*meta["largest_row_sq"],
                gamma2*F(8, 3*255**2)*max(G.diagonal()))*unit
    def noise(word):
        e, j = divmod(word, 256)
        d = (256+j)*F(2)**(e-136)
        return F(m, 12)*F(32, 12)*d*d
    word = case["word"]
    assert 0 < word < 65536 and noise(word-1) < floor <= noise(word)
    assert noise(word) == F(case["sigma2"])
    return noise(word)


def independent(meta, case, G, unit, item):
    ss = header(meta, case, G, unit)
    trial, cert = item["trial"], item["cert"]
    t = F(trial["price"], 2**42)
    (a, q), (b, x) = trial["Q"], trial["X"]
    Q = np.array(q, dtype=object).reshape(64, -1)
    X = np.array(x, dtype=object).reshape(-1, 64)
    den = 2**(a+b)
    # Expand the squared bias without constructing I-QX.
    H = G @ Q
    A, Z = Q.T @ H, H @ X
    B = G*den**2 - (Z + Z.T)*den + (X.T @ A) @ X
    eta = F(cert["eta"])
    check_cap(B, unit/den**2, t, eta, ss)
    noise = case["width"]*ss
    shared = noise + ss*unit*A.trace()*F(2)**(-2*a)
    energy, loss, dual = [], [], []
    for i in (0, 32):
        sl = slice(i, i+32)
        E = G[sl, sl].trace()*unit
        bias = B[sl, sl].trace()*unit/den**2
        nx = sum(v*v for v in X[:, sl].flat)*F(2)**(-2*b)
        energy.append(E)
        loss.append((shared+bias+nx)/E)
        dual.append(noise + 2*(E-Z[sl, sl].trace()*unit/den)/eta - bias/eta**2)
    def mix(v):
        return v[1]+t*(v[0]-v[1])
    lo, hi = max(noise/min(energy), mix(dual)/mix(energy)), max(loss)
    assert (lo, hi) == (F(cert["lower"]), F(cert["upper"]))
    assert 0 <= hi-lo <= F(1, 100000) and cert["tight"]
    assert (4*hi <= 1 if cert["resolved"] == "yes" else 4*lo > 1)
    # Independent SVD on a square root of the exact Gram for numerical comparisons.
    eig, V = np.linalg.eigh(G.astype(float)*float(unit))
    C = np.sqrt(np.maximum(0, eig))[:, None] * V.T
    num = item["numeric"]
    assert num["price"] == trial["price"]
    for key, price in (("equal", 0.5), ("losses", float(t))):
        D = np.sqrt(np.repeat([price, 1-price], 32))
        U, tau, _ = np.linalg.svd(C*D)
        ridge = np.maximum(1, tau/np.sqrt(float(ss)))
        cost = float(noise) + float(ss)*(ridge-1).sum()
        predicted = cost + (((U.T @ C)**2/ridge[:, None]).sum(axis=0)).reshape(2, 32).sum(axis=1)
        assert all(isclose(x, y, rel_tol=1e-9) for x, y in zip(predicted, num[key], strict=True))
        assert np.count_nonzero(ridge > 1) == num["equal_rank" if key == "equal" else "rank"]
    assert isclose(num["relative"], float(mix(predicted)/mix(energy)), rel_tol=1e-9)
    print(case["width"], case["bits"], cert["resolved"], f"{float(lo):.9f}", f"{float(hi):.9f}")


def measured():
    source = (CAL / "clipping/layer-00.json.gz").read_bytes()
    exact = json.loads(gzip.decompress((CAL / "lattice-gram/gram-00.json.gz").read_bytes()))
    assert exact["pin"] == sha256(source).hexdigest()
    assert exact["code"]["product_gram.py"] == sha256((CAL / "product_gram.py").read_bytes()).hexdigest()
    row = json.loads(gzip.decompress(source))["rows"]["down_proj"]
    g, meta = exact["data"]["down_proj"], row["lattice"]
    assert row["pos"] == g["pos"] == 6
    G = np.empty((64, 64), dtype=object)
    for (i, j), x in zip(((i, j) for i in range(64) for j in range(i, 64)), g["numerators"], strict=True):
        G[i, j] = G[j, i] = x
    assert [G[:32, :32].trace(), G[32:, 32:].trace()] == meta["frobenius_sq"]
    items = job.cases(meta, g)
    assert [i["cert"]["resolved"] for i in items] == ["no", "yes", "yes"]*2
    print("Layer 00 down_proj, width bits decision lower upper")
    for case, item in zip(meta["tests"], items, strict=True):
        independent(meta, case, G, F(2)**g["powers"], item)


if __name__ == "__main__":
    print("Python", sys.version.split()[0], "NumPy", np.__version__)
    boundaries()
    measured()
