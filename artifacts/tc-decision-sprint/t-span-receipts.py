"""Independently check a T2 span receipt. Add --trace to recompute the named minors."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

PINS = {
    "head_public_code.npz": "48c445426facbbdb5970ca99691efe3760a6e05096ad4999d697bfdb37f3b327",
    "head_public_prose.npz": "661eee7e69256d71f32cf41eb0d29019a3c66f1e9e95795cf2bf38feda2077ce",
}
PRIMES = (65519, 65521)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1024**2), b""):
            h.update(buf)
    return h.hexdigest()


def residues(x, p):
    """frexp gives an exact dyadic pair, including for binary32 subnormals."""
    assert x.dtype == np.float32 and np.isfinite(x).all()
    mantissa, exponent = np.frexp(x.astype(np.float64))
    table = np.array([pow(2, k-24, p) for k in range(-148,129)], dtype=np.int64)
    z = np.ldexp(mantissa, 24)
    assert np.equal(z, np.trunc(z)).all()
    return z.astype(np.int64) * table[exponent + 148] % p


def determinant(matrix, p):
    """Eliminate on the original minor, using maximal residues as row pivots."""
    a = matrix.copy()
    n = len(a)
    assert a.shape == (n,n) and a.dtype == np.int64 and (a >= 0).all() and (a < p).all()
    # Deferred reduction leaves entries bounded in magnitude by p + n*p^2.
    assert p+n*p**2 < 2**63
    det = 1
    for j in range(n):
        k = j + int(np.argmax(a[j:,j] % p))
        pivot = int(a[k,j]) % p
        if not pivot:
            return 0
        if j != k:
            a[[j,k]] = a[[k,j]]
            det = -det
        det = det*pivot % p
        factors = ((a[j+1:,j:j+1] % p)*pow(pivot, p-2, p)) % p
        a[j+1:,j+1:] -= factors*(a[j,j+1:] % p)
    return det


def check(span, extrema, trace=None):
    r, prev = [json.loads(path.read_text()) for path in (span, extrema)]
    assert r["script_sha256"] == "24277d34e3140d298ad68b295ed08372dfc67064ed12ee567fdb68b832da191f"
    assert prev["script_sha256"] == "fa1933db9174003b1a0a631a75b333da049904c38817d6bd5a15f48c91752f4b"
    assert digest(extrema) == r["receipt_sha256"]
    for key in ("trace", "input_sha256", "width", "numpy", "python"):
        assert r[key] == prev[key]
    assert r["input_sha256"] == PINS[r["trace"]]
    assert prev["query_ids"] == [0,12,24,36] and (prev["candidates"], r["width"]) == (1152,896)
    assert all(all(p % k for k in range(2,257)) for p in PRIMES)
    print(r["trace"], digest(span), "with features" if trace else "receipt structure only")
    if trace:
        assert trace.name == r["trace"] and digest(trace) == r["input_sha256"]
        with np.load(trace, allow_pickle=False) as f:
            v = f["validation_h"][[0,12,24,36]]
            x = f["candidate_h"]
        assert v.shape == (4,896) and x.shape == (1152,896)
    assert set(r["screen"]) == set(prev["screen"]) == {"pooled","enlarged"}
    for name in ("pooled","enlarged"):
        assert len(r["screen"][name]) == 2
        for k, row in enumerate(r["screen"][name]):
            earlier = prev["screen"][name]["by_cut"][k]
            chosen = set(earlier["forced_rows"])
            assert earlier["unresolved"] == earlier["unresolved_pairs"] == 0
            assert earlier["forced_rows"] == sorted(chosen) and chosen <= set(range(1152))
            mask = bytes(i in chosen for i in range(1152))
            assert row["forced_sha256"] == earlier["forced_sha256"] == sha256(mask).hexdigest()
            assert row["cut_index"] == k and row["ambiguous"] == len(chosen) == earlier["forced"]
            size = min(896, 4+len(chosen))
            assert row["validation_rank"] == 4 and row["additional"] == size-4
            assert row["saved_vs_independent"] == len(chosen) - size + 4
            assert sorted(w["prime"] for w in row["witnesses"]) == list(PRIMES)
            dets = {}
            for w in row["witnesses"]:
                cols, basis, p = w["columns"], w["additional"], w["prime"]
                assert len(cols) == len(set(cols)) == size == w["minor"] and set(cols) <= set(range(896))
                assert basis == sorted(set(basis)) and len(basis) == size-4 and set(basis) <= chosen
                if trace:
                    minor = np.vstack((v, x[basis]))[:,cols]
                    dets[p] = determinant(residues(minor, p), p)
                    assert dets[p]
            print(name, k, "ambiguous", len(chosen), "additional", size-4, "determinants", dets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("span", type=Path)
    parser.add_argument("extrema", type=Path)
    parser.add_argument("--trace", type=Path)
    args = parser.parse_args()
    check(args.span, args.extrema, args.trace)
