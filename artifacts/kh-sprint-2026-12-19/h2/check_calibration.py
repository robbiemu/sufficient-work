"""Replay the archived H2 sign choices and certify calibration crest inequalities.

Usage: python -B check_calibration.py BANK FIT.json
Only BANK/capture.json and the four cal*.npy arrays are used from BANK.
The sign replay uses floating point. Its margins are diagnostics, not error bounds.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform

for var in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[var] = "1"

import numpy as np

CAPTURE = "f9321a49b32885bb2ffd0f3b551a7286c8d926a852e8027d6902ed70cb888da3"
FIT = "90340cb7e0a71b6c8b605050bbc5082a2b3f3e64e5c336d1e2fccd02ef321069"
H = np.array([[(-1) ** ((i & j).bit_count()) for i in range(128)] for j in range(128)])
TILE = 2048


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def parity_cosh(x, s, start, n):
    return np.cosh((x[:, start : start + n] * s[start : start + n]) @ H[:n, :n])


def averages(x, s, start, n):
    return np.concatenate(
        [parity_cosh(x[i : i + TILE], s, start, n).mean(axis=1) for i in range(0, len(x), TILE)]
    )


def shift_scores(x, s, start, n, outside):
    # G[i,j] sums the weighted cosh products for frequencies i and j over rows.
    # A shift k pairs i with i XOR k. The common divisor n cancels.
    gram = np.zeros((n, n))
    for i in range(0, len(x), TILE):
        rows = x[i : i + TILE]
        a = parity_cosh(rows, s, start, n)
        b = parity_cosh(rows, s, start + n, n)
        gram += a.T @ (outside[i : i + TILE, None] * b)
    freq = np.arange(n)
    return gram[freq, freq ^ freq[:, None]].sum(axis=1)


def choose(rows):
    count, width = rows.shape
    x = rows.astype(float)
    energy = np.einsum("ij,ij->i", x, x)
    x *= np.sqrt(2 * math.log(2 * count * width) / np.where(energy, energy, 1))[:, None]
    s = np.ones(width, dtype=int)
    decisions = []
    # Width-one children admit only shift 0. Start with the resulting pairs.
    n = 2
    blocks = [averages(x, s, j, n) for j in range(0, width, n)]
    while n < width:
        parents = []
        for i in range(0, len(blocks), 2):
            start = i * n
            # Earlier pairs have merged, later pairs have not. Rebuild the
            # product over all disjoint blocks except these two children.
            outside = np.ones(count)
            for block in parents + blocks[i + 2 :]:
                outside *= block
            costs = shift_scores(x, s, start, n, outside)
            require(np.isfinite(costs).all() and costs.min() > 0, "invalid shift scores")
            k = 0
            while len(costs) > 1:
                # The surviving full shifts form an interval [k, k+len(costs)).
                half = len(costs) // 2
                zero, one = float(costs[:half].mean()), float(costs[half:].mean())
                decisions.append(
                    dict(
                        start=start,
                        child_width=n,
                        first_shift=k,
                        half=half,
                        zero=zero,
                        one=one,
                        relative=abs(zero - one) / max(zero, one),
                    )
                )
                if one < zero:
                    k += half
                    costs = costs[half:]
                else:
                    costs = costs[:half]
            s[start + n : start + 2 * n] *= H[k, :n]
            if 2 * n < width:
                parents.append(averages(x, s, start, 2 * n))
        blocks = parents
        n *= 2
    return "".join("+" if t > 0 else "-" for t in s), decisions


def exact(row, signs, limit):
    # All finite FP32 values are multiples of 2^-149.
    v = [int(math.ldexp(float(t), 149)) * int(s) for t, s in zip(row, signs)]
    bound = limit * sum(t * t for t in v)
    return all(
        sum(int(h) * t for h, t in zip(freq, v)) ** 2 <= bound for freq in H[: len(v), : len(v)]
    )


def crest(rows, masks, limit):
    # Scale each row by a positive power of two and round to q. Then
    # |q_j| <= 2^23, |error_j| <= 1/2, so peak <= peak(q)+width/2 and
    # energy >= sum(q_j^2 - |q_j|). FP64 sums in q @ (+/-1) are exact
    # integers (every partial sum <= 2^30 in magnitude). Both squared
    # bounds fit signed int64 for width, limit <= 128.
    count, width = rows.shape
    require(
        rows.dtype == np.float32 and 2 <= width <= 128 and width % 2 == 0 and 0 <= limit <= 128,
        "crest geometry",
    )
    signed = [np.array([1 if c == "+" else -1 for c in m]) for m in masks]
    matrices = [(s[:, None] * H[:width, :width]).astype(float) for s in signed]
    fallbacks, violations = 0, []
    for i in range(0, count, TILE):
        r = rows[i : i + TILE].astype(float)
        _, exponent = np.frexp(np.max(abs(r), axis=1))
        q = np.rint(np.ldexp(r, (23 - exponent)[:, None]))
        require(np.max(abs(q)) <= 2**23, "scaling")
        ints = q.astype(np.int64)
        bound = limit * (ints * ints - abs(ints)).sum(axis=1)
        for m, matrix in enumerate(matrices):
            peak = np.max(abs(q @ matrix), axis=1).astype(np.int64)
            for j in np.flatnonzero((peak + width // 2) ** 2 > bound):
                fallbacks += 1
                if not exact(r[j], signed[m], limit):
                    violations.append([m, i + int(j)])
    return dict(
        limit=limit,
        checks=count * len(masks),
        exact_fallbacks=fallbacks,
        violations=len(violations),
        first_violations=violations[:5],
    )


def check(root, arrays, bank, sites, columns):
    require(bank["sites"] == sites and bank["brackets"] == [2, 3], "bank")
    parts = []
    for i in sites:
        name = f"cal{i}"
        path = root / (name + ".npy")
        require(digest(path) == arrays[name]["sha256"], name)
        data = np.load(path, mmap_mode="r", allow_pickle=False)
        require(
            data.shape == (576, columns) and data.dtype == np.float32 and np.isfinite(data).all(),
            name,
        )
        parts.append(data.reshape(-1, 128))
    rows = np.concatenate(parts)
    runs = bank["plain"] + sum((bank["trials"][str(k)] for k in bank["brackets"]), [])
    masks = sorted({r["mask"] for r in runs})
    (target,) = {r["mask"] for r in runs + bank["pilots"] if r["arm"] == "dyadic"}
    limit = math.ceil(2 * math.log(256 * len(rows)))
    require(all(len(m) == 128 and set(m) <= set("+-") for m in masks), "signs")
    require(
        all(
            r["group_count"] == len(rows)
            and r["crest_limit"] == limit
            and r["crest_pass"] is True
            and r["mask"] in masks
            for r in runs + bank["pilots"]
        ),
        "frozen crest claims",
    )
    mask, decisions = choose(rows)
    different = [j for j, (a, b) in enumerate(zip(mask, target)) if a != b]
    audit = crest(rows, masks, limit)
    require(len(decisions) == 120, "shift bit count")
    return dict(
        sites=sites,
        groups=len(rows),
        retained_masks=len(masks),
        mask=mask,
        differing_signs=different,
        shift_bits=len(decisions),
        ties=sum(d["relative"] == 0 for d in decisions),
        minimum_margin=min(decisions, key=lambda d: d["relative"]),
        crest=audit,
        passed=not different and audit["violations"] == 0,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bank", type=Path)
    p.add_argument("fit", type=Path)
    args = p.parse_args()
    manifest = args.bank / "capture.json"
    require(digest(manifest) == CAPTURE and digest(args.fit) == FIT, "archive pins")
    fit = json.loads(args.fit.read_text())
    require(fit["capture"] == CAPTURE and fit["width"] == 128, "capture link")
    arrays = json.loads(manifest.read_text())["arrays"]
    banks = {
        name: check(args.bank, arrays, fit["banks"][name], sites, columns)
        for name, sites, columns in (("mlp", [1, 3], 8960), ("attention", [0, 2], 1536))
    }
    passed = all(bank["passed"] for bank in banks.values())
    print(
        json.dumps(
            dict(
                capture=CAPTURE,
                fit=FIT,
                checker=digest(Path(__file__)),
                python=platform.python_version(),
                numpy=np.__version__,
                banks=banks,
                passed=passed,
            ),
            indent=2,
            allow_nan=False,
        )
    )
    require(passed, "calibration mismatch")


if __name__ == "__main__":
    main()
