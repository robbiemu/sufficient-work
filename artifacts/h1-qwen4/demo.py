"""Replay a real rejection on the authors' synthetic general-gauge trial 21.

Run python3 -B artifacts/h1-qwen4/demo.py. Standard library only.
The fixture contains the balanced binary64 factors from the Spark run.
"""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import isqrt, sqrt
from pathlib import Path
from struct import iter_unpack

from greedy_ref import greedy

DATA = Path(__file__).resolve().parent / "evidence"
D = 64


def require(ok, why):
    if not ok:
        raise ValueError(why)


def table():
    # Paley of order 32 times the 2-point Walsh matrix.
    def entry(p, j):
        i, t = p // 2, j // 2
        a = 1 if not i or not t or pow(i - t, 15, 31) == 1 else -1
        return -a if p & j & 1 else a

    return [[entry(p, j) for j in range(D)] for p in range(D)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def bank(record):
    raw = gzip.decompress((DATA / "trial21.gz").read_bytes())
    require(len(raw) == 128 * D * 8 and sha256(raw).hexdigest() == record["bank"], "factor bytes")
    # Cancel each row's common denominator in every subsequent comparison.
    rows = []
    for row in iter_unpack("<64d", raw):
        values = [v.as_integer_ratio() for v in row]
        common = max(y for _, y in values)
        rows.append([x * (common // y) for x, y in values])
    return rows


def parameters():
    # lambda^2 = 2 ln(4*128*64) = 30 ln 2. Bound ln 2 by the atanh series.
    t = Fraction(1, 3)
    lo = 60 * sum(t**j / j for j in range(1, 32, 2))
    hi = lo + 60 * t**33 / (33 * (1 - t * t))

    def floor(n):
        a = isqrt(int(n * n * lo))
        require(a * a < n * n * lo < n * n * hi < (a + 1) ** 2, "integer boundary")
        return a

    q = 32 * D + floor(32 * D) + 1
    beta = floor(4096)
    require(hi - Fraction(beta, 4096) ** 2 < Fraction(1, 8), "coordinate margin")
    return lo, hi, q, beta, floor(q)


def query(h, r, s):
    base = 1 << 32
    bias = base // 2
    powers = [base**p for p in range(D)]
    columns = [dot(c, powers) for c in zip(*h)]
    out = []
    for row in r:
        word = bias * sum(powers) + sum(a * b * c for a, b, c in zip(row, s, columns))
        z = []
        for _ in range(D):
            word, v = divmod(word, base)
            z.append(v - bias)
        require(word == 0, "digit overflow")
        out.append(max(map(abs, z)))
    return out


def transform(h, x, s):
    out = []
    for row in x:
        signed = [a * b for a, b in zip(row, s)]
        out.append([dot(c, signed) for c in h])
    return out


def main():
    result = json.loads((DATA / "sao.json").read_text())
    record = next(z for z in result["runs"] if z["family"] == "general_gauge" and z["trial"] == 21)
    ref = record["measured"]["other"]["run"]
    x = bank(record)
    h = table()
    expected = result["tables"]["64"]["other"]
    require(sha256(bytes(t % 256 for row in h for t in row)).hexdigest() == expected["sha256"], "table")
    require(
        all(dot(a, b) == (D if i == j else 0) for i, a in enumerate(h) for j, b in enumerate(h)), "Gram"
    )
    lo, hi, q, beta, limit = parameters()
    require(ref["params"] == dict(q=q, beta=beta, limit=limit) and 2 * D * q < 2**32, "scales")
    norms = [dot(v, v) for v in x]
    require(min(norms) > 0, "zero row")

    r = [[(-1 if a < 0 else 1) * isqrt((q * a) ** 2 // n) for a in v] for v, n in zip(x, norms)]
    print("Two balanced 64 by 64 factors. One sign mask for their 128 vectors.")
    print(f"Limit for peak divided by RMS = {sqrt(lo):.6f}. Integer cutoff = {limit - D}.")
    s = [1] * D
    history = []
    readings = []
    active = []
    for name in ("Starting mask", "One repair"):
        peaks = query(h, r, s)
        bad = [i for i, z in enumerate(peaks) if z + D > limit]
        history.append(
            dict(
                active=active, peak=max(peaks), bad=bad, mask="".join("+" if t == 1 else "-" for t in s)
            )
        )
        z = transform(h, x, s)
        ratios = [Fraction(max(map(abs, v)) ** 2, n) for v, n in zip(z, norms)]
        readings.append(ratios)
        require(all(v < lo or v > hi for v in ratios), "uncertain threshold")
        violations = [i for i, v in enumerate(ratios) if v > hi]
        require(violations == bad, "raw and certificate decisions differ on the fixture")
        print(
            f"{name}  peak/RMS = {sqrt(max(ratios)):.6f}  integer peak = {max(peaks)}  failing vectors = {bad}"
        )
        if bad:
            active = bad[:2]
            s = greedy(h, [r[i] for i in active], q, beta, 4096)
    require(not bad and history == ref["attempts"] and active == [99], "unexpected repair history")
    before, after = readings
    rises = sum(b > a for a, b in zip(before, after, strict=True))
    require(after.index(max(after)) == 105 and rises == 55, "peak movement after repair")
    for j in (35, 41):
        print(f"Right column {j}: {sqrt(before[D + j]):.6f} -> {sqrt(after[D + j]):.6f} times RMS")
    print(f"{rises} peaks rose. The largest moved to right column 41.")
    require(
        all(dot(z[i], z[j]) == D * dot(x[i], x[j]) for i in range(D) for j in range(D, 2 * D)),
        "product entry changed",
    )
    print("Repaired right-hand column 35 (zero-based). All 4,096 product entries agree exactly.")


if __name__ == "__main__":
    main()
