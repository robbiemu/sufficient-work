"""Compare the screen to an integer square root and archived Gram diagonals."""
import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import cos, factorial, isqrt, pi, sqrt
from pathlib import Path
from statistics import median

CAL = Path(__file__).resolve().parents[2] / "calibration"
sys.path.insert(0, str(CAL))
import rotation

EPS = Q(347, 500)
CAP = Q(225, 4)
V = 2 * EPS * 14 / 64


def coefficients(m):
    level = 0
    while 2**level < 256 * m:
        level += 1
    pu = min(Q(m, 12), EPS * level / 3)
    a = pu / (8 * (pu + CAP if pu <= CAP else CAP))
    return pu, a * a, V * Q(8, 3 * 255**2)


def word_for(m, need):
    # All possible step sizes are integer multiples of 2^-136.
    bound = need * Q(9 << 272, 2 * m)
    n = isqrt((bound.numerator - 1) // bound.denominator) + 1 if bound else 0
    e = max(0, n.bit_length() - 9)
    j = max(256, (n + (1 << e) - 1) >> e)
    return min(65536, 256 * e + j - 256)


def step(w):
    return Q((256 + w % 256) << (w // 256), 1 << 136)


def verify(m, col, energy, result):
    pu, a2, b2 = coefficients(m)
    hi, lo = max(energy), min(energy)
    w = word_for(m, max(hi * a2, col * b2))
    assert result["available"] == (w < 65536)
    assert result["binding"] == ("weight" if hi * a2 > col * b2 else "activation")
    assert result["refined"] == (pu <= CAP)
    assert Q(result["u"]) * m == 12 * pu and Q(result["v"]) == V
    assert Q(result["coef2"]) == a2
    size = 16 + m + m * 64 * 4 + 2 * 32 * 64 * 8
    assert result["payload"] == size and result["sign_bits"] == m
    assert result["raw"] == 16 * m * 64 and result["small"] == (m >= 43)
    if w == 65536:
        return
    d = step(w)
    s2 = Q(m, 12) * Q(32, 12) * d**2
    assert result["word"] == w and Q(result["step"]) == d and Q(result["sigma2"]) == s2
    assert result["guaranteed"] == (lo >= 4096 * s2)
    assert result["constant_exceeds"] == (lo < 256 * s2)
    # Bound the actual cell sizes directly for every possible active count.
    assert V * col <= Q(m, 12) * (255 * d)**2
    assert all(j * hi <= s2 * (j + 3600 / pu)**2 for j in range(1, 65))
    return s2


def measured():
    old = json.loads((CAL / "summary.json").read_bytes())
    fields, rows, totals = {}, Counter(), Counter()
    order = [0, 12, *(j for j in range(24) if j not in (0, 12))]
    names = ("q", "k", "v", "o", "gate", "up", "down")
    for i, j in enumerate(order):
        data = (CAL / f"clipping/layer-{j:02}.json.gz").read_bytes()
        gram = (CAL / f"lattice-gram/gram-{j:02}.json.gz").read_bytes()
        layer, g = (json.loads(gzip.decompress(b)) for b in (data, gram))
        pin = old["inputs"][str(j)]
        assert sha256(data).hexdigest() == g["pin"] == pin["clip"]
        assert sha256(gram).hexdigest() == pin["gram"]
        assert j == g["layer"] == layer["number"] and len(g["data"]) == len(layer["rows"]) == 7
        for ix, name in enumerate(names):
            key = name + "_proj"
            r, t = layer["rows"][key], g["data"][key]
            pos, meta = 7 * i + ix, r["lattice"]
            m = (896, 128, 128, 896, 4864, 4864, 896)[ix]
            assert r["shape"] == [m, 4864 if ix == 6 else 896] and m == meta["m"]
            assert pos == r["pos"] == t["pos"] and meta["exponent"] == t["powers"]
            rows[m] += 1
            diagonal, start = [], 0
            for n in range(64, 0, -1):
                diagonal.append(t["numerators"][start])
                start += n
            assert start == len(t["numerators"]) and min(diagonal) >= 0
            sums = [sum(diagonal[:32]), sum(diagonal[32:])]
            assert sums == meta["frobenius_sq"] and max(diagonal) == meta["largest_column_sq"]
            unit = Q(2)**t["powers"]
            energy = [unit * x for x in sums]
            result = rotation.screen(meta)
            s2 = verify(m, unit * max(diagonal), energy, result)
            assert s2 and result["guaranteed"] and result["small"] and result["binding"] == "weight"
            for b, index in [(4, 0), (8, 2)]:
                prev, summary = meta["tests"][index], old["cases"][str(pos)][f"64/{b}"]
                cost = 16 + 64 * (b * m + 512)
                assert prev["width"] == 64 and prev["bits"] == b and prev["word"] == summary["word"]
                assert prev["payload"] == cost == summary["bits"] and prev["guaranteed"] == summary["screen"]
                totals[f"W{b}"] += cost
                totals[f"flag{b}"] += prev["guaranteed"]
                totals[f"yes{b}"] += summary["verdict"] == "yes"
            d4 = step(meta["tests"][0]["word"])
            assert Q(meta["tests"][0]["sigma2"]) == Q(2 * m, 9) * d4**2
            fields[pos] = (max(energy) / min(energy), 256 * s2 / min(energy), (step(result["word"]) / d4)**2)
            totals.update({k: result[k] for k in ("payload", "sign_bits", "raw")})
    assert sorted(fields) == list(range(168)) and rows == {128: 48, 896: 72, 4864: 48}
    assert totals == dict(payload=83668608, sign_bits=304128, raw=311427072,
                          W4=83364480, W8=161221248, flag4=1, yes4=48, flag8=168, yes8=168)
    print("All 14 + 154 eligible and smaller, weight binds throughout", sorted(rows.items()))
    print("Bits and historical counts", dict(totals))
    for ix, label in enumerate(("norm ratio", "sufficient upper", "step ratio")):
        values = sorted((v[ix], k) for k, v in fields.items())
        print(label, *(f"{x:.10f}" for x in (sqrt(values[0][0]), median(sqrt(x) for x, _ in values),
                                              sqrt(values[-1][0]))), "max ID", values[-1][1])


def boundaries():
    assert sum(EPS**i / factorial(i) for i in range(6)) > 2
    assert Q(19, 64) < V and Q(695**2, 20) < Q(3 * 255**2, 8)
    assert (8 + 450 / coefficients(39)[0])**2 < Q(3 * 255**2, 8)
    for m in (1, 19, 20, 38, 39, 42, 43, 64, 1 << 235, (1 << 235) + 1):
        _, a2, b2 = coefficients(m)
        for w in (0, 255, 256, 32768, 65535):
            e = Q(2 * m, 9) * step(w)**2 / max(a2, b2)
            for jump in (0, 1):
                x = e * (1 + Q(jump, 1 << 120))
                r = rotation.choose(m, x, [x, x])
                verify(m, x, [x, x], r)
                assert r.get("word", 65536) == w + jump
    for m in (128, 896, 4864):
        for col, e in [(0, [0, 0]), (1, [1, 0]), (1, [1, Q(1, 10000)]), (1, [1, 1])]:
            r = rotation.choose(m, col, e)
            verify(m, col, e, r)
            assert r["guaranteed"] == (e == [1, 1]) and r["constant_exceeds"] != r["guaranteed"]
    print("100 adjacent header checks, 12 zero and rank-one checks passed")

    # Equal first and second task spectra, different relative output axes.
    for n in (63, 64):
        col = (n * step(0))**2
        r = rotation.choose(144, col, [32 * col] * 2)
        s2 = verify(144, col, [32 * col] * 2, r)
        assert r["word"] == 0 and n**2 * s2 == 32 * col
        assert r["guaranteed"] == (n == 64) and not r["constant_exceeds"]
        assert 64 + 64 * ((Q(n, 8))**2 - (Q(n, 8) - 1)**2) == 16 * n
        assert (Q(n**2, 4) - 32)**2 > 128 * n**2
    print("Disjoint relative optima 16/63 and 1/4, coincident axes below 1/4")

    # One fixed output sign vector, then its product with repeated +++-.
    m = 896
    e = m * 82**2
    r = rotation.choose(m, e, [e, e])
    s2 = verify(m, e, [e, e], r)
    assert r["word"] == 32896 and s2 == 448 and 115**2 < e / s2 < 116**2
    assert 3600 < Q(m, 12) * 114 < Q(m, 12) * 115 < 4 * 3600
    projection = [abs(sum((1 if j % 4 != 3 else -1) * cos(pi * i * (j + 0.5) / m)
                          for j in range(m))) * sqrt(2) / m for i in range(1, m)]
    assert abs(projection.pop(m // 2 - 1) - 0.5) < 1e-12 and max(projection) < sqrt(2) / 3
    print("Fixed-sign DC row exceeds cap, +++- largest other DCT projection", f"{max(projection):.10f}")


if __name__ == "__main__":
    measured()
    boundaries()
