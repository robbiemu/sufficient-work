"""Exact native sign and header audit using archived scalar norms only."""

import gzip
import json
import sys
from ast import literal_eval
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, sqrt
from pathlib import Path
from statistics import median

CAL = Path(__file__).resolve().parents[2] / "calibration"
sys.path.insert(0, str(CAL))
import native

if not __debug__:
    raise RuntimeError("This replay requires assertions")

V = Q(347 * 14, 250 * 64)
HEIGHTS = {128: (128, 434, 864), 896: (32, 473, 873), 4864: (64, 505, 883)}


def orthogonal(rows):
    n = len(rows)
    assert all(len(row) == n and set(row) <= {-1, 1} for row in rows)
    words = [sum((v > 0) << k for k, v in enumerate(row)) for row in rows]
    for i, a in enumerate(words):
        assert all(2 * (a ^ b).bit_count() == n for b in words[:i])


def public(r, h):
    orthogonal([[(-1)**((i & j).bit_count()) for i in range(r)] for j in range(r)])
    if h == 1:
        return
    q = h // 2 - 1

    def entry(i, j):
        a, b = i % (q + 1), j % (q + 1)
        if a == b:
            c = 0
        elif not a or not b:
            c = 1
        else:
            c = 1 if pow(a - b, (q - 1) // 2, q) == 1 else -1
        if (i > q) != (j > q):
            return c - (a == b)
        return (-1 if i > q else 1) * (c + (a == b))

    block = [[entry(i, j) for j in range(h)] for i in range(h)]
    orthogonal(block)
    assert block == native.paley(q)


def taylor(z, n):
    value = 1
    for k in range(n, 0, -1):
        value = 1 + value * z / k
    return value


def union(m, hundredths):
    x = Q(hundredths, 100)
    c = x - 3 / x
    return 64 * m * Q(24, 5) / (27 * x * (1 - 3 / x**2)**4 * taylor(c**2 / 2, 64))


def levels():
    assert taylor(Q(347, 500), 6) > 2
    assert V == Q(2429, 8000) and 8 * V < (254 * Q(62, 10000))**2
    assert 64 * Q(257, 256) * Q(107, 100) * Q(145, 10000) < 1
    result = {}
    for m, (r, x, top) in HEIGHTS.items():
        public(r, m // r)
        assert union(m, x) < Q(top, 1000) < Q(9, 10) < union(m, x - 1)
        log = next(i for i in range(32) if 2**i >= 256 * m)
        flat = Q(347 * log, 250 * m)
        cubic = Q(x**2, 10000 * m)
        assert 0 < cubic < flat < 1 and m * flat / 4 <= 49
        assert 1 / (8 + 1568 / (m * cubic)) < Q(145, 10000)
        assert (flat, cubic, Q(x, 100)) == native.level(m)
        result[m] = dict(flat=flat, cubic=cubic)
        print("m", m, "union upper", ceil(union(m, x) * 10**9) / 10**9,
              "adds per transform", m * (r.bit_length() - 1 + m // r - 1))
    return result


def scalar_rows():
    for layer in (0, 12, *(i for i in range(24) if i not in (0, 12))):
        with gzip.open(CAL / f"clipping/layer-{layer:02d}.json.gz") as file:
            block = json.load(file, parse_float=lambda _: None)
        assert block["number"] == layer and len(block["rows"]) == 7
        for key in ("q", "k", "v", "o", "gate", "up", "down"):
            row = block["rows"][key + "_proj"]
            fields = ("m", "exponent", "largest_column_sq", "frobenius_sq")
            yield row["pos"], {k: row["lattice"][k] for k in fields}


def decide(norms, u):
    m = norms["m"]
    unit = Q(2)**norms["exponent"]
    lo, hi = sorted(x * unit for x in norms["frobenius_sq"])
    col = norms["largest_column_sq"] * unit
    assert 0 < lo <= hi and col <= hi <= 32 * col
    # Invert Z <= 8F/sigma - 64 at the limiting weight box.
    goal = max(hi / (8 + 1568 / (m * u))**2, V * col * 2 / 127**2) / (2 * m)
    # In units of 2^-136 a header is an integer mantissa times 2^e.
    needed = ceil(goal * (1 << 272))
    e = next(i for i in range(256) if (511 << i)**2 >= needed)
    a = next(j for j in range(256, 512) if (j << e)**2 >= needed)
    index = e * 256 + a - 256
    noise = 2 * m * Q((a << e)**2, 1 << 272)
    assert 256 * noise <= lo
    payload = 257 * m + 32784
    assert payload < 1024 * m
    return index, noise, 4096 * noise <= lo, payload, 1024 * m, 16 * sqrt(noise / lo)


def quarter_example(u):
    p, f, col2, tau = 32, 1024, 2 * 128**2, 128
    assert f**2 == 32 * col2
    for d in (Q(1), Q(257, 256)):
        sigma = 16 * d
        assert sigma >= f / (8 + 1568 / (128 * u))
        assert (254 * sigma)**2 >= 8 * V * col2
        support = 64 * (sigma**2 + tau**2 - (tau - sigma)**2)
        assert support == 262144 * d
    z = Q(tau, 16) - 1
    assert p * z * u < 49 < p * z * 64 / 128 == 112
    print("quarter equality, larger header obstruction and all-plus violation checked")


def census():
    params = levels()
    quarter_example(params[128]["flat"])
    rows = list(scalar_rows())
    assert [i for i, _ in rows] == list(range(168))
    lines = (CAL / "native.txt").read_text().splitlines()
    for method in ("flat", "cubic"):
        decisions = [decide(n, params[n["m"]][method]) for _, n in rows]
        for (_, n), (word, s2, flag, bits, raw, _) in zip(rows, decisions):
            reported = native.screen(n, method)
            assert reported["available"] and reported["small"] and not reported["constant_exceeds"]
            assert (reported["word"], Q(reported["sigma2"]), reported["guaranteed"],
                    reported["payload"], reported["raw"]) == (word, s2, flag, bits, raw)
        failed = [i for i, d in enumerate(decisions) if not d[2]]
        assert literal_eval(lines[6 if method == "flat" else 10].split(" ", 1)[1]) == failed
        for name, group in (("all", decisions), ("development", decisions[:14]),
                            ("comparison", decisions[14:])):
            n = len(group)
            _, _, passed, sizes, raw, limits = zip(*group)
            fields = next(s.split() for s in lines if s.startswith(method + " " + name + " "))
            counts = [n, n, n, sum(passed), 0, sum(sizes), sum(raw)]
            assert list(map(int, fields[2:9])) == counts
            bound = [min(limits), median(limits), max(limits)]
            assert len(fields) == 12 and max(abs(float(a) - b) for a, b in zip(fields[9:], bound)) < 1e-14
            print(method, name, "pass", sum(passed), "of", n, "bits", sum(sizes), "raw", sum(raw))
        words = b"".join(x[0].to_bytes(2, "big") for x in decisions)
        print(method, "header digest", sha256(words).hexdigest())


if __name__ == "__main__":
    census()
