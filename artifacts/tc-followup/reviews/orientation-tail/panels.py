"""Recompute the two transfer banks from their local, frozen group Grams."""
import gzip
import json
from itertools import combinations
from math import comb, exp, fsum, isclose, log, sqrt
from pathlib import Path


N = 64
WIDTH = 68
EDGES = tuple(combinations(range(N), 2))
ROOT = Path(__file__).resolve().parents[2] / "selection"


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b, strict=True))


def combine(groups):
    packed = [fsum(values) for values in zip(*groups, strict=True)]
    assert len(packed) == WIDTH * (WIDTH + 1) // 2
    out = [[0.0] * WIDTH for _ in range(WIDTH)]
    offset = 0
    for i in range(WIDTH):
        for j in range(i, WIDTH):
            out[i][j] = out[j][i] = packed[offset]
            offset += 1
    return out


def inverse(g):
    n = len(g)
    a = [row[:] + [float(i == j) for j in range(n)] for i, row in enumerate(g)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[pivot] = a[pivot], a[i]
        assert a[i][i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i], strict=True)]
    return [row[n:] for row in a]


def positive(g, level):
    # Cholesky pivots test the strict eigenvalue condition in the saved scorer.
    lower = [[0.0] * len(g) for _ in g]
    for i in range(len(g)):
        for j in range(i + 1):
            rem = g[i][j] - dot(lower[i][:j], lower[j][:j])
            if i == j:
                assert rem > level
                lower[i][i] = sqrt(rem - level)
            else:
                lower[i][j] = rem / lower[j][j]


def separate(full):
    products = [row[N:] for row in full[:N]]
    queries = [row[N:] for row in full[N:]]
    positive(queries, 0.0)
    inv = inverse(queries)
    coef = [[dot(row, col) for col in zip(*inv, strict=True)] for row in products]
    vis = [[dot(row, other) for other in products] for row in coef]
    lengths = [full[i][i] - vis[i][i] for i in range(N)]
    assert min(lengths) > 0
    residual = [[(full[i][j] - vis[i][j]) / sqrt(lengths[i] * lengths[j])
                 for j in range(N)] for i in range(N)]
    positive(residual, 1e-9)
    values = [residual[i][j] for i, j in EDGES]
    for i in range(N):
        vis[i][i] = full[i][i]
    return vis, lengths, fsum(x * x for x in values) / len(EDGES), fsum(values) / len(EDGES)


def weights(g, q):
    scores = [fsum(g[i][N:N + q]) / sqrt(g[i][i]) for i in range(N)]
    selected = set(sorted(range(N), key=lambda i: (-scores[i], i))[:16])
    return [int(i in selected) - 0.25 for i in range(N)]


def forms(g, c, b):
    gc = [dot(row[:N], c) for row in g[:N]]
    gb = [dot(row[:N], b) for row in g[:N]]
    return dot(c, gc), dot(b, gb), dot(c, gb)


def compare(g, h, lengths, c, b, saved):
    X, Y, Z = forms(g, c, b)
    x, y, z = forms(h, c, b)
    actual, predicted = Z / sqrt(X * Y), z / sqrt(x * y)
    lam = sqrt(y / x)
    margin = 2 * z - 0.8 * (lam * x + y / lam)
    summands = []
    for i, j in EDGES:
        a = c[i] * b[j] + b[i] * c[j] - 0.8 * (lam * c[i] * c[j] + b[i] * b[j] / lam)
        summands.append(4 * a**2 * lengths[i] * lengths[j])
    variance = fsum(summands)
    for key, measured in (("actual", actual), ("approx", predicted), ("lambda0", lam),
                          ("margin", margin), ("variance1", variance)):
        assert isclose(measured, saved[key], rel_tol=2e-10, abs_tol=1e-11), (key, measured, saved[key])
    assert sum(x > 0 and y > 0 for x, y in zip(c, b, strict=True)) == saved["overlap"]
    good = actual >= 0.8
    assert good == saved["good"]
    releases = []
    for d in (64, 1024):
        upper = variance / (variance + d * margin**2) if margin > 0 else 1.0
        stored = saved["risks"][str(d)]
        assert isclose(upper, stored, rel_tol=2e-10, abs_tol=1e-11)
        assert (upper <= 0.05) == (stored <= 0.05)
        releases.extend((int(upper <= 0.05), int(upper <= 0.05 and not good)))
    return releases


def tails(a, b, d):
    n = comb(N, 2)
    if a > 1 / d:
        kl = a * log(d * a) + (1 - a) * log((1 - a) / (1 - 1 / d))
        matched = exp(-(N // 2) * kl)
        isotropic = (d - 1) / ((d - 1) + n * (d * a - 1)**2)
    else:
        matched = isotropic = 1.0
    signed = min(1.0, 1 / (d * n * b**2)) if b else 1.0
    return matched, signed, isotropic


def bank(tag, depth):
    report = json.loads((ROOT / "results" / f"orientation-{tag}.json").read_bytes())
    a_values, b_values, releases = [], [], [0] * 4
    count = 0
    for name, panel in sorted(report["panels"].items()):
        with gzip.open(ROOT / "transfer" / f"{tag}-{name}.json.gz") as stream:
            record = json.load(stream)
        maps = dict(head=["head"], attention=["head", f"attn{depth-2}", f"attn{depth-1}"],
                    suffix=["head", "final"] + [f"{g}{i}" for i in range(2 * depth // 3, depth)
                                                for g in ("attn", "mlp")])
        groups = dict(zip(record["groups"], record["grams"], strict=True))
        full = combine(list(groups.values()))
        baseline, lengths, a, b = separate(full)
        assert isclose(a, panel["test"]["squared"], rel_tol=2e-10)
        assert isclose(b, panel["test"]["signed"], rel_tol=2e-10)
        a_values.append(a)
        b_values.append(b)
        for method, names in maps.items():
            partial = combine([groups[x] for x in names])
            for query, width in (("single", 1), ("average", 4)):
                saved = panel["pairs"][f"{method}-{query}"]
                pairs = compare(full, baseline, lengths, weights(partial, width), weights(full, width), saved)
                releases = [a + b for a, b in zip(releases, pairs, strict=True)]
                count += 1
    number = len(report["panels"])
    assert number == 16 and count == 96
    a, b = fsum(a_values) / number, fsum(b_values) / number
    summary = report["summary"]
    for d, offset in ((64, 0), (1024, 2)):
        methods = summary["directions"].values()
        assert releases[offset] == sum(x[str(d)]["n"] for x in methods)
        assert releases[offset + 1] == sum(x[str(d)]["wrong"] for x in methods)
        matched, signed, isotropic = tails(a, b, d)
        assert isclose(matched, summary["tails"][str(d)]["squared_tail"], rel_tol=2e-10)
        assert isclose(signed, summary["tails"][str(d)]["signed_two_sided"], rel_tol=2e-10)
        print(tag, d, "A B", f"{a:.9f}", f"{b:.9f}", "matching signed isotropic",
              *(f"{x:.9f}" for x in (matched, signed, isotropic)))
    print(tag, "panels and selections", number, count, "releases and failures", *releases)


if __name__ == "__main__":
    assert __debug__
    bank("70", 6)
    bank("160", 12)
