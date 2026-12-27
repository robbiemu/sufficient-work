"""Audit the saved decisions from the packed arrays with integer enclosures."""
import csv
import gzip
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from pathlib import Path

X = Path(__file__).resolve().parents[2]
STUDY = X / "query-orientations"
ROWS = range(64)
UNIT = 10**20
RULES = ("box", "center64", "center1024", "signal64", "signal1024")
INDEX = {pair: i for i, pair in enumerate((i, j) for i in range(68) for j in range(i, 68))}
INDEX.update({(j, i): idx for (i, j), idx in INDEX.items()})


def names():
    for k, i, loss in product(("easy", "challenge", "openbook", "hellaswag"),
                              range(8), ("text", "letter")):
        name = f"{k}{i}-{loss}"
        yield "primary", name, "grams/" + name
    for model in ("70", "160"):
        for k, i in product(("common", "quartz", "wiki", "program"), range(4)):
            name = f"{model}-{k}{i}"
            yield "paired" if i else "extra", name, "transfer/" + name
        for k in ("bool", "extract", "math", "same"):
            name = f"{model}-{k}"
            yield "paired", name, "fresh/" + name + "-reference-reference"


def load(path):
    with gzip.open(X / "selection" / (path + ".json.gz")) as f:
        return json.load(f)


def dyadic(a):
    x, y = a.as_integer_ratio()
    assert 2**192 % y == 0
    return x * (2**192 // y)


def combine(groups):
    packed = list(map(sum, zip(*groups, strict=True)))
    assert len(packed) == 2346
    return [[packed[INDEX[i, j]] for j in range(68)] for i in range(68)]


def views(group, name, z):
    depth = 12 if name.startswith("160-") else 6
    obj = load(z)
    assert obj["ids"] == list(range(68))
    if group == "primary":
        assert name == obj["key"]+"-"+obj["loss"]
    else:
        assert name == obj["model"]+"-"+obj["key"]
    parts = {tag: list(map(dyadic, a)) for tag, a in zip(obj["groups"], obj["grams"], strict=True)}
    assert len(parts) == 3 + 2*depth
    full, head = combine(parts.values()), combine([parts["head"]])
    if group == "paired":
        lines = load("depth/" + name)
        assert len(lines["grams"]) == depth
        key = lines["names"].index("key")
        keys = combine([parts["head"]] + [map(dyadic, row[key]) for row in lines["grams"]])
    for n in (1, 4):
        query = range(64, 64+n)
        def power(g):
            return sum(g[i][j] for i in query for j in query)
        q = power(full)
        visible = head
        yield n, "head", depth, 0, head, full
        used = [parts["head"]]
        for paid in range(depth):
            if 10*power(visible) >= 9*q:
                break
            if paid == 0:
                used.append(parts["final"])
            used += [parts[s + str(depth-1-paid)] for s in ("mlp", "attn")]
            visible = combine(used)
        else:
            raise AssertionError("No proper suffix")
        yield n, "suffix", depth, paid, visible, full
        if group == "paired":
            yield n, "key", depth, depth, keys, full


def signed_root(sign, numerator, denominator):
    # The desired signed square root is in [y,y+1] after scaling.
    y = isqrt(numerator * UNIT**2 // denominator)
    return y if sign >= 0 else -1-y


def scores(g, n):
    dots = [sum(row[64:64+n]) for row in g]
    power = sum(dots[64:64+n])
    norm = [g[i][i] for i in ROWS]
    assert min(power, *norm) > 0
    keys = [signed_root(dots[i], dots[i]**2, norm[i]*power) for i in ROWS]
    rank = sorted(ROWS, key=keys.__getitem__, reverse=True)
    assert all(keys[i] > keys[j]+1 for i, j in zip(rank, rank[1:]))
    return norm, dots, power, keys, rank


def form(g, a, b):
    x, y = set(a[:16]), set(b[:16])
    return sum((3 if i in x else -1)*(3 if j in y else -1)*g[i][j] for i in ROWS for j in ROWS)


def targets(g, a, b, row):
    pos = {x: i for i, x in enumerate(b)}
    discord = sum(pos[i] > pos[j] for i, j in combinations(a, 2))
    hits = sum(pos[i] < 16 for i in a[:16])
    xx, yy, xy = form(g, a, a), form(g, b, b), form(g, a, b)
    assert min(xx, yy) > 0 and xy*xy <= xx*yy
    assert (discord, hits) == (int(row["disc"]), int(row["hits"]))
    cosine = signed_root(xy, xy*xy, xx*yy)
    assert abs(cosine - Fraction(row["cosine"])*UNIT) + 1 <= UNIT // (2*10**9)
    return discord <= 504, hits >= 12, xy >= 0 and 25*xy**2 >= 16*xx*yy


def profile(u, k, row):
    # Each product has error at most 2*UNIT+1 in units of UNIT**2.
    assert max(map(abs, u+k)) < UNIT
    a = sum(x*x for x in u)
    b = sum(x*y for x, y in zip(u, k, strict=True))
    c = sum(y*y for y in k)
    err = 64*(2*UNIT + 1)
    scale = 64*UNIT**2
    half = scale // (2*10**12)
    assert abs(Fraction(row["energy"])*scale - a) + err < half
    # Z >= z iff z <= A and (A-z)(C+z) >= max(0,B)^2 for z >= 0.
    def passes(z, e):
        return z <= a+e and (a+e-z)*(c+e+z) >= max(0, b-e)**2
    reported = Fraction(row["profiled"]) * scale
    assert reported > half and passes(reported-half, -err) and not passes(reported+half, err)


def gap(beta, gamma):
    return max(0, beta+min(0, gamma))*max(0, beta-min(0, gamma))


def decisions(g, visible, norm, q):
    v, a, e, _, rank = visible
    r = [norm[i]-v[i] for i in ROWS]
    length = form(g, rank, rank)
    assert min(q-e, length, *r) > 0
    base = [signed_root(a[i], a[i]**2, norm[i]*q) for i in ROWS]
    amp = [signed_root(1, r[i]*(q-e), norm[i]*q) for i in ROWS]
    loadings = [signed_root(a[i], a[i]**2*r[i]*(q-e), norm[i]*q*v[i]*e) for i in ROWS]
    selected = set(rank[:16])
    totals = [[0]*6 for _ in RULES]
    for i, j in combinations(rank, 2):
        beta = base[i]-base[j]
        span = amp[i]+amp[j]
        if beta-1 > span+2:
            continue
        assert beta+1 < span and span > 0
        gamma = loadings[i]-loadings[j]
        crossing = i in selected and j not in selected
        if crossing:
            # The packed scale cancels. length = 16 L^2.
            raw = norm[i]+norm[j]-2*g[i][j]+2*isqrt(r[i]*r[j])
            assert raw > 0
            wl = min(UNIT, (400*UNIT*raw)//(9*length))
            wh = min(UNIT, -((-400*UNIT*(raw+2))//(9*length)))
        bounds = [(UNIT, UNIT)]
        for offset, radius in ((0, 0), (gamma, 1)):
            gl = gap(beta-1, offset-radius)
            gh = gap(beta+1, offset+radius)
            assert 0 <= gl <= gh
            for d in (64, 1024):
                low = UNIT*span**2 // (span**2 + d*gh)
                high = -((-UNIT*(span+2)**2) // ((span+2)**2 + d*gl))
                bounds.append((low, high))
        for total, (lo, hi) in zip(totals, bounds, strict=True):
            total[0] += lo
            total[1] += hi
            if crossing:
                total[2] += lo
                total[3] += hi
                total[4] += lo*wl
                total[5] += hi*wh
    releases = {}
    for label, sums in zip(RULES, totals, strict=True):
        divisor = 1 if label == "box" else 20
        releases[label] = []
        for m, den in enumerate((505*UNIT, 25*UNIT, UNIT**2)):
            lo, hi = sums[2*m:2*m+2]
            bound = den // divisor
            assert lo >= bound or hi < bound
            releases[label].append(hi < bound)
            if divisor == 20:
                assert max(lo-bound, bound-hi)*10**9 > den
    return releases


def check_summary(groups):
    lines = iter((STUDY / "counts.txt").read_text().splitlines())
    for n, method in product((1, 4), ("head", "suffix", "key")):
        items = groups[n, method]
        count = len(items)
        assert count == (32 if method == "key" else 104)
        first = next(lines).split()
        truth = [sum(g[j] for r, g in items) for j in range(3)]
        levels = sum(int(r["blocks"]) for r, g in items)
        costs = [64*levels, 64*sum(int(r["depth"]) for r, g in items)]
        assert first[:3] == [str(n), method, str(count)]
        assert list(map(int, first[6:8]+first[-3:])) == costs+truth
        remaining = set(RULES)
        for _ in RULES:
            label, *rest = next(lines).split()
            remaining.remove(label)
            assert len(rest) == 3
            for j, saved in enumerate(rest):
                approved = [r for r, g in items if r[label][j] != "-"]
                wrong = sum(r[label][j] == "!" for r in approved)
                resume = costs[0]-64*sum(int(r["blocks"])-int(r["depth"]) for r in approved)
                restart = sum(int(r["depth"]) + int(r["blocks"])*(r[label][j] == "-")
                              for r, g in items)*64
                charge = [len(approved), wrong, 64*(count-len(approved)), resume, restart]
                assert wrong == 0 and list(map(int, saved.split("/"))) == charge
                if n == 1 and j == 2 and method == "suffix":
                    print("Suffix direction", label, *charge)
        for field in ("energy", "profiled"):
            line = next(lines).split()
            assert line[0] == field
            mean = sum(Fraction(r[field]) for r, g in items)/count
            for x in (mean-Fraction(1, 2*10**12), mean+Fraction(1, 2*10**12)):
                for value, s in zip((x, 1/(64*x), 1/(1024*x)), [line[2]]+line[-2:], strict=True):
                    assert abs(Fraction(s)-value) < Fraction(1, 2*10**8)
            if field == "profiled":
                print(n, method, count, "good", *truth, "mean and tails", line[2], *line[-2:])
        extra = [sum(r["signal1024"][j] != "-" and r["box"][j] == "-" for r, g in items)
                 for j in range(3)]
        assert next(lines).endswith(str(extra))
    assert next(lines, None) is None


def first_suffix(items):
    # Descriptive checks after seeing the original outcomes.
    high = [r for r, _ in items if r["signal1024"][2] == "+"]
    assert sum(r["blocks"] == "12" for r, _ in items) == 20
    assert len(high) == 31 and all(r["blocks"] == "6" for r in high)
    print("Signal 1024 primary, paired and counts at 16, 15, 14 hits",
          *(sum(r["group"] == group for r in high) for group in ("primary", "paired")),
          *(sum(int(r["hits"]) == h for r in high) for h in (16, 15, 14)))
    box = {r["task"] for r, _ in items if r["box"][2] == "+"}
    for label in ("signal64", "signal1024"):
        signal = {r["task"] for r, _ in items if r[label][2] == "+"}
        accepted = box | signal
        refused = [r for r, _ in items if r["task"] not in accepted]
        paid = sum(int(r["depth"]) for r, _ in items)
        restart = paid + sum(int(r["blocks"]) for r in refused)
        resume = restart - sum(int(r["depth"]) for r in refused)
        print(label, "intersection, union, fallbacks, resume, restart",
              len(box & signal), len(accepted), 64*len(refused), 64*resume, 64*restart)


def main():
    assert __debug__
    with (STUDY / "prices.csv").open() as fh:
        rows = list(csv.DictReader(fh))
        table = {(r["group"], r["task"], int(r["query"]), r["method"]): r
                 for r in rows}
    assert len(table) == len(rows) == 480
    groups = defaultdict(list)
    for group, name, z in names():
        for n, mode, depth, paid, g, full in views(group, name, z):
            row = table.pop((group, name, n, mode))
            assert (int(row["blocks"]), int(row["depth"])) == (depth, paid)
            norm, dots, q, _, b = scores(full, n)
            visible = scores(g, n)
            predicted = decisions(g, visible, norm, q)
            v, a, e, k, rank = visible
            good = targets(full, rank, b, row)
            for label, releases in predicted.items():
                assert row[label] == "".join(("+" if y else "!") if release else "-"
                                             for release, y in zip(releases, good, strict=True))
            if n == 1:
                assert all(row[f"center{d}"] == row[f"signal{d}"] for d in (64, 1024))
            u = [signed_root(dots[i]-a[i], (dots[i]-a[i])**2, (norm[i]-v[i])*(q-e))
                 for i in ROWS]
            profile(u, k, row)
            groups[n, mode].append((row, good))
    assert not table
    check_summary(groups)
    first_suffix(groups[1, "suffix"])
    print("480 comparisons, 967680 pair screens, 7200 target decisions")


if __name__ == "__main__":
    main()
