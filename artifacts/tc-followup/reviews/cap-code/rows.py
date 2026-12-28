"""Reconstruct the suffix comparisons from the packed dyadic entries."""
from collections import Counter, defaultdict
from itertools import combinations
import gzip
import json
import runpy
import sys

from bounds import SOURCE, X, grid, radical, sign


SCALE = 1 << 192
REQUESTS = [s for n in range(1, 5) for s in combinations(range(64, 68), n)]
NEW = [(c*c, 0, 0, d*d) for c, _, d in grid(8)]
# cos^2(j*pi/16) in the form (p + r sqrt(2 + k sqrt(2))) / d
OLD = ([(1, 0, 0, 1)] + [(2, 1, k, 4) for k in (1, 0, -1)] +
       [(1, 0, 0, 2)] + [(2, -1, k, 4) for k in (-1, 0, 1)] + [(0, 0, 0, 1)])


def poly(z, c, b, a=0):
    """Sign of c + b*w + a*w^2 at w = cos^2(z)."""
    p, r, k, d = z
    e = c*d*d + b*d*p + a*(p*p+2*r*r)
    f = a*r*r*k
    g = r*(b*d+2*a*p)
    s = radical(e, f, 2)
    if s*g >= 0:
        return s or sign(g)
    return s*radical(e*e+2*f*f-2*g*g, 2*e*f-k*g*g, 2)


def word(cuts, d, total):
    return next(j for j, z in enumerate(cuts[1:]) if poly(z, -d, total) < 0)


def endpoint(z, a, u, v, q, upper):
    """Compare signed sqrt(u*w) +/- sqrt(v*(1-w)) with sqrt(q)."""
    if not upper and a <= 0:
        return -1
    disc = poly(z, (v-q)**2, -2*((u+v)*v + (u-v)*q), (u+v)**2)
    if upper and a >= 0:
        return 1 if poly(z, v-q, u-v) > 0 else -disc
    if upper:
        return -1 if poly(z, v-q, -u-v) < 0 else disc
    return -1 if poly(z, -v-q, u+v) < 0 else disc


def decide(cuts, j, a, d, hidden, power):
    x, y = cuts[j:j+2]
    u, v, q = 16*a*a, 16*d*hidden, d*power
    # With a>0 the lower score decreases strictly and y is excluded.
    if endpoint(y, a, u, v, q, False) >= 0:
        return True
    if any(endpoint(z, a, u, v, q, True) > 0 for z in (x, y)):
        return None
    if a > 0 and u+v > q and poly(x, -u, u+v) >= 0 >= poly(y, -u, u+v):
        return None
    return False


def controls(census, table):
    c, _, w = grid(8)[1]
    assert word(NEW, c*c, w*w) == census["encode"](c*c, w*w, table) == 1
    args = (w*SCALE, SCALE, 0, 16*c*c*SCALE)
    assert decide(NEW, 0, *args) is True and decide(NEW, 1, *args) is False
    try:
        census["answer"](*args, 0, table)
    except AssertionError:
        pass
    else:
        raise AssertionError("expected the documented census stop at exact contact")
    assert all(endpoint(z, 10, 1600, 64, 1648, True) < 0 for z in NEW[:2])
    args = tuple(n*SCALE for n in (10, 1, 4, 1648))
    assert decide(NEW, 0, *args) is None and census["answer"](*args, 0, table) is None
    print("Right ownership, unattained tie, census stop and interior peak passed")


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def extract(values):
    assert len(values) == 68*69//2
    def entry(i, j):
        r, s = sorted((i, j))
        index = len(values) - (68-r)*(69-r)//2 + s-r
        n, d = values[index].as_integer_ratio()
        assert SCALE % d == 0
        return n*(SCALE//d)
    return [[entry(i, j) for j in (i, 64, 65, 66, 67)] for i in range(68)]


def raw_panels():
    manifest = (SOURCE / "inputs.sha256").read_text().splitlines()
    files = [X.parents[1] / row.split()[1] for row in manifest]
    for family in ("grams", "transfer", "fresh"):
        for path in files:
            if path.parent != X / "selection" / family:
                continue
            task = path.name.removesuffix(".json.gz").removesuffix("-reference-reference")
            raw = read(path)
            if family == "grams":
                group = "primary"
                assert task == raw["key"] + "-" + raw["loss"]
            else:
                group = "extra" if task.endswith("0") else "paired"
                assert task == raw["model"] + "-" + raw["key"]
            assert raw["ids"] == list(range(68))
            blocks = dict(zip(raw["groups"], map(extract, raw["grams"]), strict=True))
            layers = 12 if task.startswith("160-") else 6
            assert len(blocks) == 3+2*layers
            def total(names):
                parts = [blocks[name] for name in names]
                return [[sum(col) for col in zip(*rows)] for rows in zip(*parts)]
            depths = [blocks["head"]]
            for j in range(1, layers):
                names = [k+str(n) for n in range(layers-j, layers) for k in ("attn", "mlp")]
                depths.append(total(["head", "final"] + names))
            yield (group, task), depths, total(blocks)


def masks(parts, full, subset, census, table):
    def dot(block, i):
        return sum(block[i][j-63] for j in subset)
    def norm(block):
        return sum(dot(block, j) for j in subset)
    q = norm(full)
    depth = next(j for j, p in enumerate(parts) if 10*norm(p) >= 9*q)
    g = parts[depth]
    v = q - norm(g)
    assert 0 < 10*v <= q
    prior = now = truth = free = 0
    for i in range(64):
        d, D = g[i][0], full[i][0]
        a, A = dot(g, i), dot(full, i)
        assert 0 < d < D and a*a <= d*(q-v) and (A-a)**2 <= (D-d)*v
        ref = A > 0 and 16*A*A > q*D
        truth |= int(ref) << i
        free |= int(16*(max(0, a)**2 + d*v) > d*q) << i
        old = decide(OLD, word(OLD, d, D), a, d, v, q)
        j = word(NEW, d, D)
        new = decide(NEW, j, a, d, v, q)
        assert j == census["encode"](d, D, table)
        assert new is census["answer"](a, d, v, q, j, table)
        assert old in (None, ref) and new in (None, ref)
        prior |= (old is None) << i
        now |= (new is None) << i
    assert not (prior | now) & ~free
    return depth, truth, free, prior, now


def suffix(banks):
    sys.path.insert(0, str(SOURCE))
    census = runpy.run_path(str(SOURCE / "test.py"))
    table = census["table"](8)
    controls(census, table)
    saved = {(p["group"], p["task"]): p for p in banks if p["name"] == "suffix"}
    assert len(saved) == 104
    report = defaultdict(Counter)
    for key, parts, full in raw_panels():
        panel = saved.pop(key)
        layers = len(parts)
        assert layers == panel["layers"]
        for subset, row in zip(REQUESTS, panel["rows"], strict=True):
            d, truth, free, prior, now = masks(parts, full, subset, census, table)
            assert (d, truth, free, prior) == (row["d"], row["truth"][0],
                                              row["amb"][0][0], row["amb"][3][0])
            n, p = now.bit_count(), prior.bit_count()
            for view, keep in (("all", True), ("first", subset == (64,)), ("mean", len(subset) == 4)):
                if keep:
                    for name in (key[0], "total"):
                        report[name, view].update(
                            call=1, positive=truth.bit_count(), prior=p, now=n,
                            released=(truth & ~now).bit_count(), gained=(prior & ~now).bit_count(),
                            lost=(now & ~prior).bit_count(), prior_blocks=64*d+p*layers,
                            now_blocks=64*d+n*layers, resume=(64-n)*d+n*layers,
                            direct=64*layers, better=p>n, worse=p<n)
    assert not saved
    lines = (SOURCE / "counts.txt").read_text().splitlines()
    cols = lines[0].split()[2:]
    assert len(lines) == 1 + len(report) == 13
    for line in lines[1:]:
        name, view, *values = line.split()
        assert report[name, view] == dict(zip(cols, map(int, values), strict=True))
    for view in ("first", "mean", "all"):
        r = report["total", view]
        rows = 64*r["call"]
        print(view, rows, "rows, uniform and new purchases", r["prior"], r["now"],
              "early yes and no", r["released"], rows-r["released"]-r["now"])
    first, all_rows = report["total", "first"], report["total", "all"]
    print("Cold full rows, restart, continuation",
          64*first["call"] + all_rows["now"] - first["now"],
          *(first["direct"] + all_rows[k] - first[k] for k in ("now_blocks", "resume")))


def deferred_keys(banks):
    paid = Counter()
    projection = 0
    for panel in banks:
        if (panel["group"], panel["name"]) != ("paired", "all"):
            continue
        for i in range(64):
            known = False
            for row in panel["rows"]:
                assert panel["layers"] == row["d"]
                projection += row["d"]
                if (row["amb"][3 if known else 0][0] >> i) & 1:
                    paid[row["d"]] += 1
                    known = True
    full = sum(k*v for k, v in paid.items())
    result = projection + full
    detail = (X / "cutoff/counts.txt").read_text().split("paired all 32 panels")[1]
    record = next(s for s in detail.splitlines() if s.startswith("15 3 lazy "))
    assert int(record.split("|")[1].split()[4]) == sum(paid.values())
    assert list(map(int, record.split("|")[2].split()[1:4])) == [projection, full, result]
    warm = next(s for s in detail.splitlines() if s.startswith("15 3 warm "))
    old = int(warm.split("|")[2].split()[3])
    before = (X / "cutoff-first/README.md").read_text()
    after = (X / "cutoff/README.md").read_text()
    row = next(s for s in before.splitlines() if s.startswith("| Paired key lines |"))
    assert row.endswith(f"| {old:,} |") and result != old
    assert before.replace(row, row.replace(f"{old:,}", f"{result:,}")) == after
    print("Deferred paired key lines, paid at 6 and 12 blocks", paid[6], paid[12],
          "projected, full, restart", projection, full, result)


if __name__ == "__main__":
    assert __debug__
    data = read(X / "cutoff/masks.json.gz")
    assert data["widths"][:4] == [0, 1, 2, 3] and data["thresholds"][0] == 1
    assert list(map(tuple, data["subsets"])) == REQUESTS
    suffix(data["banks"])
    deferred_keys(data["banks"])
