"""Independent checks on archived integers. No matrix or model operations."""
import csv
import gzip
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

X = Path(__file__).resolve().parents[2]
D = X / "cell-access"
C = X / "calibration"
O = X.parent / "tc-overnight"
sys.path.insert(0, str(D))
import fixed

BITS = (0, 1)


def efficient(points):
    """Pairwise dominance. Prefer the lower mask at equal loss pairs."""
    return sorted(p for p in points if not any(
        q < p and q[0] <= p[0] and q[1] <= p[1] for q in points))


def tile(a, h):
    return [[(a[2*h*t+h*w+j],) for w in BITS] for t in BITS for j in range(h)]


@cache
def answers(a, h):
    """All attainable price changes for eight cells. Ignore mask identity."""
    points = set()
    for bits in product(BITS, repeat=2//h):
        points.add(tuple(sum(a[4*h*i+2*h*t+h*w+j] for i, w in enumerate(bits)
                             for j in range(h)) for t in (1, 0)))
    return efficient(points)


def certificates():
    masks = sorted(range(256), key=int.bit_count)
    for h in (1, 2):
        counts = Counter()
        for a in product(BITS, repeat=8):
            wanted = answers(a, h)
            # Even the largest attainable total on this binary input is just two.
            for mask in masks:
                if all(answers(tuple(v if mask >> i & 1 else u for i, v in enumerate(a)), h)
                       == wanted for u in (0, 9)):
                    break
            else:
                raise AssertionError
            rows = [tile(a[i:i+4*h], h) for i in range(0, 8, 4*h)]
            assert mask.bit_count() == sum(fixed.price(r)[0] for r in rows)
            steps = [fixed.step(r) for r in rows]
            assert sum(n for _, n in steps) >= mask.bit_count()
            got = {tuple(sum(x[t] for x, _ in opts) for t in (1, 0))
                   for opts in product(*(choices for choices, _ in steps))}
            assert efficient(got) == wanted
            counts[mask.bit_count()] += 1
        print("binary tile count", 2//h, "block count", h, sorted(counts.items()))


def shuffled(a):
    orders = tuple(permutations(range(4)))
    counts = []
    for left, right in product(orders, repeat=2):
        seen = set()

        def buy(t, w, j):
            i = 8*t+4*w+j
            assert i not in seen
            seen.add(i)
            return a[i]

        fixed.sweep(4, buy, {(t, w): (left, right)[t] for t in BITS for w in BITS})
        counts.append(len(seen))
    return max(counts), Fraction(sum(counts), len(counts))


def controls():
    ratios = []
    for r in range(1, 5):
        a = ((r,)*4 + (4,)*r + (1,)*(4-r))*2
        p = fixed.price(tile(a, 4))[0]
        top, mean = shuffled(a)
        assert p == 2*(4+r) and top == 16 and mean == 8+Fraction(10*r, r+1)
        ratios.append((Fraction(top, p), mean/p))
    print("marked maxima", *(max(x) for x in zip(*ratios)))
    a = (0, 0, 0, 1, 0, 0, 0, 0)*2
    row = tile(a, 4)
    assert fixed.price(row)[0] == 8 and fixed.step(row) == ([((0, 0), 1)], 16)
    assert shuffled(a) == (16, 13)
    assert fixed.price(tile((1,)*16, 4))[0] == 16
    assert fixed.step(tile((1, 1, 1, 1, 2, 1, 1, 1), 2)) == ([((2, 2), 1)], 7)
    print("zero example minimum 8 fixed 16 mean 13")
    # One switch shared by two tiles can break the endpoint decomposition.
    costs = [(0, 2), (2, 0)]
    assert sum(map(min, costs)) == 0 and min(map(sum, zip(*costs))) == 2


class Guard:
    def __init__(self, row, key, ledger):
        self.row, self.key, self.ledger = row, key, ledger

    def __getitem__(self, activation):
        assert activation == 0 and self.key not in self.ledger
        self.ledger.add(self.key)
        j, w = self.key
        return self.row[j][w][activation]


def check_tile(row, old, unit, totals):
    """Compare every new sum with an older row archive and every paid index with a prefix."""
    assert len(row) == 8 and len(old) == 64
    seen = set()
    guarded = [[Guard(row, (j, w), seen) for w in BITS] for j in range(8)]
    opts, count = fixed.step(guarded)
    costs = [[unit*sum(v[w][t] for v in old) for t in BITS] for w in BITS]
    needed = set()
    wins = []
    covers = []
    for t in BITS:
        jj = range(4*t, 4*t+4)
        assert costs[0][t] != costs[1][t]
        win = int(costs[0][t] > costs[1][t])
        wins.append(win)
        for w in BITS:
            values = [row[j][w][0] for j in jj]
            assert all(type(v) is int and v > 0 for v in values)
            assert sum(values) == costs[w][t]
            target = costs[win][t]
            depth = next(n for n in range(1, 5) if sum(values[:n]) >= target)
            needed.update((j, w) for j in jj[:depth])
            if w != win:
                covers.append(next(n for n in range(1, 5)
                                   if any(sum(s) >= target for s in combinations(values, n))))
    trade = wins[0] != wins[1]
    keep = BITS if trade else (wins[0],)
    if trade:
        needed = set(product(range(8), BITS))
    else:
        totals.update(f"r{n}" for n in covers)
    assert needed == seen and len(seen) == count
    assert opts == [(tuple(costs[w]), w) for w in keep]
    totals.update(full=16, trade=int(trade), minimum=16 if trade else 8+sum(covers), paid=count)
    return [(costs[w][1], costs[w][0], w) for w in keep]


def census():
    archive = {s[66:]: s[:64] for s in (O / "SHA256SUMS").read_text().splitlines()
               if "  shared/tables/projection-" in s}
    with (D / "fixed.csv").open() as f:
        saved = list(csv.DictReader(f))
    assert len(saved) == len(archive) == 168
    records = []
    layers = [0, 12] + [n for n in range(24) if n not in (0, 12)]
    for i in range(168):
        number = layers[i//7]
        if i % 7 == 0:
            wire = (C / "clipping" / f"layer-{number:02}.json.gz").read_bytes()
            layer = json.loads(gzip.decompress(wire))
            assert layer["number"] == number and len(layer["rows"]) == 7
            for path in (C / "centers.py", C / "calibrate.py", O / "shared/dyadic.py"):
                assert layer["code"][path.name] == sha256(path.read_bytes()).hexdigest()
        path = f"shared/tables/projection-{i:03}.json.gz"
        data = (O / path).read_bytes()
        assert sha256(data).hexdigest() == archive[path]
        old = json.loads(gzip.decompress(data))
        for filename in ("dyadic.py", "measure_shared.py"):
            assert old["run"]["source"][filename] == sha256((O / "shared" / filename).read_bytes()).hexdigest()
        prior = old["costs"]
        name = old["name"]
        new = layer["rows"][name]
        curve = json.loads(gzip.decompress((C / "curves" / f"solve-{i:03}.json.gz").read_bytes()))
        src = curve["inputs"]
        assert src["source"] == sha256(wire).hexdigest() and src["name"] == name
        assert src["pos"] == old["pos"] == new["pos"] == i and old["layer"] == number
        assert prior["x_sha256"] == new["check"]["x"]["hashes"][0]
        rows = new["blocks"]
        assert sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest() == src["table"]
        m, k = new["shape"]
        assert prior["sizes"] == [m, k, 32, 32] and len(rows)*64 == len(prior["rows"]) == m
        assert old["w_bits"] == m*(4*k+16) and old["x_bits"] == 64*(8*k+16)
        unit = prior["gcd"] << (532+prior["unit"])
        totals = Counter()
        points = [(0, 0, 0)]
        work, width = 0, 1
        for j, row in enumerate(rows):
            choices = check_tile(row, prior["rows"][64*j:64*(j+1)], unit, totals)
            assert len(points)*len(choices) <= 1024
            work += width*len(choices)
            # Keep all choices on conflicts, including every dominated prefix.
            points = [(b+y, a+x, mask+(w << j)) for b, a, mask in points for y, x, w in choices]
            if len(choices) == 2:
                width = len(efficient(points))
        knots = [(b*unit, a*unit, int(w, 16)) for b, a, w in old["results"]["tiled"]["deterministic"]]
        assert efficient(points) == knots == list(map(tuple, curve["curve"]["old"]))
        totals.update(i=i, layer=number, k=k, knots=len(knots), work=work)
        assert all(value == (name if key == "name" else str(totals[key]))
                   for key, value in saved[i].items())
        records.append(totals)
    fields = ("minimum", "paid", "full")
    for cases in (records[:14], records[14:], records):
        print(len(cases), "maps", *(sum(r[f] for r in cases) for f in fields),
              "saved", sum(r["paid"] < r["full"] for r in cases),
              "at minimum", sum(r["paid"] == r["minimum"] for r in cases))
    print("terms", *(sum(512*r["k"]*r[f] for r in records) for f in fields))
    print("trades masks knots", sum(r["trade"] for r in records),
          sum(2**r["trade"] for r in records), sum(r["knots"] for r in records))
    print("extensions total and max", sum(r["work"] for r in records), max(r["work"] for r in records))
    print("full necessary", sum(r["minimum"] == r["full"] for r in records),
          "avoidable full reads", [r["i"] for r in records if r["minimum"] < r["paid"] == r["full"]])


if __name__ == "__main__":
    assert __debug__
    certificates()
    controls()
    census()
