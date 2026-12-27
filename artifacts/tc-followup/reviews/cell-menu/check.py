"""Audit the archived cell reader, its witnesses and both omission bounds."""
import csv
import gzip
import json
import sys
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

X = Path(__file__).resolve().parents[2]
M = X / "cell-menu"
C = X / "calibration"
O = X.parent / "tc-overnight" / "shared"
sys.path.insert(0, str(M))
import menu

BITS = range(2)
ACT = [tuple((mask >> j) & 1 for j in range(4)) for mask in range(16)]
ALL = set(product(range(8), BITS, BITS))


class Probe:
    """Record each lookup of a single scalar in the table."""
    def __init__(self, log, j, w, pair):
        self.log, self.j, self.w, self.pair = log, j, w, pair

    def __getitem__(self, x):
        key = self.j, self.w, x
        assert key in ALL and key not in self.log
        self.log[key] = self.pair[x]
        return self.log[key]


def read(row):
    log = {}
    options, known = menu.read([[Probe(log, j, w, pair) for w, pair in enumerate(block)]
                                 for j, block in enumerate(row)])
    assert log == known
    # Justify the ordered purchases from past observations alone.
    events = iter(log.items())
    paid = {}

    def take(key):
        actual, value = next(events)
        assert actual == key
        paid[key] = value
        return value

    common = set(BITS)
    for start in (0, 4):
        values = [[], []]
        while True:
            sums = list(map(sum, values))
            done = {w for w in BITS if len(values[w]) == 4 and sums[w] == min(sums)}
            if done:
                common &= done
                break
            w = sums.index(min(sums))
            values[w].append(take((start+len(values[w]), w, 0)))

    keep = []
    if common:
        w = min(common)
        for start in (0, 4):
            for j in range(start, start+4):
                take((j, w, 1))
            while True:
                # Explicitly try all 16 activations. Every unpaid rival is zero.
                gaps = [sum(paid.get((start+j, 1-w, x), 0)-paid[start+j, w, x]
                            for j, x in enumerate(bits)) for bits in ACT]
                if min(gaps) >= 0:
                    keep.append(w)
                    break
                missing = {(start+j, 1-w, x) for bits, gap in zip(ACT, gaps)
                           if gap == min(gaps) for j, x in enumerate(bits)} - paid.keys()
                if not missing:
                    break
                take(min(missing))
            if len(keep) < 1+start//4:
                break
    if len(keep) < 2:
        assert options == [0, 1] and log.keys() == ALL
    else:
        assert options == keep[:1] and paid == log
    return options, log


def prices(options, ledger):
    """Update eight block totals as the free weights follow a Gray code."""
    free = [i for i, o in enumerate(options) if len(o) == 2]
    n = 1 << len(free)
    assert n <= 1_000_000
    base = sum(o[0] << i for i, o in enumerate(options))
    totals = [[sum(c[j, o[0], x] for c, o in zip(ledger, options)) for x in BITS]
              for j in range(8)]
    candidates = []
    for k in range(n):
        if k:
            i = free[(k & -k).bit_length()-1]
            base ^= 1 << i
            w = (base >> i) & 1
            for j, x in product(range(8), BITS):
                totals[j][x] += ledger[i][j, w, x] - ledger[i][j, 1-w, x]
        tag = base
        costs = []
        for start in (0, 4):
            loss, bits = min((sum(totals[start+j][x] for j, x in enumerate(a)), b)
                             for b, a in enumerate(ACT))
            costs.append(loss)
            tag |= bits << (len(options)+start)
        candidates.append((*costs, tag))
    # Order by first loss, keeping strict improvements in the second loss.
    knots = []
    for first, second, tag in sorted(candidates):
        if not knots or second < knots[-1][0]:
            knots.append([second, first, tag])
    previous = None
    for second, first, tag in reversed(knots):
        assert 0 <= tag < 1 << (len(ledger)+8)
        for start, expected in [(0, first), (4, second)]:
            assert sum(c[j, (tag >> i) & 1, (tag >> (len(ledger)+j)) & 1]
                       for i, c in enumerate(ledger) for j in range(start, start+4)) == expected
        for offset in (-1, 0, 1):
            value = min((a for a, b, _ in candidates if 2*b <= 2*second+offset), default=None)
            assert value == (previous if offset < 0 else first)
        previous = first
    return n, knots[::-1]


def profiles(blocks, w):
    return [sum(blocks[j][w][x] for j, x in enumerate(bits)) for bits in ACT]


def retained(blocks, w, original, required):
    """Omit subsets of one weight's eight cells, tracking remaining costs."""
    states = [(0, original)]
    for j, x in product(range(4), BITS):
        drop = blocks[j][w][x]
        next_states = []
        for count, costs in states:
            trial = [v-drop if a[j] == x else v for a, v in zip(ACT, costs)]
            if all(u >= v for u, v in zip(trial, required)):
                next_states.append((count+1, trial))
        states.extend(next_states)
    return states


def aggregate(slack, groups):
    """Maximize remaining capacity at each attainable omission count."""
    def dot(q, d):
        return sum(a*b for a, b in zip(q, d))

    directions = [[int(i == j) for j in range(16)] for i in range(16)]
    directions.extend([[1]*16, [(256*max(slack))//d if d else 0 for d in slack]])
    trials = 0
    limits = []
    for q in directions:
        room = {0: dot(q, slack)}
        for baseline, options in groups:
            charges = {baseline: 0}
            for v, count in options.items():
                if count > baseline:
                    cost = dot(q, v)
                    charges[count] = min(charges.get(count, cost), cost)
            trials += len(room)*(len(charges)-1)
            assert trials <= 1_000_000
            new = {}
            for n, r in room.items():
                for k, c in charges.items():
                    if r >= c:
                        new[n+k] = max(new.get(n+k, 0), r-c)
            room = new
        limits.append(max(room))
    return min(limits), trials


def lower(rows, start, expected):
    blocks = [r[start:start+4] for r in rows]
    costs = [[profiles(b, w) for w in BITS] for b in blocks]
    minimum = [list(map(min, a, b)) for a, b in costs]
    total = list(map(sum, zip(*minimum)))
    assert min(total) == expected
    slack = [p-expected for p in total]
    mandatory = single = 16*len(rows)
    nodes = free = 0
    groups = []
    for b, costs_i, m in zip(blocks, costs, minimum):
        # With every other tile fully observed, this tile must meet the remainder.
        required = [expected-(z-v) for z, v in zip(total, m)]
        left, right = [retained(b, w, costs_i[w], required) for w in BITS]
        nodes += len(left)*len(right)
        assert nodes <= 1_000_000
        mandatory -= sum(n == 1 for n, _ in left+right)
        options = {}
        for (k, u), (h, v) in product(left, right):
            drop = tuple(a-min(x, y) for a, x, y in zip(m, u, v))
            options[drop] = max(options.get(drop, 0), k+h)
        baseline = options[(0,)*16]
        best = max(options.values())
        single -= best
        if best == baseline:
            free += baseline
        else:
            groups.append((baseline, options))
    extra, trials = aggregate(slack, groups)
    bound = 16*len(rows)-free-extra
    assert mandatory <= single <= bound
    return Counter(mandatory=mandatory, single=single, lower=bound, nodes=nodes, trials=trials)


def boundary():
    # Only the first block of each task has nonzero entries.
    def two_tiles(unseen):
        rows = [[[[0, 0], [0, 0]] for _ in range(8)] for _ in BITS]
        rows[0][0], rows[1][0] = [[4, 6], [0, 1]], [[2, unseen], [0, 0]]
        rows[0][4], rows[1][4] = [[0, 0], [1, 1]], [[0, 0], [4, 4]]
        return rows

    def all_pairs(rows):
        pairs = set()
        for u, v, x, y in product(BITS, repeat=4):
            pairs.add(tuple(rows[0][j][u][a]+rows[1][j][v][a] for j, a in [(0, x), (4, y)]))
        return sorted(p for p in pairs if not any(
            q != p and q[0] <= p[0] and q[1] <= p[1] for q in pairs))

    actual, filled = two_tiles(2), two_tiles(0)
    for start in (0, 4):
        for a, b in zip(actual, filled):
            def best(row):
                return list(map(min, *(profiles(row[start:start+4], w) for w in BITS)))
            assert best(a) == best(b)
    assert all_pairs(actual) == [(0, 5), (2, 1), (6, 0)]
    assert all_pairs(filled) == [(0, 5), (1, 1), (6, 0)]
    print("zero deficits, budget 1, first price", all_pairs(actual)[1][0], "to", all_pairs(filled)[1][0])

    # The same paid trace can hide different prices for the discarded mask.
    cheap, dear = [[[[0, 0], [v, v]] for _ in range(8)] for v in (1, 2)]
    options, log = read(cheap)
    assert (options, log) == read(dear) and options == [0] and len(log) == 16
    assert [profiles(row[:4], 1)[0] for row in (cheap, dear)] == [4, 8]
    print("same 16 replies, discarded first loss 4 or 8")


def census():
    with (M / "prices.csv").open() as f:
        table = list(csv.DictReader(f))
    assert len(table) == 168
    source_files = [C / s for s in ("calibrate.py", "centers.py", "block_search.py")]
    source_files += [O / "dyadic.py", O / "capture_shared.py"]
    shapes = [(896, 896), (128, 896), (128, 896), (896, 896), (4864, 896), (4864, 896), (896, 4864)]
    names = ["q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj"]
    order = [0, 12]+[j for j in range(24) if j not in (0, 12)]
    records = []
    for i, saved in enumerate(table):
        layer, name = order[i//7], names[i % 7]
        if i % 7 == 0:
            data = (C / "clipping" / f"layer-{layer:02}.json.gz").read_bytes()
            bank = json.loads(gzip.decompress(data))
            assert bank["number"] == layer and set(bank["rows"]) == set(names)
            for p in source_files:
                assert bank["code"][p.name] == sha256(p.read_bytes()).hexdigest()
        item = bank["rows"][name]
        rows = item["blocks"]
        m, k = shapes[i % 7]
        assert item["shape"] == [m, k] and len(rows)*64 == m
        for key, bits in [("w", 4), ("x", 8)]:
            assert [d["gram_bits"] for d in item["check"][key]["counts"]] == [bits*k+16]*2
        assert all(len(r) == 8 and all(len(b) == 2 and all(len(p) == 2 and
                   all(type(v) is int and v > 0 for v in p) for p in b) for b in r) for r in rows)
        allowed, paid = zip(*(read(row) for row in rows))
        work, knots = prices(allowed, paid)
        assert menu.solve(allowed, paid) == (work, knots)
        if i == 0:
            assert len(paid[3]) == 32 and len(allowed[3]) == 1
            print("map 000 tile 3 reads", len(paid[3]), "keeps", allowed[3])
        curve = json.loads(gzip.decompress((C / "curves" / f"solve-{i:03}.json.gz").read_bytes()))
        src = curve["inputs"]
        assert src["pos"] == i == item["pos"] and src["name"] == name
        assert src["source"] == sha256(data).hexdigest()
        wire = json.dumps(rows, separators=(",", ":")).encode()
        assert src["table"] == sha256(wire).hexdigest() == item["check"]["table"]
        assert src["code"]["block_search.py"] == bank["code"]["block_search.py"]
        assert curve["outcome"] == "ok" and curve["curve"]["new"] == knots
        r = Counter(i=i, layer=layer, k=k, knots=len(knots), work=work,
                    full=32*len(rows), paid=sum(map(len, paid)), tiles=len(rows),
                    fallback=sum(len(o) == 2 for o in allowed),
                    complete=sum(len(p) == 32 for p in paid), bits=m*(4*k+16)+64*(8*k+16))
        for start, optimum in [(0, knots[-1][1]), (4, knots[0][0])]:
            part = lower(rows, start, optimum)
            assert part["lower"] <= sum(start <= j < start+4 for p in paid for j, _, _ in p)
            r.update(part)
        assert all(v == (name if key == "name" else str(r[key])) for key, v in saved.items())
        records.append(r)
    for group in [records[:14], records[14:], records]:
        fields = ("mandatory", "single", "lower", "paid", "full")
        print(len(group), "maps, cells", *(sum(r[f] for r in group) for f in fields))
        print("terms", *(sum(512*r["k"]*r[f] for r in group) for f in fields))
        print("savings, at bound, strengthened, full bound",
              sum(r["paid"] < r["full"] for r in group), sum(r["paid"] == r["lower"] for r in group),
              sum(r["single"] < r["lower"] for r in group), sum(r["lower"] == r["full"] for r in group))
    for f in ("tiles", "complete", "fallback", "work", "knots", "nodes", "trials", "bits"):
        print(f, "sum and max", sum(r[f] for r in records), max(r[f] for r in records))
    assert sum(r["complete"] for r in records) == 2524
    print("budget checks", 3*sum(r["knots"] for r in records))
    print("full reads above bound", [r["i"] for r in records if r["full"] == r["paid"] > r["lower"]])


if __name__ == "__main__":
    assert __debug__
    boundary()
    census()
