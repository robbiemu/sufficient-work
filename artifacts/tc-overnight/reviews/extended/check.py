"""Independent integer replay for the saved simplex decisions, from project root."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, isfinite, lcm, prod, sqrt
from pathlib import Path
from random import Random
import json

BASE = Path("artifacts/tc-overnight")
MODES = ("head", "full")
RADII = {"center": 0, "quarter": 1, "all": 4}
SIZES = tuple(range(32, 65, 4))
EDGES = tuple(combinations(range(4), 2))


def digest(name):
    return sha256((BASE / name).read_bytes()).hexdigest()


def load(name):
    return json.loads((BASE / name).read_bytes())


def threshold(m):
    pairs = comb(m, 2)
    rates = [Q(48, 496)]
    if m >= 56:
        rates.append(Q(183, 1540))
    return max(int(max(rates) * pairs), 504 - (2016 - pairs))


def det(matrix):
    total = 0
    for p in permutations(range(len(matrix))):
        sign = (-1) ** sum(i > j for i, j in combinations(p, 2))
        total += sign * prod(row[k] for row, k in zip(matrix, p))
    return total


def gram_guard(rows):
    # All principal minors certify PSD. A KKT witness certifies the exact minimum.
    assert len(rows) == 4 and all(len(r) == 4 for r in rows)
    g = [[(Q(rows[i][j]) + Q(rows[j][i])) / 2 for j in range(4)] for i in range(4)]
    minors = {ids: det([[g[i][j] for j in ids] for i in ids])
              for k in range(1, 5) for ids in combinations(range(4), k)}
    assert min(minors.values()) >= 0
    for k in range(1, 5):
        for ids in combinations(range(4), k):
            a = [[g[i][j] for j in ids] for i in ids]
            rhs = minors[ids]
            if not rhs:
                continue
            x = [det([r[:j] + [1] + r[j+1:] for r in a]) for j in range(k)]
            if min(x) > 0 and all(sum(v * r[i] for v, i in zip(x, ids)) >= rhs for r in g):
                return rhs / sum(x)
    raise AssertionError("missing Gram minimum")


def prefix(panel, request, ids):
    tables = []
    for mode in MODES:
        rows = []
        for i in ids:
            s = panel[mode]["rows"][i][0]
            assert isfinite(s) and s > 0
            r = request["dots"][mode][i]
            assert len(r) == 5
            rows.append([Q(x / sqrt(s)) for x in r[1:]])
        den = lcm(*(v.denominator for row in rows for v in row))
        assert den.bit_count() == 1
        tables.append([tuple(int(x * den) for x in row) for row in rows])
    return tables


def dot(row, w):
    return sum(x*y for x, y in zip(row, w, strict=True))


def recount(tables, q, w, den, claimed):
    # Explicit pair comparisons. Rows have increasing original ID.
    assert len(w) == 4 and sum(w) == den > 0 and 16 * min(w) >= den * (4 - q)
    h, f = [[dot(row, w) for row in table] for table in tables]
    d = sum((h[i] >= h[j]) != (f[i] >= f[j]) for i, j in combinations(range(len(h)), 2))
    assert d == claimed


def vertices(q, den):
    unit = den / 16 if isinstance(den, Q) else den // 16
    assert 16 * unit == den
    return [tuple(unit * (4 - q + 4 * q * (i == j)) for i in range(4)) for j in range(4)]


def line(tables, start, end):
    # Encode a bit when the lower ID wins. At a tie force that bit to one.
    scale = lcm(*(x.denominator for x in (*start, *end)))
    a, b = ([int(scale * x) for x in w] for w in (start, end))
    masks = [0, 0]
    events = defaultdict(lambda: [0, 0, 0, 0])
    for endpoint in (Q(0), Q(1)):
        events[endpoint] = [0, 0, 0, 0]
    for k, rows in enumerate(tables):
        s = [dot(row, a) for row in rows]
        t = [dot(row, b) for row in rows]
        for p, (i, j) in enumerate(combinations(range(len(rows)), 2)):
            u, v = s[i] - s[j], t[i] - t[j]
            if u >= 0:
                masks[k] |= 1 << p
            if u != v and u * v <= 0:
                event = events[Q(u, u - v)]
                event[k] |= 1 << p
                if u > v:
                    event[k + 2] |= 1 << p
    roots = 0
    best = -1
    prev = Q(0)
    for x, (h, f, dh, df) in sorted(events.items()):
        roots += (h | f).bit_count()
        if x > prev:
            d = (masks[0] ^ masks[1]).bit_count()
            if d > best:
                best, arg = d, (prev + x) / 2
        masks[0] |= h
        masks[1] |= f
        d = (masks[0] ^ masks[1]).bit_count()
        if d > best:
            best, arg = d, x
        masks[0] &= ~dh
        masks[1] &= ~df
        prev = x
    return best, arg, roots


def between(a, b, t):
    assert 0 <= t <= 1
    return [x * (1 - t) + y * t for x, y in zip(a, b)]


def boundary(tables, ids, q, split, limit, row):
    start = [Q(v, split["den"]) for v in split["weight"]]
    assert row["was"] == limit == split["observed"]
    recount(tables, q, start, 1, limit)
    floor = Q(4 - q, 16)

    def targets():
        for j, end in enumerate(vertices(q, Q(1))):
            yield ["vertex", j], end
        for name, tab in zip(MODES, tables):
            values = [dot(r, start) for r in tab]
            order = sorted(range(len(tab)), key=lambda i: -values[i])
            for i, j in zip(order, order[1:]):
                if values[i] == values[j]:
                    continue
                delta = [x - y for x, y in zip(tab[i], tab[j])]
                v = [Q(sum(delta), 4) - x for x in delta]
                if min(v) == 0:
                    continue
                top = min((w - floor)/(-z) for w, z in zip(start, v) if z < 0)
                if top:
                    yield [name, ids[i], ids[j]], [x + top*y for x, y in zip(start, v)]

    roots = 0
    for count, (label, end) in enumerate(targets(), 1):
        assert min(end) >= floor and sum(end) == 1
        d, t, effort = line(tables, start, end)
        roots += effort
        if d > limit:
            w = list(map(Q, row["weight"]))
            assert label == row["direction"] and t == Q(row["t"]) and d == row["value"]
            assert w == between(start, end, t)
            recount(tables, q, w, 1, d)
            break
    else:
        assert "value" not in row and "weight" not in row
    assert (roots, count) == (row["roots"], row["segments"])
    print("boundary", row["subject"], row["key"], len(ids), "limit", limit,
          "segments", count, "roots", roots, "violation", row.get("value", "none found"))


def bitorders(tables, w):
    # Lower-ID wins in compact triangular order. Sort stably on increasing IDs.
    x, y, z, t = w
    out = []
    for rows in tables:
        scores = [a*x + b*y + c*z + d*t for a, b, c, d in rows]
        seen = board = 0
        for j in sorted(range(len(rows)), key=scores.__getitem__, reverse=True):
            board |= (seen & ((1 << j) - 1)) << comb(j, 2)
            seen |= 1 << j
        out.append(board)
    return out


def check_cells(tables, q, limit, row, rank):
    depth, cap = (44, 262143) if rank else (36, 2047)
    den = 16 << depth
    todo = [(vertices(q, den), 0)]
    cache = {}
    trace = bytearray()
    peak = pruned = 0
    high = -1
    while todo and len(trace) < cap:
        cell, level = todo.pop()
        peak = max(peak, level)
        for w in cell:
            if w not in cache:
                h, f = cache[w] = bitorders(tables, w)
                d = (h ^ f).bit_count()
                if d > high:
                    high, arg = d, w
                if not rank and d > limit:
                    break
        if high > limit:
            trace += b"x"
            reason = "violation"
            break
        # Count the pairs whose eight bits (two modes at four vertices) vary.
        a, b, c, d = (cache[w] for w in cell)
        union = a[0] | a[1] | b[0] | b[1] | c[0] | c[1] | d[0] | d[1]
        common = a[0] & a[1] & b[0] & b[1] & c[0] & c[1] & d[0] & d[1]
        upper = (union ^ common).bit_count()
        if upper <= limit:
            trace += b"."
            pruned = max(pruned, upper)
            continue
        if level == depth:
            trace += b"?"
            reason = "depth"
            break
        trace += b"+"

        def score(edge):
            i, j = edge
            u, v = cell[i], cell[j]
            n = sum((x ^ y).bit_count() for x, y in zip(cache[u], cache[v])) if rank else 0
            return n, sum((x - y)**2 for x, y in zip(u, v))

        i, j = max(EDGES, key=score)
        sums = tuple(x + y for x, y in zip(cell[i], cell[j]))
        assert all(x % 2 == 0 for x in sums)
        mid = tuple(x // 2 for x in sums)
        for vertex in (j, i):
            child = cell.copy()
            child[vertex] = mid
            todo.append((child, level + 1))
    else:
        reason = "cells" if todo else "pass"
    if row is None:  # Stored toy control suite supplies aggregate statuses only.
        assert rank and reason != "cells"
        recount(tables, q, arg, den, high)
        if reason == "pass":
            assert high <= pruned <= limit
        return reason
    assert row["observed"] == high and len(trace) == row["visits"]
    verdict = reason if reason in ("pass", "violation") else "unknown"
    if rank:
        assert len(trace) < cap
        assert row["result"] == reason and row["depth"] == peak
        assert row["evaluations"] == 4 + trace.count(b"+")
        assert row["trace_sha256"] == sha256(trace).hexdigest()
        assert row["upper_on_pruned"] == pruned and row["den"] == den
        assert list(arg) == row["weight"]
        recount(tables, q, arg, den, high)
    else:
        assert trace.decode() == row["tree"] and len(cache) == row["order_pairs"]
        assert row["status"] == verdict and row["limit"] == limit
        if verdict == "pass":
            assert row["upper"] == pruned
        elif verdict == "violation":
            assert list(arg) == row["weight"]
            recount(tables, q, arg, den, high)
        else:
            assert row["reason"] == reason
    return verdict


def grid_weights(q):
    # Three dividers in eleven slots give every composition of eight once.
    for i, j, k in combinations(range(11), 3):
        parts = (i, j-i-1, k-j-1, 10-k)
        yield [8*(4-q) + 4*q*t for t in parts]


def extend(tables, q, limit, row):
    center = (Q(1, 4),) * 4
    ends = vertices(q, Q(1))
    rays = [line(tables, center, w) for w in ends]
    j = max(range(4), key=lambda a: rays[a][0])
    high, x, _ = rays[j]
    assert sum(r[2] for r in rays) == row["roots"]
    assert high == row["ray_high"] and j == row["ray"] and Q(row["ray_t"]) == x*Q(q, 4)
    recount(tables, q, between(center, ends[j], x), 1, high)
    if high > limit:
        assert row["via"] == "ray" and "grid_w" not in row and "split" not in row
        return "violation"
    grid = []
    for w in grid_weights(q):
        h, f = bitorders(tables, w)
        grid.append(((h ^ f).bit_count(), w))
    d, w = max(grid)
    assert len(grid) == 165 and (d, w) == (row["grid_high"], row["grid_w"])
    recount(tables, q, w, 128, d)
    if d > limit:
        assert row["via"] == "grid" and "split" not in row
        return "violation"
    assert row["via"] == "split"
    return check_cells(tables, q, limit, row["split"], True)


def controls():
    # Only the deterministic synthetic inputs from test_extend_simplex.py.
    trap = [[a]*32 + [(0,)*4]*32 for a in [(-1,1,2,2), (-1,3,1,1)]]
    center = (Q(1,4),)*4
    assert all(line(trap, center, v)[0] == 0 for v in vertices(4, Q(1)))
    recount(trap, 4, (6,2,0,0), 8, 1024)
    assert check_cells(trap, 4, 504, None, True) == "violation"
    s = 2**76 - 1
    tie = [[(0,)*4, (a,s,s,s)] for a in (0,1)]
    recount(tie, 4, (2**48,0,0,0), 2**48, 1)
    assert check_cells(tie, 4, 0, None, True) == "violation"
    assert check_cells(tie, 1, 0, None, True) == "pass"
    rng = Random(160)
    results = Counter()
    for _ in range(50):
        tables = [[tuple(rng.randint(-20,20) for _ in range(4)) for i in range(8)] for m in MODES]
        q, limit = rng.choice((1,4)), rng.randint(11,26)
        reason = check_cells(tables, q, limit, None, True)
        results[reason] += 1
        if reason == "pass":
            for w in grid_weights(q):
                h, f = bitorders(tables, w)
                assert (h ^ f).bit_count() <= limit
    expected = (BASE / "t/test_extend_simplex.txt").read_text().splitlines()[-1]
    assert expected == "tiny tests " + str(sorted(results.items()))
    print("saved toy controls matched, including off-ray rejection and isolated tie", sorted(results.items()))


def extra_cost(changes):
    parts = [r["split"] for r in changes if r["via"] == "split"]
    return dict(extensions=len(changes), extra_rows=sum(r["m"] for r in changes),
                grid=165 * sum(r["via"] != "ray" for r in changes),
                roots=sum(r["roots"] for r in changes),
                calls=sum(r["evaluations"] for r in parts),
                visits=sum(r["visits"] for r in parts))


def summarize(tests, changes, results):
    for family in RADII:
        def status(idx, size):
            key = idx, family, size
            return changes.get(key, tests[key])["status"]

        validation = [status(i, 64) for i in range(26)]
        for policy, sizes in (("fixed", (32,)), ("optional", SIZES[:-1]), ("audit", (64,))):
            passed = {}
            reached = []
            for i in range(26):
                for m in sizes:
                    reached.append((i, family, m))
                    if status(i, m) == "pass":
                        if m < 64:
                            passed[i] = m
                        break
            full = sum(passed.get(i, 64) for i in range(26))
            valid = Counter(validation[i] for i in passed)
            summary = dict(abstain=None if policy == "audit" else 26 - len(passed),
                           assured=None if policy == "audit" else len(passed),
                           stops=dict(Counter(map(str, passed.values()))),
                           truth=dict(Counter(validation)),
                           tests=dict(Counter(status(i, m) for i, _, m in reached)),
                           coefficient_row_pairs=sum(m for _, _, m in reached),
                           visits=sum(tests[key]["visits"] for key in reached),
                           order_pairs=sum(tests[key]["order_pairs"] for key in reached),
                           full=full, head_only=1664-full, queries=104,
                           unknown=valid["unknown"], wrong=valid["violation"])
            if changes:
                summary["extra"] = extra_cost([changes[key] for key in reached if key in changes])
            assert summary == results[family][policy], (family, policy, summary)
            assert valid["pass"] == len(passed)
            print(family, policy, "issued", summary["assured"], "wrong", summary["wrong"],
                  "unverified", summary["unknown"], "full", full, "head", 1664-full,
                  "checks", len(reached), "stops", sorted(summary["stops"].items()))
            if policy == "optional" and changes:
                print("  original visits", summary["visits"], "order pairs", summary["order_pairs"],
                      "row pairs", summary["coefficient_row_pairs"], "plus", summary["extra"])
        print(family, "64-ID decisions", sorted(Counter(validation).items()))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    manifest = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    assert len(manifest) == len({row.split("  ")[1] for row in manifest}) == 80
    for line in manifest:
        h, path = line.split("  ")
        assert sha256(Path(path).read_bytes()).hexdigest() == h, path
    print("pinned inputs", len(manifest))
    pilot, ext, follow = [load(f"reports/{name}.json") for name in ("simplex","extended","boundary")]
    assert pilot["plan"] == digest("plans/simplex-pilot.md")
    assert pilot["caps"] == [2047,36] and pilot["denominator"] == 2**40
    assert ext["plan"] == digest("plans/simplex-extension.md")
    assert ext["input"] == digest("reports/simplex.json")
    assert ext["source"] == digest("t/rank_simplex.cpp")
    assert follow["plan"] == digest("plans/simplex-boundary.md")
    draws = load("plans/draws.json")
    assert draws["training_plan_sha256"] == digest("plans/training.md")
    perms = load("plans/query-draws.json")
    assert pilot["permutations"] == digest("plans/query-draws.json")
    assert perms["plan"] == digest("plans/query-paths.md") and perms["source"] == digest("t/draw_paths.py")
    assert set(draws["final"]) == set(perms["indices"]) and len(perms["indices"]) == 26
    assert [row["subject"] for row in pilot["tasks"]] == draws["final"]
    print("limits", [(m, threshold(m)) for m in SIZES])
    z = (BASE / "t/theory/optional_bound.txt").read_text().splitlines()
    sums = [tuple(map(int, row.split())) for row in z[:2]]
    assert [v[:3] for v in sums] == [(32,61,48), (56,195,183)]
    risk = sum(Q(mass, (r-h)*comb(64,b)) for b,r,h,mass in sums)
    assert risk < Q(1,20) and risk == Q(z[2].split()[0])
    print("conditional risk bound from stored hinge sums", risk)
    controls()

    changes = {(r["i"], r["key"], r["m"]): r for r in ext["changes"]}
    left = {(r["subject"], r["key"], r["m"]): r for r in follow["equality"]}
    assert len(changes) == len(ext["changes"]) == 68 and len(left) == len(follow["equality"]) == 4
    tests = {}
    bits = 0
    for i, task in enumerate(pilot["tasks"]):
        p, r = f"t/panels/final-{i:02d}.json", f"t/four/four-{i:02d}.json"
        panel, req = load(p), load(r)
        assert i == panel["idx"] == req["idx"] and panel["stage"] == "final"
        name = task["subject"]
        assert name == panel["subject"] == req["subject"]
        assert task["canonical"] == req["canonical"] == digest(p) and task["request"] == digest(r)
        perm = perms["indices"][name]
        assert sorted(perm) == list(range(64))
        assert set(task["tests"]) == set(RADII)
        for family in RADII:
            assert tuple(t["m"] for t in task["tests"][family]) == SIZES
        lower = [gram_guard(req["query_grams"][mode]["four"]) for mode in MODES]
        assert min(lower) > 0 and list(map(str, lower)) == task["lower"]
        for k, m in enumerate(SIZES):
            ids = sorted(perm[:m])
            tables = prefix(panel, req, ids)
            bits = max(bits, max(v.bit_length() for tab in tables for row in tab for v in row))
            assert bits <= 76
            if m == 64:
                for mode, tab in zip(MODES, tables):
                    order = sorted(ids, key=lambda j: -sum(tab[j]))
                    assert order == req["choices"]["order"]["four_" + mode]
            limit = threshold(m)
            for family, q in RADII.items():
                key = i, family, m
                t = tests[key] = task["tests"][family][k]
                original = check_cells(tables, q, limit, t, False)
                assert (original == "unknown") == (key in changes)
                if key not in changes:
                    continue
                c = changes[key]
                final = extend(tables, q, limit, c)
                assert final == c["status"]
                if final == "unknown":
                    assert c["split"]["result"] == "depth"
                    boundary(tables, ids, q, c["split"], limit, left.pop((name, family, m)))
    assert not left and len(tests) == 702
    for field in ("visits", "order_pairs"):
        assert sum(t[field] for t in tests.values()) == pilot[field]
    print("26 subjects, 52 positive simplex minima and matching center orders, maximum integer coefficient bits", bits)
    print("initial", len(tests), "tests", pilot["visits"], "visits", pilot["order_pairs"], "order pairs")
    print("initial unknowns", sorted(Counter(t["reason"] for t in tests.values() if "reason" in t).items()))
    print("extensions", sorted(Counter((r["via"],r["status"]) for r in changes.values()).items()))
    print("entire extension bank", extra_cost(list(changes.values())))
    print("initial policy")
    summarize(tests, {}, pilot["results"])
    print("extended policy")
    summarize(tests, changes, ext["results"])
    print("all checks passed")


if __name__ == "__main__":
    main()
