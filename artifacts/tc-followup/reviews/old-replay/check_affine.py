"""Rebuild archived sign decisions, the simplex witness and clock totals."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, permutations
import json
from math import ceil, comb, floor, inf, nextafter, sqrt
from pathlib import Path
from statistics import median
from struct import pack


ROOT = Path(__file__).resolve().parents[4] / "artifacts"
OLD = ROOT / "tc-overnight"
NEW = ROOT / "tc-followup" / "affine"
GRID = {F(j, 256) for j in range(257)}
KINDS = ("normalized", "raw")


def read(path):
    return json.loads(path.read_bytes())


def load(i):
    path = OLD / "t" / "panels" / f"final-{i:02d}.json"
    request = read(OLD / "t" / "four" / f"four-{i:02d}.json")
    assert request["canonical"] == sha256(path.read_bytes()).hexdigest()
    return read(path), request


def check_round(target, rounded, squared=False):
    near = [F(nextafter(rounded, d)) for d in (-inf, inf)]
    low, high = [(F(rounded) + x) / 2 for x in near]
    if squared:
        assert low > 0
        low, high = low**2, high**2
    assert low <= target <= high
    if target in (low, high):
        assert pack(">d", rounded)[-1] % 2 == 0


def anchors(panel, request, mode):
    normalized, raw = [], []
    for n, dots in zip(panel[mode]["rows"], request["dots"][mode], strict=True):
        z = sqrt(n[0])
        check_round(F(n[0]), z, squared=True)
        raw.append([F(x) for x in dots[1:]])
        normalized.append([F(x / z) for x in dots[1:]])
        for d, p in zip(raw[-1], normalized[-1], strict=True):
            check_round(d / F(z), float(p))
            assert abs(d / F(z) - p) * (1 << 53) <= abs(p)
    return normalized, raw


def ray_points(rows, j):
    common = max(x.denominator for row in rows for x in row)
    points = [(int(common * sum(row)), int(4 * common * row[j])) for row in rows]
    return points, 4 * common


def mask(points, t):
    return sum(1 << i for i, (a, b) in enumerate(points)
               if a * (t.denominator - t.numerator) + b * t.numerator > 0)


def grid_hash(grid):
    return sha256(b"".join(m.to_bytes(8, "little") for m in grid)).hexdigest()


def switch_order(points):
    return sorted((F(a, a - b), b > a, i) for i, (a, b) in enumerate(points)
                  if (a > 0) != (b > 0))


def cells(roots):
    return {(l + h) / 2: (l, h) for l, h in pairwise(sorted(roots | {F(0), F(1)}))}


def inside_grid(lo, hi, factor, low=0, high=None):
    first = max(low, floor(lo * factor) + 1)
    last = ceil(hi * factor) - 1
    if high is not None:
        last = min(last, high)
    return max(0, last - first + 1)


def check_query_ray(gram, j):
    g = [[F(x) for x in r] for r in gram]
    center = sum(sum(r) for r in g) / 16
    linear = (sum(g[j]) + sum(r[j] for r in g)) / 4 - 2 * center
    quadratic = g[j][j] - center - linear
    assert min(center, g[j][j]) > 0
    if quadratic > 0:
        t = -linear / (2 * quadratic)
        if 0 < t < 1:
            assert center + linear * t + quadratic * t**2 > 0


def affine_census():
    prior = read(OLD / "reports" / "paths.json")["rows"]
    replay = read(NEW / "audit.json")
    totals, groups, grids = Counter(), defaultdict(Counter), {}
    first_root = F(1)
    for i in range(26):
        panel, request = load(i)
        banks = anchors(panel, request, "full")
        for j in range(4):
            check_query_ray(request["query_grams"]["full"]["four"], j)
            n, ns = ray_points(banks[0], j)
            d, ds = ray_points(banks[1], j)
            ne, de = switch_order(n), switch_order(d)
            assert mask(n, F(0)) == mask(d, F(0))
            assert [z[1:] for z in ne] == [z[1:] for z in de]
            assert all(x[0] != y[0] for x, y in zip(ne, de, strict=True))
            totals["switches"] += len(ne)
            totals["max_switches"] = max(totals["max_switches"], len(ne))
            nr, dr = ({x[0] for x in seq} for seq in (ne, de))
            both = nr | dr
            first_root = min(first_root, min(both))
            assert F(1, 1 << 13) < min(both) <= max(both) < 1
            nc, dc, bc = (cells(roots) for roots in (nr, dr, both))
            original = GRID | nr | set(nc)
            refinement = GRID | both | set(bc)
            all_points = refinement | set(nc) | set(dc)
            masks = [{t: mask(p, t) for t in all_points} for p in (n, d)]
            mn, md = masks
            saved = prior[i]["cutoff"]["paths"][j]
            assert len(original) == saved["verified_requests"]
            for key, pts in (("original", original), ("refinement", refinement), ("all", all_points),
                             ("grid", GRID), ("normalized_midpoints", nc), ("normalized_roots", nr),
                             ("raw_roots", dr), ("union_midpoints", bc)):
                changes = [mn[t] ^ md[t] for t in pts if mn[t] != md[t]]
                groups[key].update(requests=len(pts), changed=len(changes), changed_paths=bool(changes),
                                   bits=sum(v.bit_count() for v in changes))
            for k, m in zip(KINDS, masks, strict=True):
                vals = [m[t] for t in sorted(GRID)]
                grids[i, j, k] = (vals[128], grid_hash(vals))
            rr = replay["paths"][4 * i + j]
            assert grids[i, j, "normalized"][1] == rr["grid_hash"]
            assert grid_hash([mn[t] for t in sorted(all_points)]) == rr["normalized_hash"]
            assert grid_hash([md[t] for t in sorted(all_points)]) == rr["raw_hash"]

            width, representable = F(0), 0
            for t in both:
                if mn[t] != md[t]:
                    assert F(float(t)) != t and t.denominator > 6_791_737
                    assert (t * (1 << 44)).denominator != 1
            for t, (lo, hi) in bc.items():
                if mn[t] == md[t]:
                    continue
                width += hi - lo
                count = sum(inside_grid(lo, hi, 1 << (52 - e), 1 << 52, (1 << 53) - 1)
                            for e in range(-13, 0))
                representable += count
                totals["binary64_atoms"] += bool(count)
                assert inside_grid(lo, hi, 1 << 44) == 0
                # The best bounded-denominator approximation to the midpoint would stay
                # inside if any fraction with that denominator bound lay in the cell.
                assert not lo < t.limit_denominator(6_791_737) < hi
            assert width > 0 and representable == rr["binary64"]
            assert rr["width_lower_ticks"] == floor(width * (1 << 112))
            totals["binary64_parameters"] += representable
            totals["binary64_paths"] += bool(representable)

            if (i, j) == (0, 0):
                t = F("1888660894898697007/1902742880686461107")
                assert (mn[t] ^ md[t]) == (1 << 35)
                assert n[35][0] * (1 - t) + n[35][1] * t == 0
                before, after = d[35]
                assert (before * (1 - t) + after * t) / ds == F(
                    "15910864331541945/4184175843965532408084969816064")
            for wi, wj, t, candidate in ((4, 0, F(21685473444501, 1 << 45), 12),
                                          (21, 3, F(4025267, 6791738), 57)):
                if (i, j) == (wi, wj):
                    assert (mask(n, t) ^ mask(d, t)) == (1 << candidate)
                    assert mask(n, t) & (1 << candidate)

            maximum = [int(ns * max(map(abs, row))) for row in banks[0]]
            raw_initial = mask(d, F(0))
            for t, actual in md.items():
                changed = actual ^ raw_initial
                length = changed.bit_count()
                lo, hi = 0, len(de)
                probes = fallbacks = 0
                while lo < hi:
                    pivot = (lo + hi) // 2
                    row = de[pivot][2]
                    assert bool(changed & (1 << row)) == (pivot < length)
                    left, right = n[row]
                    q, p = t.denominator, t.numerator
                    normalized = (left * (q - p) + right * p) << 53
                    bound = maximum[row] * q
                    probes += 1
                    if -bound < normalized <= bound:
                        fallbacks += 1
                    else:
                        assert (normalized > bound) == bool(actual & (1 << row))
                    if length > pivot:
                        lo = pivot + 1
                    else:
                        hi = pivot
                for key, pts in (("grid", GRID), ("refinement", refinement)):
                    if t in pts:
                        groups[key].update(proxy_reads=probes, fallback_reads=fallbacks,
                                           fallback_requests=bool(fallbacks))
    for field, count in totals.items():
        assert count == replay["counts"][field]
    for group, counts in groups.items():
        for field, count in counts.items():
            assert count == replay["categories"][group][field]
    assert first_root == F(replay["first_root"])
    print("104 affine paths", dict(totals))
    print("original", dict(groups["original"]), "refinement", dict(groups["refinement"]))
    return grids


def simplex():
    witness = read(NEW / "simplex.json")
    panel, request = load(22)
    ids = read(OLD / "plans" / "query-draws.json")["indices"][panel["subject"]]
    assert ids == witness["draw"] and sorted(ids) == list(range(64))
    w = tuple(F(x, 756) for x in (142, 170, 291, 153))
    radius = min(w) - F(3, 16)
    assert sum(w) == 1 and radius > 0
    scores = []
    for mode in ("head", "full"):
        rows, _ = anchors(panel, request, mode)
        s = [sum(a * b for a, b in zip(row, w, strict=True)) for row in rows]
        assert len(set(s)) == 64
        assert witness[mode] == sorted(ids, key=s.__getitem__, reverse=True)
        scores.append(s)
        gram = request["query_grams"][mode]["four"]
        for n in range(1, 5):
            determinant = F(0)
            for perm in permutations(range(n)):
                product = F((-1) ** sum(i > j for i, j in combinations(perm, 2)))
                for i, j in enumerate(perm):
                    product *= (F(gram[i][j]) + F(gram[j][i])) / 2
                determinant += product
            assert determinant > 0
        for i, j in combinations(range(64), 2):
            v = [a - b for a, b in zip(rows[i], rows[j], strict=True)]
            spread = max(v) - min(v)
            if spread:
                radius = min(radius, abs(s[i] - s[j]) / spread)
    h, f = scores
    results = []
    for m in (56, 60, 64):
        count = sum((h[i] - h[j]) * (f[i] - f[j]) < 0 for i, j in combinations(ids[:m], 2))
        pairs = comb(m, 2)
        limit = max(48 * pairs // 496, pairs - 1512, 183 * pairs // 1540)
        results.append((m, count, limit))
    assert results == [(56, 184, 183), (60, 208, 258), (64, 223, 504)]
    assert radius == F(witness["strict_TV_radius"])
    print("international_law", results, "strict TV radius", radius)


def clocks(grids):
    earlier = read(OLD / "reports" / "path-clock.json")
    old_runs = 0
    for report in earlier["rows"]:
        for trial in report["attempts"]:
            want = grids[report["idx"], trial["ray"], "normalized"]
            for run in trial["runs"]:
                assert (run["center"], run["digest"]) == want
                old_runs += 1
    assert old_runs == 1560
    new = read(NEW / "times.json")
    summary = read(NEW / "timing-summary.json")
    for kind in KINDS:
        times = defaultdict(list)
        for i, k, _, _, trials in new["records"]:
            if kind != k:
                continue
            for n, trial in enumerate(trials):
                for name, setup, one, grid, center, digest in trial:
                    assert (center, digest) == grids[i, n % 4, k]
                    times[name].append((setup, one, grid))
        direct = times["direct"]
        assert len(direct) == 312 and all(len(v) == 312 for v in times.values())
        pooled = {}
        for name, rows in times.items():
            setup = sum(x[0] for x in rows)
            grid = sum(x[2] for x in rows)
            pooled[name] = (setup, grid)
            ratio = median((a + c) / (d + f) for (a, _, c), (d, _, f) in zip(rows, direct, strict=True))
            stats = summary["methods"][kind][name]
            assert stats["setup_grid"]["ns"] == setup + grid
            assert stats["setup_grid"]["median_paired_ratio"] == ratio
            if name != "direct":
                assert all(a + b > d + e for (a, b, _), (d, e, _) in zip(rows, direct, strict=True))
        def pooled_cost(name, requests):
            setup, grid = pooled[name]
            return 257 * setup + requests * grid
        winners = [min(times, key=lambda method: pooled_cost(method, n)) for n in range(1, 258)]
        switch = 43 if kind == "normalized" else 42
        assert winners == ["direct"] * 8 + ["trits"] * (switch - 9) + ["numeric"] * (258 - switch)
        print(kind, "pooled leaders change at requests", (9, switch), "numeric ratio",
              summary["methods"][kind]["numeric"]["setup_grid"]["median_paired_ratio"])


if __name__ == "__main__":
    clocks(affine_census())
    simplex()
