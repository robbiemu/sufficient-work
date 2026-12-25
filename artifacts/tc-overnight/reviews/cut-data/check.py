"""Replay registered strict cutoffs from the repository root with Python 3.11 -B."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import fsum, isclose, isfinite, lcm, sqrt
from pathlib import Path
from statistics import fmean, median
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path("artifacts/tc-overnight")
T = ROOT / "t"
MANIFEST = Path(__file__).with_name("inputs.sha256")
METHODS = ("direct", "transitions", "trits", "sorted", "numeric")
GRID = tuple(Q(k, 256) for k in range(257))
FAMILIES = {"center": Q(0), "moderate": Q(1, 4), "unrestricted": Q(1)}
IDS = range(64)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


for line in MANIFEST.read_text().splitlines():
    expected, path = line.split("  ", 1)
    assert digest(Path(path)) == expected, path

# The pinned builders are the implementations under test. No benchmark or
# model module is imported. All reference decisions come from the receipts.
sys.path.insert(0, str(T.resolve()))
import cut_cached as target

assert target.METHODS == METHODS and target.GRID == GRID


def load(name):
    return json.loads((ROOT / name).read_bytes())


def check_norm(gram, ray):
    """Recover the quadratic by interpolation at zero, one half and one."""
    def at(t):
        w = [(1 - t) / 4 + t * (k == ray) for k in range(4)]
        return sum(Q(gram[i][j]) * w[i] * w[j] for i in range(4) for j in range(4))
    left, mid, right = map(at, (Q(0), Q(1, 2), Q(1)))
    curve = 2 * (left + right - 2 * mid)
    assert min(left, right) > 0
    if curve > 0:
        vertex = (curve + left - right) / (2 * curve)
        if 0 < vertex < 1:
            assert at(vertex) > 0


def endpoints(panel, request):
    dots = request["dots"]["full"]
    norm = [v[0] for v in panel["full"]["rows"]]
    assert len(norm) == len(dots) == 64
    assert all(n > 0 and isfinite(n) for n in norm)
    assert all(len(d) == 5 and all(map(isfinite, d)) for d in dots)
    assert all(isclose(d[0], v[1], abs_tol=1e-9, rel_tol=1e-10)
               for d, v in zip(dots, panel["full"]["rows"], strict=True))
    gram = request["query_grams"]["full"]["four"]
    assert gram == request["queries"][1]["gram"]["full"]
    assert len(gram) == 4 and all(len(g) == 4 for g in gram)
    for j in range(4):
        check_norm(gram, j)
    # The first dot is a different singleton request. Round only the division
    # by the binary64 square root before moving to exact arithmetic.
    anchors = [[Q(x / sqrt(n)) for x in d[1:]] for d, n in zip(dots, norm, strict=True)]
    scale = lcm(*(x.denominator for row in anchors for x in row))
    pairs = [[(int(scale * sum(row)), int(4 * scale * row[j])) for row in anchors]
             for j in range(4)]
    center = [sum(row) for row in anchors]
    assert sorted(IDS, key=lambda i: -center[i]) == request["choices"]["order"]["four_full"]
    assert [z > 0 for z in center] == [z > 0 for z in request["choices"]["scores"]["full"]["four"]]
    return pairs


def mask(ends, t):
    """Evaluate by exact interpolation between endpoints in original ID order."""
    p, q = t.numerator, t.denominator
    return sum(1 << i for i, (u, v) in enumerate(ends) if (q - p) * u + p * v > 0)


def tags(masks):
    always, ever = (1 << 64) - 1, 0
    for x in masks:
        always &= x
        ever |= x
    return dict(positive=always.bit_count(), nonpositive=64-ever.bit_count(),
                fallback=(always ^ ever).bit_count())


class Meter:
    """Trace reads of the acquired affine bank during an actual builder query."""
    def __init__(self, pairs):
        self.rows = tuple((u, v-u) for u, v in pairs)
        self.reads = []

    def __len__(self):
        return len(self.rows)

    def __iter__(self):
        for i in range(len(self.rows)):
            yield self[i]

    def __getitem__(self, index):
        self.reads.append(index)
        return self.rows[index]


def equality_regression():
    # At t = 1/2 the first two candidates both score zero. Two endpoint
    # crossings, two non-crossing endpoint zeros and a constant zero also occur.
    ends = [(1, -1), (-1, 1), (0, 1), (1, 0), (-1, 0), (0, -1), (0, 0), (1, 1)]
    expected = [137, 141, 140, 142, 134]
    queries = [Q(k, 4) for k in range(5)]
    assert [mask(ends, t) for t in queries] == expected
    for method in METHODS:
        run = target.BUILDERS[method](Meter(ends))
        assert [run(t) for t in queries] == expected
    print("Equality regression passed for five methods. Masks", *expected)


def threshold_count(size, prefix):
    """Midpoint comparisons to find a known prefix length on a sorted list."""
    count, lo, hi = 0, 0, size
    while lo < hi:
        count += 1
        pivot = (lo + hi) // 2
        if pivot < prefix:
            lo = pivot + 1
        else:
            hi = pivot
    return count


def path_check(ends, saved, hist):
    # Include all finite zeroes even when a row's Boolean answer never changes.
    roots = [(Q(u, u-v), i) for i, (u, v) in enumerate(ends) if u != v and u*v <= 0]
    bounds = sorted({Q(0), Q(1), *(t for t, _ in roots)})
    cells = set(bounds) | {(u+v)/2 for u, v in zip(bounds, bounds[1:])}
    changed = [i for i, (u, v) in enumerate(ends) if (u > 0) != (v > 0)]
    n = len(changed)
    falling = sum(1 << i for i, (u, v) in enumerate(ends) if v < u)
    points = cells | set(GRID)
    answers = {t: mask(ends, t) for t in points}
    for t, i in roots:
        assert (answers[t] >> i) & 1 == 0
    hist["roots"] += len(roots)
    hist["grid_zeroes"] += sum(t in GRID for t, _ in roots)
    hist["constant_zeroes"] += ends.count((0, 0))
    ties = Counter(t for t, _ in roots)
    hist["distinct_interior_roots"] += sum(0 < t < 1 for t in ties)
    hist["repeated_coordinates"] += sum(z > 1 for z in ties.values())
    hist["largest_tie"] = max(hist["largest_tie"], max(ties.values(), default=0))
    hist["mixed_ties"] += sum(len({ends[i][0] > 0 for z, i in roots if z == t}) > 1
                              for t, size in ties.items() if size > 1)

    # Trace the production evaluators, independently of their shadow counters.
    probes = {}
    for method in METHODS:
        bank = Meter(ends)
        plain = target.BUILDERS[method](bank.rows)
        assert all(plain(t) == answers[t] for t in GRID)
        run = target.BUILDERS[method](bank)
        for t, want in answers.items():
            bank.reads.clear()
            assert run(t) == want, (method, t)
            if method == "direct":
                assert bank.reads == list(IDS)
            elif method == "trits":
                assert bank.reads == changed
            elif method == "sorted":
                seen = len(bank.reads)
                assert seen == len(set(bank.reads)) <= 7
                assert seen == threshold_count(64, (want ^ falling).bit_count())
                probes[t] = seen
            else:
                assert bank.reads == []
    for t in GRID:
        hist[f"grid_{probes[t]}"] += 1
        count = threshold_count(n, (answers[0] ^ answers[t]).bit_count())
        hist["numeric_comparisons"] += count
        hist["numeric_worst"] = max(hist["numeric_worst"], count)
    hist["seven_paths"] += max(probes.values()) == 7
    hist["nonconstant"] += sum(u != v for u, v in ends)
    widths = sum(t.numerator.bit_length()+t.denominator.bit_length()+2
                 for t, i in roots if i in changed)
    actual = dict(cells=len(cells), boundaries_including_endpoints=len(bounds), switches=n,
                  verified_requests=len(points), grid=257, all_worst=max(probes[t] for t in cells),
                  grid_worst=max(probes[t] for t in GRID), grid_sorted=sum(probes[t] for t in GRID),
                  grid_guarded=257*n, grid_direct=257*64, numeric_payload_width_sum=widths,
                  numeric_mask_bits=64*(n+1), permutation_bits=448, orientation_cache_bits=64,
                  trit_index_bits=64+6*n)
    assert actual == saved
    stream = b"".join(answers[t].to_bytes(8, "little") for t in GRID)
    return sha256(stream).hexdigest(), answers[Q(1, 2)]


def families(segments, record):
    for name, end in FAMILIES.items():
        start = mask(segments[0], Q(0))
        last = [mask(ends, end) for ends in segments]
        assert record["by_ray"][name] == [tags([start, x]) for x in last]
        assert record["union"][name] == tags([start, *last])


def total(rows):
    return {key: sum(r[key] for r in rows) for key in rows[0]}


def spread(values):
    return dict(defined=len(values), min=min(values), max=max(values),
                median=median(values), mean=fmean(values))


def aggregate(report):
    items = [r["cutoff"] for r in report["rows"]]
    for name in FAMILIES:
        row = report["totals"]["families"][name]
        assert row["trits_union"] == total([r["union"][name] for r in items])
        assert row["trits_separate"] == total([s for r in items for s in r["by_ray"][name]])
        print(name, "ambiguous per ray and union", row["trits_separate"]["fallback"],
              row["trits_union"]["fallback"])
    ps = [p for r in items for p in r["paths"]]
    s = total(ps)
    del s["all_worst"], s["grid_worst"]
    switches = [p["switches"] for p in ps]
    s.update(paths=len(ps), maximum_over_all_cells=max(p["all_worst"] for p in ps),
             max_grid=max(p["grid_worst"] for p in ps),
             grid_probes=spread([p["grid_sorted"]/257 for p in ps]), guard_probes=spread(switches),
             has_ambiguous_row=sum(n > 0 for n in switches), never_fallback_paths=switches.count(0),
             max_ambiguous_rows=max(switches))
    assert s == report["totals"]["cutoff"]
    for key in ("paths", "grid", "cells", "verified_requests", "switches", "grid_direct",
                "grid_guarded", "grid_sorted", "maximum_over_all_cells", "trit_index_bits",
                "permutation_bits", "orientation_cache_bits", "numeric_payload_width_sum",
                "numeric_mask_bits"):
        print(key, s[key])


def dependencies(panel, request, row, retained):
    assert panel["stage"] == "final" and panel["inputs"]["rows"] == 65
    assert [i for batch in panel["full"]["samples"] for i in batch["scored"]] == list(IDS)
    assert [q["gradient"]["count"] for q in request["queries"]] == [1, 4]
    assert request["run"]["source"]["four_logic.py"] == digest(T / "four_logic.py")
    for obj, key, field in [(panel, "chunks", "primary_dependency"),
                            (request, "journal", "extra_dependency")]:
        assert obj["run"]["threads"] == 1 and obj["run"]["batch"] == 4
        assert obj["run"]["draw_sha256"] == digest(ROOT / "plans/draws.json")
        pieces = obj[key]["parts"].values()
        elapsed = fsum(z["seconds"] for z in pieces if z["earlier"])
        assert isclose(elapsed, obj[key]["carried_s"], abs_tol=1e-9)
        assert row[field] == obj["wall_s"] + elapsed
    r = panel["retention"]
    assert r["kept"] and r["previous"] == retained and r["limit"] == 80 * 2**30
    assert request["candidate_factor_bytes"] == panel["direction"]["stored_bytes"] <= r["bytes"]
    assert retained + r["bytes"] <= r["limit"]
    return retained + r["bytes"]


def timed_rows(meta, i, truth):
    assert len(meta["attempts"]) == 12
    for k, attempt in enumerate(meta["attempts"]):
        r, j = divmod(k, 4)
        assert [attempt["round"], attempt["ray"]] == [r, j]
        runs = attempt["runs"]
        order = [METHODS[(i+r+x) % 5] for x in range(5)]
        assert [z["method"] for z in runs] == order
        sample = {}
        for z in runs:
            assert (z["digest"], z["center"]) == truth[j]
            setup, one, grid = z["setup_ns"], z["one_ns"], z["grid_ns"]
            assert all(type(x) is int and x > 0 for x in (setup, one, grid))
            sample[z["method"]] = dict(setup=setup, one=one, grid=grid,
                                      repeated_total=setup+grid, single_total=setup+one)
        yield sample


def timing(clock, summary, pairs):
    count = len(pairs)
    common = sum(s["coefficient_ns"] for s in clock["rows"])
    assert count == summary["attempts_per_method"] == 312
    assert common == summary["coefficient_once_ns"]
    gross = common + sum(x["one"] + x["repeated_total"] for p in pairs for x in p.values())
    assert gross <= summary["measured_ns"] == clock["total_ns"]
    assert summary["digest"] == digest(ROOT / "reports/path-clock.json")
    for key in ["python", "system", "machine"]:
        assert clock[key] == summary[key]
    print("paired trials per method", count, "timed digest and single pairs", count*5)
    print("common coefficient ns", common, "sum of recorded segments ns", gross,
          "whole run ns", clock["total_ns"])
    print("method setup_ns grid_ns combined_ns single_with_setup_ns wins paired_median break_even")
    for method in METHODS:
        info = summary["methods"][method]
        for field in pairs[0][method]:
            xs = [p[method][field] for p in pairs]
            ys = [p["direct"][field] for p in pairs]
            ratios = [x/y for x, y in zip(xs, ys, strict=True)]
            assert info[field] == dict(ns=sum(xs), median_ns=median(xs), ratio=sum(xs)/sum(ys),
                                       median_paired=median(ratios), faster=sum(x < 1 for x in ratios))
        extra = sum(p[method]["setup"] - p["direct"]["setup"] for p in pairs)
        saving = sum(p["direct"]["grid"] - p[method]["grid"] for p in pairs)
        crossing = info["amortized_count"]
        if saving > 0:
            assert (crossing-1)*saving <= 257*extra < crossing*saving
        else:
            assert crossing is None
        grid = info["repeated_total"]
        print(method, info["setup"]["ns"], info["grid"]["ns"], grid["ns"],
              info["single_total"]["ns"], grid["faster"], round(grid["median_paired"], 6), crossing)


def main():
    report, clock, summary = map(load, ("reports/paths.json", "reports/path-clock.json",
                                       "reports/path-time.json"))
    draws = load("plans/draws.json")
    names = draws["final"]
    assert len(set(names)) == 26 and set(names).isdisjoint(draws["audit"]+draws["development"])
    assert draws["training_plan_sha256"] == digest(ROOT / "plans/training.md")
    assert report["secondary_draws"] == digest(ROOT / "plans/query-draws.json")
    assert load("plans/query-draws.json")["plan"] == digest(ROOT / "plans/query-paths.md")
    assert clock["plan"] == digest(ROOT / "plans/cut-order.md")
    assert set(clock["code"]) == {"cut_cached.py", "four_profile.py", "bench_paths.py",
                                 "theory/query_sweep.py", "theory/cut_order.py"}
    assert all(digest(T / f) == h for f, h in clock["code"].items())
    assert (clock["grid"], clock["rounds"], clock["clock"]) == (257, 3, "perf_counter_ns")
    assert report["completed"] == report["scheduled"] == summary["completed"] == 26
    assert summary["paths"] == 104 and summary["scheduled"] == clock["n"] == len(names) == 26
    assert len(list((T / "four").glob("four-*.json"))) == 26
    equality_regression()
    pairs, hist, retained = [], Counter(), 0
    for i, (name, row, meta) in enumerate(zip(names, report["rows"], clock["rows"], strict=True)):
        a, b = f"t/panels/final-{i:02}.json", f"t/four/four-{i:02}.json"
        panel, request = load(a), load(b)
        assert panel["idx"] == request["idx"] == row["idx"] == meta["idx"] == i
        assert panel["subject"] == request["subject"] == row["task"] == meta["task"] == name
        assert row["panel"] == request["canonical"] == meta["final_sha256"] == digest(ROOT / a)
        assert row["source"] == meta["four_sha256"] == digest(ROOT / b)
        retained = dependencies(panel, request, row, retained)
        segments = endpoints(panel, request)
        affine = [[(u, v-u) for u, v in ends] for ends in segments]
        payload = json.dumps(affine, separators=(",", ":")).encode("ascii")
        assert meta["input_digest"] == sha256(payload).hexdigest() and meta["coefficient_ns"] > 0
        assert row["center_matches"]["full"]
        families(segments, row["cutoff"])
        if i == 12:
            # The only change on this segment removes candidate 26 at equality.
            ends = segments[1]
            t = Q(2039436215560443, 16563537567119971)
            assert name == "high_school_mathematics" and ends[26][0] > 0
            assert Q(ends[26][0], ends[26][0]-ends[26][1]) == t
            assert mask(ends, t) == mask(ends, Q(1)) == mask(ends, Q(0)) ^ (1 << 26)
            print("single change", name, "ray 1, candidate 26, zero at", t)
        truth = [path_check(ends, saved, hist)
                 for ends, saved in zip(segments, row["cutoff"]["paths"], strict=True)]
        pairs.extend(timed_rows(meta, i, truth))
    print("subjects", len(names), "retention bytes", retained)
    for field in ("primary_dependency", "extra_dependency"):
        print(field, "seconds", round(fsum(r[field] for r in report["rows"]), 6))
    aggregate(report)
    for key in sorted(hist):
        print(key, hist[key])
    timing(clock, summary, pairs)
    print("PASS")


if __name__ == "__main__":
    main()
