"""Audit the saved 26-subject validation bank. Run from the project root."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import comb, fsum, isfinite, sqrt
from pathlib import Path
from statistics import fmean, median

BASE = Path("artifacts/tc-overnight")
MODES = ("head", "full")
SIZES = range(32, 65, 4)
IDS = range(64)
RAYS = range(4)
RADII = [F(0)] + [F(1, 4**k) for k in range(6, -1, -1)]
POLICIES = {"center": F(0), "moderate": F(1, 4), "unrestricted": F(1)}
EMPTY, ALL = (F(0), False), (F(1), True)


def read(name):
    return json.loads((BASE / name).read_bytes())


def digest(name):
    return sha256((BASE / name).read_bytes()).hexdigest()


def threshold(m):
    c = comb(m, 2)
    return max(48*c//496, c-1512, 183*c//1540 if m >= 56 else 0)


def bound(x):
    return F(x.get("endpoint", x.get("radius"))), x["inclusive"]


def norm_certificate(gram, result):
    # Independent PSD check by square completion. A zero pivot needs a zero row.
    g = [[(F(gram[i][j])+F(gram[j][i]))/2 for j in RAYS] for i in RAYS]
    h = g
    singular = False
    while h:
        if h[0][0]:
            assert h[0][0] > 0
            h = [[x - r[0]*y/h[0][0] for x, y in zip(r[1:], h[0][1:])] for r in h[1:]]
        else:
            assert not any(h[0])
            singular = True
            h = [r[1:] for r in h[1:]]
    # At x, every component of Gx is at least x'Gx. Convexity proves globality.
    weights = dict(zip(result["support"], map(F, result["weights"]), strict=True))
    assert weights.keys() <= set(RAYS) and min(weights.values()) > 0 and sum(weights.values()) == 1
    gx = [sum(r[j]*w for j, w in weights.items()) for r in g]
    assert min(gx) == sum(gx[j]*w for j, w in weights.items()) == F(result["query_min"]) > 0
    return singular


def tables(panel, request, mode):
    rows = panel[mode]["rows"]
    dots = request["dots"][mode]
    gram = request["query_grams"][mode]["four"]
    q = fsum(x for r in gram for x in r)/16
    original, scaled = [], []
    assert len(rows) == len(dots) == 64
    for (n, *_), d in zip(rows, dots, strict=True):
        assert isfinite(n) and n > 0 and len(d) == 5
        original.append((fsum(d[1:])/4)/sqrt(n*q))
        scaled.append([F(x/sqrt(n)) for x in d[1:]])
    assert original == request["choices"]["scores"][mode]["four"]
    old_order = sorted(IDS, key=original.__getitem__, reverse=True)
    assert old_order == request["choices"]["order"]["four_"+mode]
    d = max(x.denominator for r in scaled for x in r)
    # Integer endpoints scaled by 4d. Interpolate directly between the two values.
    centers = [int(sum(r)*d) for r in scaled]
    assert old_order == sorted(IDS, key=centers.__getitem__, reverse=True)
    return [(centers, [int(4*r[j]*d) for r in scaled]) for j in RAYS]


def values(table, t):
    p, q = t.as_integer_ratio()
    return [(q-p)*x + p*y for x, y in zip(*table)]


def order(table, t):
    # Stable sort starts in increasing original ID order, even inside a pilot.
    return sorted(IDS, key=values(table, t).__getitem__, reverse=True)


def inversion_vector(orders, positions):
    # XOR predecessor sets and charge each disagreeing pair to its later draw.
    disagreement = [0]*64
    for seq in orders:
        mask = 0
        for i in seq:
            k = positions[i]
            disagreement[k] ^= mask
            mask |= 1 << k
    counts = [((mask & ((1 << k)-1)).bit_count()) for k, mask in enumerate(disagreement)]
    return [sum(counts[:m]) for m in SIZES]


def witness(ray, point, banks, draw, size):
    ids = set(draw[:size])
    a, b = [[i for i in order(bank[ray], F(point)) if i in ids] for bank in banks]
    rank = {i: j for j, i in enumerate(b)}
    return sum(rank[i] > rank[j] for i, j in combinations(a, 2))


def sweep(banks, draw, path):
    positions = [draw.index(i) for i in IDS]
    maxima = {m: {k: 0 for k in POLICIES} for m in (32, 64)}
    limits = [ALL]*len(SIZES)
    roots = Counter()
    changes = [ALL, ALL]
    tested = 0
    for j in RAYS:
        tables_j = [b[j] for b in banks]
        at_zero = [set(order(v, F(0))[:16]) for v in tables_j]
        times = set(POLICIES.values())
        small = times.copy()
        added = Counter()
        for i, k in combinations(IDS, 2):
            meeting = set()
            for start, end in tables_j:
                a, b = start[i]-start[k], end[i]-end[k]
                if a*b <= 0 and a != b:
                    meeting.add(F(a, a-b))
            times.update(meeting)
            need = 1 + max(positions[i], positions[k])
            if need <= 32:
                small.update(meeting)
            added[need] += len(meeting)
        for m in SIZES:
            n = sum(c for need, c in added.items() if need <= m)
            roots[m] += n
            if m in (32, 64):
                reported = path["pilot_events" if m == 32 else "validation_events"][j]
                assert reported == {"coordinates": len(small if m == 32 else times), "roots": n}
        # Re-sort both score lists at every equality and a mediant in every gap.
        # The full partition also refines every restricted pilot partition.
        points = sorted(times)
        for ix, t in enumerate(points):
            probes = [(t, False)]
            if t < 1:
                u = points[ix+1]
                probes.append((F(t.numerator+u.numerator, t.denominator+u.denominator), True))
            for z, interior in probes:
                tested += 1
                orders = [order(v, z) for v in tables_j]
                counts = inversion_vector(orders, positions)
                for mode, seq in enumerate(orders):
                    if set(seq[:16]) != at_zero[mode]:
                        changes[mode] = min(changes[mode], (t, interior))
                for h, m in enumerate(SIZES):
                    if counts[h] > threshold(m):
                        limits[h] = min(limits[h], (t, interior))
                for k, r in POLICIES.items():
                    if z <= r:
                        maxima[32][k] = max(maxima[32][k], counts[0])
                        maxima[64][k] = max(maxima[64][k], counts[-1])
    return maxima, dict(zip(SIZES, limits)), roots, changes, tested


def check_proposals(path, radial, banks, draw, maxima, limits, roots):
    assert radial["valid"] and all(path["center_matches"].values())
    assert radial["tests"].keys() == {str(m) for m in SIZES if m < 64}
    for m in SIZES:
        x = radial["truth"] if m == 64 else radial["tests"][str(m)]
        assert not x["invalid"] and x["cap"] == threshold(m) and x["roots"] == roots[m]
        assert bound(x["interval"]) == limits[m]
        if m < 64:
            assert x["wrong"] == (limits[m] > limits[64])
        bad = x["disallowed_example"]
        if limits[m] == ALL:
            assert bad is None
        else:
            assert limits[m] < (F(bad["t"]), True) <= ALL
            assert witness(bad["ray"], bad["t"], banks, draw, m) == bad["count"] > threshold(m)
    best = max(limits[m] for m in SIZES if m < 64)
    assert best == bound(radial["best"]) and radial["overclaim"] == (best > limits[64])
    if limits[64] != ALL:
        j = radial["truth"]["disallowed_example"]["ray"]
        t = limits[64][0]
        near = [witness(j, t+shift/F(2**80), banks, draw, 64) for shift in (-1, 0, 1)]
        print("Full first violation", radial["task"], "ray", j, "at", t, "left/at/right", *near)
    for k, r in POLICIES.items():
        line = path["ranking"][k]
        for m, record, field in ((32, line["pilot"], "inversions"), (64, line, "maximum")):
            assert 0 <= F(record["t"]) <= r and 0 <= record["ray"] < 4
            assert maxima[m][k] == record[field] == witness(record["ray"], record["t"], banks, draw, m)
        issued = maxima[32][k] <= 48
        truth = maxima[64][k] <= 504
        assert line["pilot"]["valid"] and line["pilot"]["approve"] == issued == line["approved"]
        assert line["good"] == truth and line["wrong"] == (issued and not truth)
        assert line["minimum_tau"] == 1 - maxima[64][k]/1008
        assert line["pilot_full"] == 32 and line["remaining_head"] == issued*32
        assert line["fallback_full"] == (not issued)*32
        first = min((m for m in SIZES if m < 64 and limits[m] >= (r, True)), default=64)
        assert radial["policies"][k] == dict(first_stage=first if first < 64 else None,
            pass32=issued, fixed32=issued, good=truth, approved=first < 64, wrong=first < 64 and not truth,
            reached=min(60, first), full=first, head=64-first, fallback=4 if first == 64 else 0)


def check_cells(request, cell, banks, changes):
    singular = []
    winners = []
    for m, mode in enumerate(MODES):
        result = cell["by_mode"][mode]
        if norm_certificate(request["query_grams"][mode]["four"], result):
            singular.append((cell["task"], mode))
        bank = banks[m]
        ids = set(order(bank[0], F(0))[:16])
        winners.append(ids)
        assert sorted(ids) == result["indices"] == request["choices"]["sets"]["four_"+mode]
        assert result["center_match"] and bound(result["cap"]) == changes[m]
        radius, closed = changes[m]
        for r in RADII + [radius]:
            vertices = [set(order(a, r)[:16]) == ids for a in bank]
            assert all(vertices) == ((r, True) <= changes[m])
        # Every reported blocker must be tight and explain the tie priority.
        f = result["first_blocker"]
        i, k = f["inside"], f["outside"]
        assert i in ids and k not in ids and (i < k) == closed
        a, b = bank[f["ray"]]
        assert f["start"] == a[i]-a[k] and f["end"] == b[i]-b[k]
        assert f["start"] > f["end"] and (1-radius)*f["start"] + radius*f["end"] == 0
        t = F(f["witness"])
        new = set(order(bank[f["ray"]], t)[:16])
        assert changes[m] < (t, True) <= ALL and new != ids
        assert sorted(ids-new) == f["lost"] and sorted(new-ids) == f["gained"]
        # Also test immediately beyond the first transition, even for a closed cap.
        t = radius + (1-radius)/2**80 if closed else radius
        assert set(order(bank[f["ray"]], t)[:16]) != ids
    assert cell["eligible"] and bound(cell["common"]) == min(changes)
    assert bound(cell["full"]) == changes[1]
    for x in [cell["common"], cell["full"]] + [cell["by_mode"][k]["cap"] for k in MODES]:
        r = F(x["radius"])
        assert x["bits"] == 35 + max(1, r.numerator.bit_length()) + r.denominator.bit_length()
    assert request["order"][0] == "pool" and request["order"][4:6] == ["four_head", "four_full"]
    g = request["gram"]
    def centered(i, k):
        return fsum([g[i][k], -g[0][k], -g[i][0], g[0][0]])
    c = centered(4, 5)/sqrt(centered(4, 4)*centered(5, 5))
    hits = len(winners[0] & winners[1])
    assert hits == cell["hits"] and c == cell["centered"]
    assert cell["targets"] == dict(recall=hits >= 12, direction=c >= 0.8)
    return singular


def check_cutoffs(bank, cutoff, clock):
    def signs(table, t):
        return [x > 0 for x in values(table, t)]

    def status(vectors):
        rows = list(zip(*vectors))
        positive, negative = sum(map(all, rows)), sum(not any(r) for r in rows)
        return dict(positive=positive, nonpositive=negative, fallback=64-positive-negative)

    for k, r in POLICIES.items():
        start = signs(bank[0], F(0))
        ends = [signs(tab, r) for tab in bank]
        assert cutoff["union"][k] == status([start, *ends])
        assert cutoff["by_ray"][k] == [status([start, e]) for e in ends]
    for j, tab in enumerate(bank):
        record = cutoff["paths"][j]
        switching = [F(a, a-b) for a, b in zip(*tab) if (a > 0) != (b > 0)]
        knots = sorted({F(0), F(1), *switching})
        probes = set(knots) | {(a+b)/2 for a, b in zip(knots, knots[1:])}
        grid = [F(i, 256) for i in range(257)]
        assert record["switches"] == len(switching) == cutoff["by_ray"]["unrestricted"][j]["fallback"]
        assert record["cells"] == len(probes) and record["verified_requests"] == len(probes | set(grid))
        assert record["grid_guarded"] == len(switching)*257 and record["grid_direct"] == 64*257
        assert record["trit_index_bits"] == 64 + 6*len(switching)
        assert record["boundaries_including_endpoints"] == len(knots)
        assert record["numeric_payload_width_sum"] == sum(x.numerator.bit_length()+
            x.denominator.bit_length()+2 for x in switching)
        assert record["numeric_mask_bits"] == 64*(1+len(switching))
        assert record["permutation_bits"] == 64*7 and record["orientation_cache_bits"] == 64
        masks = [sum(ok << i for i, ok in enumerate(signs(tab, t))) for t in grid]
        # After orienting decreasing rows, the bit count is the prefix length.
        # The search depth depends only on this length and the pivot convention.
        flip = sum((a > b) << i for i, (a, b) in enumerate(zip(*tab)))
        def depth(length, lo=0, hi=64):
            if lo == hi:
                return 0
            mid = (lo+hi)//2
            return 1 + (depth(length, lo, mid) if length <= mid else depth(length, mid+1, hi))
        counts = [depth((m ^ flip).bit_count()) for m in masks]
        assert record["grid"] == 257 and record["grid_sorted"] == sum(counts)
        assert record["grid_worst"] == max(counts)
        others = [sum(ok << i for i, ok in enumerate(signs(tab, t))) for t in probes]
        assert record["all_worst"] == max(depth((m ^ flip).bit_count()) for m in others)
        h = sha256(b"".join(a.to_bytes(8, "little") for a in masks)).hexdigest()
        for rd in range(3):
            attempt = clock["attempts"][4*rd+j]
            assert (attempt["round"], attempt["ray"]) == (rd, j) and len(attempt["runs"]) == 5
            assert all(v["digest"] == h and v["center"] == masks[128] for v in attempt["runs"])


def sum_fields(rows):
    return {k: sum(r[k] for r in rows) for k in rows[0]}


def stats(values):
    return dict(defined=len(values), min=min(values), max=max(values), median=median(values), mean=fmean(values))


def summaries(paths, radius, cells, times):
    rows, tasks, sets = paths["rows"], radius["tasks"], cells["rows"]
    assert paths["totals"]["center_mismatch"] == {"head": 0, "full": 0}
    for k in ("pilot_events", "validation_events"):
        assert paths["totals"][k] == sum_fields([v for r in rows for v in r[k]])
    rays = [v for row in rows for v in row["cutoff"]["paths"]]
    expected = sum_fields(rays)
    del expected["grid_worst"], expected["all_worst"]
    switches = [v["switches"] for v in rays]
    expected.update(paths=104, guard_probes=stats(switches), never_fallback_paths=switches.count(0),
        has_ambiguous_row=104-switches.count(0), max_ambiguous_rows=max(switches),
        grid_probes=stats([v["grid_sorted"]/257 for v in rays]), max_grid=max(v["grid_worst"] for v in rays),
        maximum_over_all_cells=max(v["all_worst"] for v in rays))
    assert paths["totals"]["cutoff"] == expected
    print("Grid requests, direct, guarded, sorted probes", *(expected[k] for k in
        ("grid", "grid_direct", "grid_guarded", "grid_sorted")))
    print("Ranking by family, fixed pilot and optional prefix")
    for k in POLICIES:
        a = paths["totals"]["families"][k]
        b = radius["results"]["policies"][k]
        fixed = [r["ranking"][k] for r in rows]
        optional = [r["policies"][k] for r in tasks]
        assert a["attempts"] == len(rows) == 26 and a["invalid"] == 0
        assert a["missed"] == [r["task"] for r in rows if not r["ranking"][k]["good"]]
        assert a["minimum_tau"] == stats([v["minimum_tau"] for v in fixed])
        assert a["incorrect"] == [r["task"] for r in rows if r["ranking"][k]["wrong"]]
        for records, summary, abstain, per, among in (
                (fixed, a, "abstentions", "wrong_per_attempt", "wrong_given_pass"),
                (optional, b, "refused", "false_attempt", "false_among_passes")):
            for field in ("approved", "good", "wrong"):
                assert summary[field] == sum(z[field] for z in records)
            approved = summary["approved"]
            assert summary[abstain] == 26-approved and summary["coverage"] == approved/26
            assert summary[per] == summary["wrong"]/26
            assert summary[among] == (summary["wrong"]/approved if approved else None)
            assert summary["query_full"] == 104
        assert a["direct_full_candidates"] == b["direct_full"] == 1664
        for field in ("pilot_full", "remaining_head", "fallback_full"):
            assert a[field] == sum(z[field] for z in fixed)
        assert a["trits_union"] == sum_fields([z["cutoff"]["union"][k] for z in rows])
        assert a["trits_separate"] == sum_fields([x for z in rows for x in z["cutoff"]["by_ray"][k]])
        for field in ("full", "head", "reached", "fallback", "fixed32", "pass32"):
            assert b[field] == sum(z[field] for z in optional)
        assert b["pass32"] == b["fixed32"] == a["approved"]
        assert b["stops"] == Counter(str(x["first_stage"] or "fallback") for x in optional)
        assert b["sweep_s"] == fsum(z[key] for v, z in zip(optional, times, strict=True)
            for key in ["norm"]+[str(m) for m in SIZES if m <= v["reached"]])
        print(k, "good", a["good"], "misses", a["missed"])
        print(" fixed", a["approved"], "approved", a["abstentions"], "refused", a["wrong"],
              "wrong, full/head", a["pilot_full"]+a["fallback_full"], a["remaining_head"])
        print(" optional", b["approved"], "approved", b["refused"], "refused", b["wrong"],
              "wrong, full/head", b["full"], b["head"], "sweeps", round(b["sweep_s"], 6), "s")
        reached = [z for v in tasks for m, z in v["tests"].items() if int(m) <= v["policies"][k]["reached"]]
        print(" prefixes", len(reached), "pair crossings", sum(z["roots"] for z in reached))
        print(" ambiguous rows across rays and unions", a["trits_separate"]["fallback"],
              a["trits_union"]["fallback"])
    results = radius["results"]
    assert results["invalid"] == 0 and results["any_wrong"] == [z["task"] for z in tasks if z["overclaim"]]
    assert results["all_probes"] == 60*26 and results["all_queries"] == results["all_completion_head"] == 4*26
    assert results["scan_s"] == fsum(x for row in times for k, x in row.items() if k != "validate")
    assert results["validation_s"] == fsum(row["validate"] for row in times)
    for key, intervals in (("first", [r["tests"]["32"]["interval"] for r in tasks]),
                           ("best", [r["best"] for r in tasks]),
                           ("true", [r["truth"]["interval"] for r in tasks])):
        lengths = [float(bound(x)[0]) for x in intervals]
        empty = sum(bound(x) == EMPTY for x in intervals)
        open_ends = sum(not x["inclusive"] for x in intervals)-empty
        assert results["radii"][key] == dict(empty=empty, open_end=open_ends, length_sum=fsum(lengths),
            mean=fsum(lengths)/26, median=median(lengths))
        print(key, "empty", empty, "nonempty open", open_ends, "mean", round(fsum(lengths)/26, 9))
    print("Any false radius", results["any_wrong"], "empty best", [r["task"] for r in tasks if bound(r["best"]) == EMPTY])
    print("Earlier best than size 60", [r["task"] for r in tasks if bound(r["best"]) > bound(r["tests"]["60"]["interval"])])
    print("All pilot crossings", sum(x["roots"] for r in tasks for x in r["tests"].values()))
    print("All scans and validation seconds", results["scan_s"], results["validation_s"])
    report = cells["results"]
    assert not report["invalid"] and not any(report["incompatible"].values())
    assert report["pairs"] == 26*2*16*48 and report["pair_coordinates"] == 4*report["pairs"]
    assert report["norm_systems"] == 52*15 and report["named_vertex_checks"] == 52*4*len(RADII)
    for key, mask in [("common", 128), ("full", 64)]:
        caps = [bound(r[key]) for r in sets]
        lengths = [float(x[0]) for x in caps]
        assert report["capacity"][key] == dict(minimum=min(lengths), median=median(lengths),
            maximum=max(lengths), closed=sum(x[1] for x in caps), all=caps.count(ALL),
            empty=caps.count(EMPTY), index_bits=sum(r[key]["bits"] for r in sets), verified_mask_bits=26*mask)
    print("Cell radius, both preserved, recall, direction, full-only, direct rows for each target")
    for r in RADII:
        preserved = [v for v in sets if bound(v["common"]) >= (r, True)]
        counts = dict(preserved=len(preserved), full_only=sum(bound(v["full"]) >= (r, True) for v in sets))
        for k in ("recall", "direction"):
            counts[k] = sum(v["targets"][k] for v in preserved)
        for k in ("recall", "direction", "full_only"):
            counts[k+"_direct_rows"] = 64*(26-counts[k])
        assert counts == report["counts"][str(r)]
        print(r, *(counts[k] for k in ("preserved", "recall", "direction", "full_only",
            "recall_direct_rows", "direction_direct_rows", "full_only_direct_rows")))
    print("Center target misses", [(v["task"], v["hits"], v["centered"]) for v in sets if not all(v["targets"].values())])
    print("Identical center sets", sum(v["hits"] == 16 for v in sets))
    print("Strictly larger full-only radius", sum(bound(v["full"]) > bound(v["common"]) for v in sets))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for row in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
        pin, location = row.split(None, 1)
        assert sha256(Path(location).read_bytes()).hexdigest() == pin, location
    paths, radius, cells, clock, timing = (read("reports/"+k+".json")
        for k in ("paths", "radius", "cells", "radius-clock", "path-clock"))
    draws, primary = read("plans/query-draws.json"), read("plans/draws.json")
    assert draws["plan"] == digest("plans/query-paths.md") and draws["source"] == digest("t/draw_paths.py")
    assert draws["indices"].keys() == set(primary["final"]) and len(draws["indices"]) == 26
    assert draws["dt"] == paths["draw_s"] == radius["draw_s"] >= 0
    assert paths["secondary_draws"] == radius["permutation"] == clock["permutation"] == digest("plans/query-draws.json")
    assert radius["clock"] == digest("reports/radius-clock.json")
    assert radius["plan"] == clock["plan"] == digest("plans/optional-radius.md")
    assert cells["plan"] == digest("plans/selection-cell.md")
    assert timing["plan"] == digest("plans/cut-order.md")
    for record in (clock, timing):
        assert all(digest("t/"+p) == h for p, h in record["code"].items())
    assert all(set(v) == {"validate", "norm", *(str(m) for m in SIZES if m < 64)}
               and all(isfinite(w) and w >= 0 for w in v.values()) for v in clock["clock"])
    body = json.dumps(radius["tasks"], separators=(",", ":"), sort_keys=True, allow_nan=False)
    assert sha256(body.encode("ascii")).hexdigest() == clock["decisions"]
    assert paths["scheduled"] == radius["scheduled"] == cells["results"]["scheduled"] == 26
    assert paths["completed"] == radius["results"]["n"] == cells["results"]["attempts"] == 26
    assert [threshold(m) for m in SIZES] == [48, 60, 75, 91, 109, 128, 183, 258, 504]
    fixed = F(1185067062696872321, 13*comb(64, 32))
    joint = fixed + F(13682550, 12*comb(64, 56))
    assert fixed < joint < F(1, 20)
    print("Risk bounds using the reviewed hinge constants", float(fixed), float(joint))
    singular = []
    tested = 0
    costs = [[], []]
    setups = [set(), set()]
    reread = 0
    for i, name, p, r, c, source, measured in zip(range(26), primary["final"], paths["rows"],
            radius["tasks"], cells["rows"], clock["source"], timing["rows"], strict=True):
        pf, qf = f"t/panels/final-{i:02d}.json", f"t/four/four-{i:02d}.json"
        panel, request = read(pf), read(qf)
        assert panel["subject"] == request["subject"] == name == p["task"] == r["task"] == c["task"] == measured["task"]
        assert panel["idx"] == request["idx"] == i == p["idx"] == r["i"] == c["i"] == measured["idx"]
        assert digest(pf) == request["canonical"] == p["panel"] == measured["final_sha256"]
        assert digest(qf) == p["source"] == c["source"] == r["record"] == source == measured["four_sha256"]
        for h, row, journal, field in ((0, panel, "chunks", "primary_dependency"),
                                      (1, request, "journal", "extra_dependency")):
            carried = fsum(x["seconds"] for x in row[journal]["parts"].values() if x["earlier"])
            assert p[field] == row["wall_s"] + carried
            costs[h].append(p[field])
            setups[h].add(tuple(row["run"][k] for k in ("first", "through", "setup_s")))
        assert request["candidate_factor_bytes"] == panel["direction"]["stored_bytes"]
        reread += 2*request["candidate_factor_bytes"]
        draw = draws["indices"][name]
        assert sorted(draw) == list(IDS)
        banks = [tables(panel, request, mode) for mode in MODES]
        maxima, limits, roots, changes, seen = sweep(banks, draw, p)
        tested += seen
        check_proposals(p, r, banks, draw, maxima, limits, roots)
        singular.extend(check_cells(request, c, banks, changes))
        check_cutoffs(banks[1], p["cutoff"], measured)
    print("Subjects 26, full partitions including gap probes", tested, "prefixes and full count per probe", len(SIZES))
    print("Singular Grams with positive minima", singular)
    print("Acquisition and extra seconds", *(fsum(x) for x in costs), "factor bytes reread", reread)
    print("Recorded setup seconds", *(fsum(v[2] for v in group) for group in setups))
    summaries(paths, radius, cells, clock["clock"])
    print("All checks passed")


if __name__ == "__main__":
    main()
