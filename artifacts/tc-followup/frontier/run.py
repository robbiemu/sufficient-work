"""Post-hoc replay on archived integer costs. Use Python 3.11+ with assertions."""
from time import perf_counter
START = perf_counter()

import argparse
from bisect import bisect_right
from fractions import Fraction as F
import gzip
from hashlib import sha256
from heapq import heapify, heappop, heappush
import json
import os
from pathlib import Path
import resource
import sys
from tempfile import NamedTemporaryFile

if not __debug__:
    raise RuntimeError("enable assertions")
if os.environ.get("JOB_STOP_UTC"):
    from night_guard import poll
else:
    def poll():
        pass

poll()
HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "tc-overnight"
SNAPSHOT = "df7441ee08c39e6f7177301fbabb2d6d7e6570293c7bd047b27f123a48313d4f"
DRIVER = sha256(Path(__file__).read_bytes()).hexdigest()
SUMS = (OLD / "SHA256SUMS").read_bytes()
assert sha256(SUMS).hexdigest() == SNAPSHOT
PINS = {p: h for h, p in (s.split("  ", 1) for s in SUMS.decode().splitlines())}


def checked(name):
    data = (OLD / "shared" / name).read_bytes()
    assert sha256(data).hexdigest() == PINS["shared/" + name], name
    return data


MODULES = "frontier measurement price_tree budget joint_menu wire fusion stack_point".split()
for module in MODULES:
    checked(module + ".py")
sys.path.insert(0, str(OLD / "shared"))
import budget
import frontier as fr
import fusion
import measurement
import price_tree
import stack_point

ROWS = (123, 138, 144, 151, 158, 165, 166)
CASES = tuple(f"row-{i}" for i in ROWS) + fusion.POLICIES
WORK, SLOTS = 50_000_000, 1_000_000


def serial(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def row_curve(base, switches, reserve=0, used=0, slots=SLOTS, work=WORK):
    points = [base]
    peak = reserve + 1
    if peak > slots or used > work:
        raise fr.ResourceLimit("row initialization")
    for cost, gain, i in sorted(switches, key=lambda s: s[0] + s[1], reverse=True):
        poll()
        bound = reserve + 3 * len(points)
        if bound > slots or used + 2 * len(points) > work:
            raise fr.ResourceLimit(dict(row=i, used=used, needed_slots=bound))
        used += 2 * len(points)
        peak = max(peak, bound)
        points = fr.transition(points, cost, gain, 1 << i)
    return points, dict(pairs_with_tile=used, reserved_peak=peak)


def replay_masks(rows, points):
    """Reprice the initial mask in full, then every changed bit from raw rows."""
    b, a, mask = fr.evaluate(rows, points[0][2])
    flips = 0
    for k, (y, x, tag) in enumerate(points):
        if k % 512 == 0:
            poll()
        delta = tag ^ mask
        while delta:
            bit = delta & -delta
            i = bit.bit_length() - 1
            j = int(bool(tag & bit))
            v, w = rows[i][j]
            u, z = rows[i][1-j]
            a += v - u
            b += w - z
            delta ^= bit
            flips += 1
        assert (b, a) == (y, x)
        mask = tag
    return flips


def locate(points, q):
    i = bisect_right(points, q, key=lambda p: p[0]) - 1
    if i < 0:
        return None, points[0][0]
    return points[i], points[i+1][0] if i+1 < len(points) else None


def midpoint(points, q, witness, upper):
    point, end = locate(points, q)
    assert point == witness
    if upper is None:
        assert end is None
    else:
        assert q < F(upper) and (end is None or F(upper) <= end)
    return dict(budget=str(q), second=point[0], first=point[1], before=end)


def solve_row(i, times):
    start = perf_counter()
    path = f"tables/projection-{i}.json.gz"
    data = json.loads(gzip.decompress(checked(path)))
    cert = json.loads(checked(f"midpoints/midpoint-{i}.json"))
    assert data["pos"] == cert["pos"] == i and cert["table"] == PINS["shared/" + path]
    rows, old = data["costs"]["rows"], data["results"]
    r = old["row"]
    assert not r["completed"] and r["width"] == 1 and len(rows) == r["blocks"]
    unit = budget.ticks(data["costs"])
    times["read_s"] = perf_counter() - start

    t = perf_counter()
    tile = measurement.solve(rows, 64, WORK, SLOTS, len(rows) <= 1024, poll)
    for key, value in tile.items():
        if not key.endswith("_s"):
            assert serial(value) == serial(old["tiled"][key]), key
    tile_pairs = tile["expanded"] + tile["control_expanded"]
    assert tile["completed"] and r["start_work"] == WORK - tile_pairs
    times["tile_with_controls_s"] = perf_counter() - t

    t = perf_counter()
    base, steps = fr.reduce_choices(rows)
    mixed = fr.expected(base, steps)
    reserve = tile["output_points"] + 64 + len(steps) + 1 + 64
    assert reserve == SLOTS - r["start_slots"] + r["reserve"]
    assert len(steps) == r["conflicts"] and len(mixed) == r["mixed_count"]
    times["row_setup_and_mean_s"] = perf_counter() - t
    t = perf_counter()
    points, stats = row_curve(base, steps, reserve, tile_pairs)
    times["row_search_s"] = perf_counter() - t

    t = perf_counter()
    # The tile phase ends before the row lists are built. Bound its merge,
    # optional exhaustive control and encoding separately.
    tile_bound = max(3 * max(tile["high_states"], tile.get("assignments", 0)) + tile["reserve"],
                     2 * tile["output_points"] + 64)
    assert tile_bound <= stats["reserved_peak"]
    assert fr.staircase(points) and fr.hull(points) == mixed
    assert fr.curve_digest(mixed) == r["mixed_sha256"]
    assert list(points[0][:2]) == r["first"] and list(points[-1][:2]) == r["last"]
    assert r["absmax"] == old["tiled"]["absmax"] and r["clipped"] == old["tiled"]["clipped"]
    flips = replay_masks(rows, points)
    digest = fr.curve_digest(points)
    times["row_curve_and_masks_s"] = perf_counter() - t

    t = perf_counter()
    q = F(points[0][0] + points[-1][0], 2)
    assert cert["budget"] == str(q) and cert["cap"] == price_tree.limit(data)
    assert cert["reserved"] == 4 * len(cert["proof"]["tree"])
    result = price_tree.verify(rows, base, sorted(steps, key=fr.rate, reverse=True),
                               q, cert["proof"], cert["cap"])
    assert result == cert["check"] and result["status"] == "exact"
    candidate = (result["second"], result["first"], int(cert["proof"]["candidate"], 16))
    mid = midpoint(points, q, candidate, result["before_tick"])
    probes = measurement.probes(rows, mixed, points, r["absmax"], r["clipped"])["probes"]
    assert [p[:2] for p in probes] == r["probes"]
    floor = str(points[-1][1])
    assert [p[2] for p in probes] == [None, str(points[0][1]), str(result["first"]), floor, floor, floor]
    times["row_proof_and_queries_s"] = perf_counter() - t
    history = dict(census=old["expanded"], midpoint=cert["reserved"])
    assert sum(history.values()) <= WORK
    report = dict(stats, tile_pairs=tile_pairs, reserve=reserve, switches=len(steps),
                  points=len(points), curve_sha256=digest, unit=str(unit), history=history,
                  hull_points=len(mixed), hull_sha256=r["mixed_sha256"], mask_flips=flips,
                  probes=len(probes), midpoint=mid)
    return report, points, rows


def streamed(points, choices, offset, slots):
    """Advance a single translated stream per pop. Charge live list and heap entries."""
    if len(points) + len(choices) > slots:
        raise fr.ResourceLimit("heap initialization")
    b, a, tag = points[0]
    heap = [(b+y, a+x, tag+(j << offset), j, 0) for j, (y, x, _) in enumerate(choices)]
    heapify(heap)
    out = []
    peak = len(points) + len(heap)
    while heap:
        b, a, tag, j, k = heappop(heap)
        k += 1
        if k < len(points):
            y, x, t = points[k]
            db, da, _ = choices[j]
            heappush(heap, (y+db, x+da, t+(j << offset), j, k))
        if not out or a < out[-1][1]:
            live = len(points) + len(heap) + len(out) + 1
            if live > slots:
                raise fr.ResourceLimit("heap output")
            peak = max(peak, live)
            out.append((b, a, tag))
    return out, peak


def banks_curve(parts, heap, slots=SLOTS, work=WORK):
    points = [(0, 0, 0)]
    used = peak = materialized = 0
    stages = []
    order = sorted(parts, key=lambda p: (len(p[1]) if heap else -len(p[1]), p[0]))
    for i, choices, off, _ in order:
        poll()
        size = len(points)
        n = size * len(choices)
        bound = size + 2*n
        if used + n > work or (not heap and bound > slots):
            raise fr.ResourceLimit(dict(bank=i, pairs=n, used=used, materialized_slots=bound))
        if heap:
            points, live = streamed(points, choices, off, slots)
        else:
            candidates = [(b+y, a+x, t+(j << off)) for j, (y, x, _) in enumerate(choices)
                          for b, a, t in points]
            candidates.sort()
            out = []
            for p in candidates:
                if not out or p[1] < out[-1][1]:
                    out.append(p)
            live = size + n + len(out)
            points = out
            del candidates
        used += n
        peak = max(peak, live)
        materialized = max(materialized, bound)
        stages.append([i, size, len(choices), len(points)])
    return points, dict(pairs=used, live_peak=peak, materialized_reserve=materialized), stages


def solve_banks(policy, times):
    start = perf_counter()
    root = json.loads(checked("fused/stack.json"))
    packet = json.loads(checked(f"fused/point-{policy}.json"))
    old = root["answers"][policy]
    assert not old["done"] and packet["policy"] == policy
    assert packet["stack"] == stack_point.STACK == PINS["shared/fused/stack.json"]
    unit = F(2) ** root["meta"]["unit"]
    q = fusion.baseline(root) / unit
    assert packet["budget"] == str(q)
    banks = root["banks"]
    parts = fusion.structure(banks, policy)
    tab = stack_point.tables(root, policy)
    assert len(parts) == 96 and [i for b in banks for i in b["ids"]] == list(range(168))
    for bank in banks:
        for _, _, tags in bank["curves"][policy]:
            assert len(tags) == len(bank["ids"])
            assert policy == "separate" or len({arm for arm, mask in tags}) == 1
    mixed = fusion.convex(parts)
    assert mixed == budget.read_points(old, "expected")
    times["bank_setup_and_mean_s"] = perf_counter() - start
    t = perf_counter()
    points, largest, _ = banks_curve(parts, False)
    times["largest_first_s"] = perf_counter() - t
    t = perf_counter()
    other, heap, stages = banks_curve(parts, True, slots=SLOTS-len(points))
    heap["live_with_reference"] = heap["live_peak"] + len(points)
    times["smallest_first_heap_s"] = perf_counter() - t

    t = perf_counter()
    history = old["work"]
    k = len(history["stages"])
    assert stages[:k] == history["stages"] and history["used"] == sum(s*m for _, s, m, _ in stages[:k])
    i, size, m, _ = stages[k]
    assert [i, size*m, size+2*size*m] == history["stop"]
    assert points == other and fr.staircase(points) and fr.hull(points) == mixed
    for j, p in enumerate(points):
        if j % 1024 == 0:
            poll()
        assert fusion.readback(parts, p[2])[0] == p
    digest = fr.curve_digest(points)
    assert fr.curve_digest(other) == digest
    answer = packet["result"]
    proof = stack_point.verify(tab, q, answer, poll)
    assert proof == packet["check"]
    tag = sum(z << part[2] for z, part in zip(answer["witness"], parts, strict=True))
    mid = midpoint(points, q, (answer["second"], answer["first"], tag), proof["strict_upper"])
    times["bank_checks_and_proof_s"] = perf_counter() - t
    report = dict(largest=largest, heap=heap, points=len(points), curve_sha256=digest,
                  unit=str(unit), minimum_second=points[0][0], midpoint=mid,
                  hull_points=len(mixed), hull_sha256=old["mixed_sha256"],
                  history=dict(pairs=history["used"], stop=history["stop"], matched_stages=k))
    return report, points, banks


def penalty(separate, fused, q, unit):
    """Evaluate the left end of every common cell, including the infinite tail."""
    start = max(separate[0][0], fused[0][0])
    assert q >= start
    h = sha256()
    cells = 0
    low = high = middle = None
    while True:
        if cells % 2048 == 0:
            poll()
        a, s = locate(separate, start)
        b, f = locate(fused, start)
        end = min((x for x in (s, f) if x is not None), default=None)
        d = b[1] - a[1]
        h.update(serial([start, end, d, a[2], b[2]]))
        cell = (d, start, end)
        if low is None or d < low[0]:
            low = cell
        if high is None or d > high[0]:
            high = cell
        if start <= q and (end is None or q < end):
            middle = cell
        cells += 1
        if end is None:
            break
        start = end

    def physical(c):
        d, lo, hi = c
        return dict(delta=str(unit*d), left=str(unit*lo), before=None if hi is None else str(unit*hi))

    return dict(cells=cells, cells_sha256=h.hexdigest(), minimum=physical(low), maximum=physical(high),
                midpoint=physical(middle), budget=str(unit*q), tail=physical(cell))


def publish(path, raw):
    """Install complete files only. link fails if the destination already exists."""
    with NamedTemporaryFile(dir=path.parent) as temp:
        temp.write(raw)
        temp.flush()
        os.link(temp.name, path)
    assert path.read_bytes() == raw


def receipt(name, result):
    body = dict(case=name, driver=DRIVER, snapshot=SNAPSHOT, result=result)
    return serial(dict(body, sha256=sha256(serial(body)).hexdigest()))


def read_receipt(folder, name):
    raw = (folder / (name + ".json")).read_bytes()
    result = json.loads(raw)["result"]
    assert raw == receipt(name, result)
    return result


def cache_bytes(points):
    return b"".join(f"{b} {a} {t:x}\n".encode("ascii") for b, a, t in points)


def read_cache(folder, name, record):
    raw = (folder / (name + ".cache")).read_bytes()
    assert sha256(raw).hexdigest() == record["curve_sha256"]
    points = [(int(b), int(a), int(t, 16)) for b, a, t in (s.split() for s in raw.splitlines())]
    assert len(points) == record["points"] and fr.staircase(points)
    return points


def build(name, times):
    if name in fusion.POLICIES:
        return solve_banks(name, times)
    return solve_row(int(name.split("-")[1]), times)


def sweep(folder):
    a, b = (read_receipt(folder, name) for name in fusion.POLICIES)
    separate = read_cache(folder, "separate", a)
    fused = read_cache(folder, "fused", b)
    assert a["unit"] == b["unit"] and a["midpoint"]["budget"] == b["midpoint"]["budget"]
    unit = F(a["unit"])
    result = penalty(separate, fused, F(a["midpoint"]["budget"]), unit)
    assert F(result["midpoint"]["delta"]) == (b["midpoint"]["first"] - a["midpoint"]["first"]) * unit
    return result


def run_case(folder, name):
    poll()
    start = perf_counter()
    path = folder / (name + ".json")
    times = {}
    if path.exists():
        read_receipt(folder, name)
        status = "resumed"
    else:
        if name == "penalty":
            result = sweep(folder)
            times["cache_check_and_sweep_s"] = perf_counter() - start
        else:
            result, points, data = build(name, times)
            t = perf_counter()
            answer = respond(name, "middle", result, points, data)
            unit = F(result["unit"])
            for key in ("first", "second", "before"):
                tick = result["midpoint"][key]
                assert answer[key] == (None if tick is None else str(unit*tick))
            times["midpoint_query_s"] = perf_counter() - t
        t = perf_counter()
        if name in fusion.POLICIES:
            raw = cache_bytes(points)
            assert sha256(raw).hexdigest() == result["curve_sha256"]
            cache = folder / (name + ".cache")
            if cache.exists():
                assert cache.read_bytes() == raw
            else:
                publish(cache, raw)
        publish(path, receipt(name, result))
        assert read_receipt(folder, name) == result
        times["save_check_s"] = perf_counter() - t
        status = "complete"
    print(json.dumps(dict(case=name, status=status, sha256=sha256(path.read_bytes()).hexdigest(),
                          wall_s=perf_counter()-start, peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          **times), sort_keys=True), flush=True)


def query(name, request, folder):
    # Rebuild just the requested curve. No unversioned caches are required.
    record = read_receipt(folder, name)
    result, points, data = build(name, {})
    assert result == record
    return respond(name, request, record, points, data)


def respond(name, request, record, points, data):
    unit = F(record["unit"])
    q = F(record["midpoint"]["budget"]) if request == "middle" else F(request)/unit
    answer = dict(case=name, second_budget=str(q*unit), minimum_second=str(unit*points[0][0]))
    point, end = locate(points, q)
    if point is None:
        return dict(answer, status="infeasible")
    b, a, tag = point
    if name in fusion.POLICIES:
        replay, choices = fusion.readback(fusion.structure(data, name), tag)
        assert replay == point
        answer["actions"] = [[i, arm, hex(mask)] for bank, j in zip(data, choices, strict=True)
                             for i, (arm, mask) in zip(bank["ids"], bank["curves"][name][j][2], strict=True)]
    else:
        assert fr.evaluate(data, tag) == point
        answer["mask_hex"] = format(tag, "x")
    return dict(answer, status="optimal", first=str(unit*a), second=str(unit*b),
                before=None if end is None else str(unit*end))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)
    solve = sub.add_parser("solve", help="produce or resume receipts in a scratch directory")
    solve.add_argument("output", type=Path)
    get = sub.add_parser("query", help="recompute one full curve and return a witnessed hard optimum")
    get.add_argument("case", choices=CASES)
    get.add_argument("second", help="physical rational second SSE, or middle")
    get.add_argument("--receipts", type=Path, default=HERE / "receipts")
    args = ap.parse_args()
    if args.command == "query":
        print(json.dumps(query(args.case, args.second, args.receipts), indent=2))
        return
    args.output.mkdir(exist_ok=True, parents=True)
    print(json.dumps(dict(setup_s=perf_counter()-START, python=sys.version.split()[0], driver=DRIVER)), flush=True)
    for name in CASES + ("penalty",):
        try:
            run_case(args.output, name)
        except fr.ResourceLimit as exc:
            print(json.dumps(dict(case=name, status="unknown", reason=str(exc))), flush=True)
            raise SystemExit(1)


if __name__ == "__main__":
    main()
