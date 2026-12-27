"""Three rotations per bank. Print a receipt or verify the receipt without retiming."""
from collections import defaultdict
from fractions import Fraction as F
import json
import platform
from statistics import median
import sys
from time import perf_counter_ns as clock, process_time_ns as cpu

from affine import (HERE, GRID, KINDS, BUILDERS, METHODS, bank, bank_hash, digest,
                    load, mask_hash, read)

HALF = F(1, 2)


def sources():
    return {s: digest(HERE / s) for s in ("affine.py", "bench.py", "plan.md", "inputs.sha256")}


def contracts(i):
    return KINDS if i % 2 == 0 else KINDS[::-1]


def order(i, ray, r):
    k = (4 * i + ray + r) % len(METHODS)
    return METHODS[k:] + METHODS[:k]


def trial(rows, method):
    start = clock()
    run = BUILDERS[method](rows)
    built = clock()
    single = run(HALF)
    first = clock()
    masks = tuple(run(t) for t in GRID)
    done = clock()
    assert single == masks[128]
    return [method, built - start, first - built, done - first, single, mask_hash(masks)]


def measure():
    records = []
    begin, start = clock(), cpu()
    for i in range(26):
        panel, req = load(i)
        for kind in contracts(i):
            a = clock()
            paths = bank(panel, req, kind)
            preparation = clock() - a
            block = []
            for r in range(3):
                for j, rows in enumerate(paths):
                    runs = [trial(rows, method) for method in order(i, j, r)]
                    assert len(set((s, d) for _, _, _, _, s, d in runs)) == 1
                    block.append(runs)
            records.append([i, kind, bank_hash(paths), preparation, block])
    return dict(cpu_ns=cpu() - start, elapsed_ns=clock() - begin,
                system=platform.system(), machine=platform.machine(),
                python=platform.python_version(), sources=sources(), records=records)


def baseline(rows):
    # Interpolate endpoints instead of applying the timed affine evaluator.
    ends = tuple((a, a + b) for a, b in rows)
    masks = [sum(1 << i for i, (a, c) in enumerate(ends) if a * (256 - j) + c * j > 0)
             for j in range(257)]
    return masks[128], mask_hash(masks)


def stats(by):
    result = {}
    direct = by["direct"]
    for name, times in by.items():
        assert len(times) == len(direct) == 312
        summary = {}
        for k, col in enumerate(("setup", "half", "grid", "setup_half", "setup_grid")):
            vals = [v[k] for v in times]
            ref = [v[k] for v in direct]
            ratios = [x/y for x, y in zip(vals, ref, strict=True)]
            summary[col] = dict(ns=sum(vals), median_ns=median(vals),
                                median_paired_ratio=median(ratios),
                                wins=sum(a < b for a, b in zip(vals, ref, strict=True)))
        extra = sum(a[0] - b[0] for a, b in zip(times, direct, strict=True))
        saved = sum(b[2] - a[2] for a, b in zip(times, direct, strict=True))
        summary["strict_break_even"] = max(1, 1 + extra * len(GRID) // saved) if saved > 0 else None
        result[name] = summary
    return result


def verify():
    data = read(HERE / "times.json")
    assert data["sources"] == sources()
    assert len(data["records"]) == 52
    common = defaultdict(int)
    elapsed = 0
    totals = {k: defaultdict(list) for k in KINDS}
    for pos, (idx, kind, h, prep, block) in enumerate(data["records"]):
        assert idx == pos // 2 and kind == contracts(idx)[pos % 2]
        paths = bank(*load(idx), kind)
        assert h == bank_hash(paths) and len(block) == 12
        assert prep > 0
        common[kind] += prep
        elapsed += prep
        want = [baseline(path) for path in paths]
        for n, runs in enumerate(block):
            r, j = divmod(n, 4)
            assert tuple(z[0] for z in runs) == order(idx, j, r)
            for name, setup, one, grid, mask, digest_grid in runs:
                assert min(setup, one, grid) > 0
                assert (mask, digest_grid) == want[j]
                totals[kind][name].append((setup, one, grid, setup + one, setup + grid))
                elapsed += setup + one + grid
    assert elapsed <= data["elapsed_ns"]
    return dict(methods={k: stats(v) for k, v in totals.items()}, common_ns=common,
                accounting_ns=elapsed, receipt_sha256=digest(HERE / "times.json"),
                **{k: v for k, v in data.items() if k != "records"})


if __name__ == "__main__":
    if sys.argv[1:] == ["--measure"]:
        print(json.dumps(measure(), separators=(",", ":")))
    elif not sys.argv[1:]:
        print(json.dumps(verify(), indent=2, sort_keys=True))
    else:
        raise SystemExit("Use --measure for a new receipt or no arguments to verify times.json")
