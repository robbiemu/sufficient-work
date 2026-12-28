"""Cross-check the two syntheses from repository records and saved numerical receipts."""
from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from json import loads
from math import comb, factorial
from pathlib import Path
import re


if not __debug__:
    raise RuntimeError("Enable assertions")

X = Path("artifacts/tc-followup")
Y = Path("artifacts/tc-overnight")


def read(path):
    raw = path.read_bytes()
    return loads(decompress(raw) if path.suffix == ".gz" else raw)


def records():
    links = pins = fragments = 0
    for name in ("closure.md", "review-response.md"):
        doc = X / "reports" / name
        for link in re.findall(r"\]\(([^)]+)\)", doc.read_text()):
            if link.startswith("https://") or link == "../README.md":
                continue
            path, _, anchor = link.partition("#")
            target = doc.parent / path
            assert target.is_file(), target
            links += 1
            if anchor:
                titles = re.findall(r"^#{1,6} (.+)$", target.read_text(), re.M)
                assert anchor in {re.sub("[^a-z0-9 -]", "", t.lower()).replace(" ", "-")
                                  for t in titles}, link
                fragments += 1
    for question, result in (("b5b93d2d", "61acb62a"), ("6a4393e6", "631be862"),
                             ("c6996cc8", "07691b9e"), ("8d2dccc7", "1a48d32c")):
        q, r = [next(Path("records").glob(prefix + "-*.md")) for prefix in (question, result)]
        body = r.read_text()
        assert f'question: "{q.stem}"' in body
        for a in loads(re.search(r"^artifacts: (.+)$", body, re.M)[1]):
            assert sha256(Path(a["path"]).read_bytes()).hexdigest() == a["sha256"]
            pins += 1
    revision = next(Path("records").glob("0585605a-*.md"))
    assert f'supersedes: "{q.stem}"' in revision.read_text() and revision.stem in body
    print("Local links checked, fragments, archived result pins", links, fragments, pins)


def affine():
    audit = read(X / "affine/audit.json")
    paths = audit["paths"]
    assert len(paths) == 104 and all(p["width_lower_ticks"] > 0 for p in paths)
    switches = [p["switched"] for p in paths]
    assert max(switches) == 56 and 71 * len(paths) + 6 * sum(switches) == 21796
    for method in audit["methods"].values():
        assert (method["setup_reads_sparse"], method["grid_sparse"], method["grid_sorted"]) == (
            22370, 117494, 160540)
    s = audit["categories"]
    assert s["original"]["requests"] == 31440 and s["grid"]["changed"] == 0
    assert s["normalized_roots"]["changed"] == s["original"]["changed"] == 1165
    w = read(X / "affine/simplex.json")
    rank = [{i: j for j, i in enumerate(w[k])} for k in ("full", "head")]
    counts = [sum((rank[0][i] < rank[0][j]) != (rank[1][i] < rank[1][j])
                  for i, j in combinations(w["draw"][:n], 2)) for n in (56, 60, 64)]
    assert counts == [184, 208, 223]
    for kind in ("normalized", "raw"):
        starts, grids = Counter(), Counter()
        for _, mode, _, _, trials in read(X / "affine/times.json")["records"]:
            if mode != kind:
                continue
            for trial in trials:
                one = {name: a + b for name, a, b, *_ in trial}
                assert all(one["direct"] < t for name, t in one.items() if name != "direct")
                for name, setup, _, grid, *_ in trial:
                    starts[name] += setup
                    grids[name] += grid
        leaders = [min(starts, key=lambda k: 257 * starts[k] + n * grids[k]) for n in range(1, 258)]
        change = 43 if kind == "normalized" else 42
        assert leaders == ["direct"] * 8 + ["trits"] * (change - 9) + ["numeric"] * (258 - change)
        print(kind, "pooled leaders first direct, then endpoint trits at 9, cache at", change)


def selection():
    d = read(X / "cutoff/masks.json.gz")
    assert d["thresholds"] == [1, -1, 0, 2] and d["subsets"][0] == [64]
    truth = {(b["group"], b["task"]): b["rows"][0]["truth"][0]
             for b in d["banks"] if b["name"] == "suffix"}
    work, excess = Counter(), Counter()
    for panel in read(X / "progressive/paths.json.gz"):
        g, depth, row = panel["group"], panel["layers"], panel["batch"][0]
        positive = truth.pop((g, panel["task"]))
        masks, start = row["plain"][0], row["eligible"][0]
        assert all(m.bit_count() == 64 for m in row["plain"][2])
        assert all(m & positive == positive for m in masks)
        open_rows = [m.bit_count() for m in masks]
        assert open_rows[-1] < 64
        single = 64 * start + depth * open_rows[start]
        excess[g] += single - 64 * depth
        work.update(queries=depth, full=open_rows[-1], positive=positive.bit_count(),
                    saved=64-open_rows[-1], direct=depth*64, resume=sum(open_rows), single=single,
                    restart=sum(n * j for j, n in enumerate([64] + open_rows) if j >= start))
    assert not truth and work == dict(queries=744, full=1080, positive=912, saved=5576,
                                      direct=47616, resume=28196, single=37158, restart=50464)
    assert +excess == {"extra": 82}
    print("First queries", *(f"{k}={v}" for k, v in work.items()))
    for r, b, i, steps in ((5, 31, 9, 100), (1, 62, 16, 6)):
        def misses(s, t):
            return F(comb(16-s, r), comb(16, r)), F(comb(48-t, r), comb(48, r))
        x, y = misses(i, b-i)
        a = min(sum(misses(s, b-1-s)) for s in range(max(0, b-49), 17))
        assert x+y-x*y < F(1, 20) < (1-F(1, steps))*a-a*a/4
    count = Counter()
    for panel in read(X / "span/qwen-rays.json.gz")["data"]:
        labels = read(X / f"span/regions/box-{panel['idx']:02}.json.gz")["rows"]
        assert labels.keys() == panel["records"].keys()
        for key, row in panel["records"].items():
            span = row["tests"]["span_residual"]
            assert labels[key]["status"] in ("pass", "adverse")
            passed = labels[key]["status"] == "pass"
            assert span == labels[key]["span"] and (not span or passed and row["good"])
            count.update(pairs=1, span=span, new=span and not row["measured"],
                         union=row["tests"]["union"], robust=passed, missed=not row["good"])
    assert count == dict(pairs=2040, span=789, new=735, union=815, robust=793, missed=310)
    print("Pairs, span, newly measured span, union, robust, missed", *count.values())


def calibration():
    banks, limits = {}, Counter()
    packet = read(Y / "reports/pack.json")["records"]
    for p in packet:
        assert banks.setdefault(p["bank"], p["raw"]) == p["raw"]
        limits[p["bank"]] += p["bound"]
    assert len(packet) == 168 and len(banks) == 96 and all(limits[k] < banks[k] for k in banks)
    assert sum(banks.values()) == 23199744 and sum(p["sketch"] for p in packet) == 115420
    assert 2 * (1038 + 488 * 76) + (factorial(76)-1).bit_length() == 76622
    assert 2 * (1046 + (32*4864-1).bit_length() + 20 + 76*(517+20)) == 83792
    clip = read(X / "calibration/report.json")
    maps = clip["all"]["maps"]
    assert [sum(m[k] for m in maps) for k in ("nonzero", "interactions", "errors", "masks")] == [
        38016, 38016, 15120, 21504]
    assert Counter("gain" if m["better"] else "floor" if m["entry_gain"] else "same"
                   for m in maps) == {"gain": 163, "floor": 2, "same": 3}
    methods = clip["comparison"]["time"]["methods"]
    assert methods["guard"]["actual"] == {"dense": 308}
    assert methods["guard"]["combined"] > methods["dense"]["combined"]
    clocks = read(X / "calibration/repair_summary.json")["results"]["comparison"]["all"]
    dense, repair = [clocks[m]["seconds"]["combined"] for m in ("compact", "repair")]
    assert round(100 * (1-repair/dense), 2) == 8.25
    print("Resident compact and guarded seconds", round(dense, 6), round(repair, 6))


def frontiers():
    def receipt(name):
        return read(X / f"frontier/receipts/{name}.json")["result"]
    points, beyond = 0, []
    for p in read(Y / "reports/census.json")["projections"]:
        if p["row"]["completed"]:
            continue
        i = p["pos"]
        run = receipt(f"row-{i}")
        points += run["points"]
        assert p["row"]["expanded"] + run["pairs_with_tile"] - run["tile_pairs"] > 50000000
        old = read(Y / f"shared/midpoints/midpoint-{i}.json")["check"]
        new, tick = run["midpoint"], F(run["unit"])
        rounded = round(F(new["budget"]) * tick, 6) / tick
        assert old["first"] == new["first"] and new["second"] <= rounded < new["before"]
        if rounded >= old["before_tick"]:
            beyond.append(i)
    assert (points, beyond) == (784791, [158, 165])
    assert [receipt(k)["points"] for k in ("separate", "fused")] == [29974, 29650]
    limits = [float(F(receipt("penalty")[k]["delta"])) for k in ("minimum", "maximum")]
    assert [round(v, 5) for v in limits] == [20.96446, 178.76635]
    print("Additional row points, rounded requests past old bounds, penalty endpoints",
          points, beyond, *limits)


if __name__ == "__main__":
    records()
    affine()
    selection()
    calibration()
    frontiers()
