"""Reconstruct every charged short-window comparison. Standard library only."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

E = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]/"evidence"
D = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/evidence")
# Cold packet lengths, excluding directory, independently recovered by wire.py.
COLD = {"pg19-16384": 549504, "ruler-16384": 548736, "nested": 548992}
SEEDS, TAPES = set(), set()


def lines(path):
    with gzip.open(path) as f:
        return [json.loads(row) for row in f]


def source(bits):
    assert bits >= 0 and bits % 64 == 0
    return 128*((bits+1023)//1024)


def layout(case, data):
    # The first segment has 124 pages, followed by three one-page raw tails.
    cold = COLD[case]
    for j, row in enumerate(data["extents"]):
        t = (0, 127, 255, 383)[j]
        assert (row["offset"], row["visible"], row["pool"]) == (t, 15937+t, 128*(124+j))
        assert row["coded"] == int(j == 0)
        assert row["segment_B"] == (4608 if j else cold)
        assert row["read_B"] == 128+cold+4608*j
        assert row["original_B"] == 33024 + (124+j)*4608 + 512
    assert len(data["extents"]) == 4
    # Four radius lines cold. The final line is reread for each new segment.
    writer = dict(source_descriptor_B=512, alias_directory_read_B=384, base_read_B=4*33024,
                  first_read_B=127*4096, rail_read_B=127*512, ball_read_B=7*128,
                  segment_write_B=cold+3*4608, alias_directory_write_B=512)
    assert data["writer"] == writer
    return sum(writer.values())


def pairs(case, ci, draw, a, b):
    assert len(a) == len(b) == 384
    for t, (x, y) in enumerate(zip(a, b)):
        n = 15937+t
        pages = (n-64)//128
        packets = COLD[case] + (pages-124)*4608
        assert x["offset"] == y["offset"] == t
        for name in ("guard", "checks", "output", "issued", "tape"):
            assert x[name] == y[name]
        assert 0 <= y["guard"] <= .05 and 4 <= y["checks"] <= 20
        assert x["priced"]-x["joint"] == y["priced"]-y["joint"] == source(x["bits"])
        assert x["joint"]-y["joint"] == 33024+512+4608*pages-packets-128
        assert y["joint"] % 128 == x["split"] % 128 == 0
        if not draw:
            assert y["wire"] == x["wire"] and x["norm"] == 128
            terms = dict(alias_directory=128, descriptor=128, packets=packets, prefix_1=0,
                         prefix_2=x["k"]["prefix_2"], raw_keys=x["k"]["raw_keys"])
            assert terms == y["k"] and y["joint"] == sum(terms.values())+x["values"]
        else:
            seed = 4_000_000_000+ci*1_000_000+draw*100_000+n
            assert x.keys() == y.keys()
            assert {name for name in x if x[name] != y[name]} == {"joint", "priced", "trace"}
            assert (x["seed"], x["draw"], x["visible"]) == (seed, draw, n)
            assert seed not in SEEDS and x["tape"] not in TAPES
            SEEDS.add(seed)
            TAPES.add(x["tape"])
            assert x["checks"] == sum(5 if j is None else 1+j for j in x["stops"])
            assert x["issued"] == (None not in x["stops"])
            assert x["reason"] == (None if x["issued"] else "grid exhaustion")
            if not x["issued"]:
                assert x["error"] <= .00541
                remaining = y["joint"]-512*n-256-packets
                assert 0 <= remaining <= 4096*pages and remaining % 128 == 0
    prices = [r["priced"] for r in b]
    split = [r["split"] for r in a]
    p95 = [sorted(xs)[364] for xs in ([r["priced"] for r in a], prices, split)]
    assert p95[1] < p95[2]
    assert (p95[0] > p95[2]) == (case == "pg19-16384" and draw == 1)
    if p95[0] > p95[2]:
        assert p95[0]-p95[2] == 2560 and p95[2]-p95[1] == 52736
    wins = sum(x < y for x, y in zip(prices, split))
    dense = [r["offset"] for r in b if not r["issued"]]
    print(case, draw, "p95", *p95, "wins", wins, "dense", dense, "checks", sum(r["checks"] for r in a))
    return sum(prices)+384*128, sum(split)+384*128


def history(case, price, control, writer):
    n = 1152 if case == "nested" else 384
    stem = f"{case}-0-{n}"
    info = json.loads((D/"walk"/(stem+".json")).read_bytes())
    base = lines(D/"walk"/(stem+".jsonl.gz"))
    ordered = [r for t in range(0, n, 384) for r in lines(D/"source"/f"{case}-source-{t}-{t+384}.jsonl.gz")]
    assert len(ordered) == len(base) == n
    for b, d in zip(base, ordered):
        if b["visible"] >= 16384:
            price += b["joint_B"] + source(d["deferred_bits"]) + b["norm_B"]
            control += b["split_joint_B"] + b["split_norm_B"]
    saving = control+info["split"]["fused_B"]-price-writer-info["dyadic"]["fused_B"]
    print(case, "added writer", writer, "fused saving", saving)
    return saving


def main():
    revisions = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    assert len(revisions) == 23
    for line in revisions:
        digest, name = line.split("  ", 1)
        assert sha256((E.parent/name).read_bytes()).hexdigest() == digest, name
    sums = {}
    for ci, case in enumerate(COLD):
        data = json.loads(gzip.decompress((E/f"packed/{case}.json.gz").read_bytes()))
        assert data["case"] == case
        writer = layout(case, data)
        cost, split = pairs(case, ci, 0, lines(E/f"short/{case}.jsonl.gz"), data["live"])
        sums[case] = history(case, cost, split, writer)
        for draw in (1, 2):
            rows = [lines(E/name/f"{case}-{draw}.jsonl.gz") for name in ("redraw", "redraw-packed")]
            pairs(case, ci, draw, *rows)
            if case == "ruler-16384" and draw == 1:
                witness = Path(__file__).with_name("ruler-16384-1-328-329.jsonl")
                assert rows[1][328] == json.loads(witness.read_bytes())
                assert data["live"][328]["issued"] and not rows[1][328]["issued"]
    assert len(SEEDS) == len(TAPES) == 2304
    for name in ("pg19", "ruler"):
        for length in (32768, 65536):
            key = f"{name}-{length}"
            sums[key] = history(key, 0, 0, 0)
    assert sums.pop("nested") == 187596928
    assert sum(sums.values()) == 391342848
    print("six separate", sum(sums.values()))


if __name__ == "__main__":
    main()
