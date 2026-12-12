"""Check the charged companion, extra tapes and physical comparisons from the deposit."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path

from report import E, SMALL, align, lines, p95, read


def compare(a, b, split, dense):
    return dict(calls=len(a), dense=dense, short_p95=p95(a), packed_p95=p95(b),
                split_p95=p95(split), margin_p95=p95(split)-p95(b), short_margin_p95=p95(split)-p95(a),
                short_sum=sum(a), packed_sum=sum(b), split_sum=sum(split),
                wins=sum(t < s for t, s in zip(b, split)), ties=sum(t == s for t, s in zip(b, split)),
                worst=min(s-t for s, t in zip(split, b)))


def summarize():
    base = read(E/"summary.json")
    extra = dict(primary={}, redraws={}, lifecycle={}, packets={}, failure_calls=[])
    seeds = set()
    for ci, case in enumerate(SMALL):
        original = lines(E/f"short/{case}.jsonl.gz")
        data = json.loads(gzip.decompress((E/f"packed/{case}.json.gz").read_bytes()))
        assert data["case"] == case and len(original) == len(data["live"]) == 384
        assert [r["offset"] for r in data["extents"]] == [0, 127, 255, 383]
        price = paid = pages = 0
        for step in data["extents"]:
            m = (15937+step["offset"]-64)//128*128
            assert m == step["pool"] and m//128 > pages
            assert step["visible"] == 15937+step["offset"]
            assert step["original_B"] == 33024+512*(m//128)+align(4*(m//128))+32*m
            assert step["segment_B"] % 128 == 0
            price += step["segment_B"]
            assert step["read_B"] == price+128
            paid += (128+int(pages > 0)*128+33024+(m//128-pages)*4608+
                     align(4*(m//128))-4*pages//128*128+step["segment_B"]+128)
            pages = m//128
        assert paid == sum(data["writer"].values())
        saving, joint = [], []
        for t, (r, c) in enumerate(zip(original, data["live"])):
            assert t == c["offset"] == r["offset"]
            for k in ("guard", "checks", "output", "issued", "wire", "tape"):
                assert c[k] == r[k]
            step = max((s for s in data["extents"] if s["offset"] <= t), key=lambda s: s["offset"])
            saving.append(step["original_B"]-step["read_B"])
            assert c["k"] == dict(descriptor=128, alias_directory=128, packets=step["read_B"]-128,
                                  prefix_1=0, prefix_2=r["k"]["prefix_2"], raw_keys=r["k"]["raw_keys"])
            assert c["joint"] == sum(c["k"].values())+r["values"] == r["joint"]-saving[-1]
            assert c["priced"] == r["priced"]-saving[-1] == c["joint"]+align(r["bits"]//8)
            joint.append(c["joint"])
        pair = compare([r["priced"] for r in original], [r["priced"] for r in data["live"]],
                       [r["split"] for r in original], sum(1-r["issued"] for r in original))
        pair["packed_joint_p95"] = p95(joint)
        extra["primary"][case] = pair
        extra["packets"][case] = dict(added_writer_B=paid, added_resident_B=price+128,
                                      min_saving=min(saving), max_saving=max(saving), query_saving=sum(saving))
        for draw in (1, 2):
            tail = f"{case}-{draw}.jsonl.gz"
            short, packed = (lines(E/folder/tail) for folder in ("redraw", "redraw-packed"))
            assert len(short) == len(packed) == len(saving)
            for t, (a, b) in enumerate(zip(short, packed)):
                expected = 4_000_000_000+ci*1_000_000+draw*100_000+15937+t
                assert a.keys() == b.keys()
                for field in a.keys()-{"joint", "priced", "trace"}:
                    assert a[field] == b[field], (tail, t, field)
                assert (a["draw"], a["offset"], a["visible"], a["seed"]) == (draw, t, 15937+t, expected)
                assert expected not in seeds
                seeds.add(expected)
                assert a["guard"] <= .05 and a["bits"] % 64 == 0
                assert a["joint"]-b["joint"] == a["priced"]-b["priced"] == saving[t]
                assert a["priced"]-a["joint"] == align(a["bits"]//8)
                if not a["issued"]:
                    assert a["error"] <= .00541
                    extra["failure_calls"].append([case, draw, t, a["reason"], b["priced"], a["split"]])
            run = compare([r["priced"] for r in short], [r["priced"] for r in packed],
                          [r["split"] for r in short], sum(1-r["issued"] for r in short))
            run.update(error_max=max(r["error"] for r in short), guard_max=max(r["guard"] for r in short),
                       checks=sum(r["checks"] for r in short))
            extra["redraws"][f"{case}-{draw}"] = run
    assert len(seeds) == 2304
    for case, orig in base["lifecycle"].items():
        parts = SMALL[:2] if case == "six_separate" else ([case] if case in SMALL else [])
        costs = [extra["packets"][s] for s in parts]
        plus = sum(s["added_writer_B"] for s in costs)
        cuts = sum(s["query_saving"] for s in costs)
        hist = base["histories"][case]
        save = dict(writer_extra_B=plus, writer_fused_B=orig["writer_fused_B"]+plus,
                    query_incl_source_norm_B=hist["total"]["priced_norm"]-cuts,
                    calls=hist["calls"], dense=hist["dense"], checks=hist["checks"],
                    wins=hist["wins"], norm_B=128*hist["calls"])
        for c in parts:
            old_window = "nested-16384" if c == "nested" else c
            save["wins"] += extra["primary"][c]["wins"]-base["windows"][old_window]["wins"]
        for mode in ("fused", "unfused"):
            save[mode+"_B"] = orig[mode+"_B"]+plus-cuts
            save["split_"+mode+"_B"] = orig["split_"+mode+"_B"]
            save[mode+"_saving_B"] = save["split_"+mode+"_B"]-save[mode+"_B"]
        assert save["writer_fused_B"]+save["query_incl_source_norm_B"] == save["fused_B"]
        if case != "six_separate":
            save["resident_B"] = orig["dyadic_resident_B"]+sum(s["added_resident_B"] for s in costs)
            save["split_resident_B"] = orig["split_resident_B"]
        extra["lifecycle"][case] = save
    return extra


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", type=Path)
    a = ap.parse_args()
    result = summarize()
    if a.write:
        a.write.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")
    else:
        assert result == read(E/"layout.json")
    for group in ("primary", "redraws"):
        for case, r in result[group].items():
            print(case, *(r[k] for k in ("short_p95", "packed_p95", "split_p95", "margin_p95", "wins", "dense")))
    for case, r in result["lifecycle"].items():
        print(case, r["fused_B"], r["split_fused_B"], r["fused_saving_B"], r["wins"])
