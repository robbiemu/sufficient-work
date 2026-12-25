"""Receipt and bit accounting for the fixed side channel. No tensor input."""
import json
import math
from statistics import median

import budget
import mid_report as mid
from shear_report import ROOT, costs, link, pins, read


NAMES = ("uniform7", "uniform8", "tile", "row")
WIDTHS = (50, 54, 57, 66)
SIZES = ("uniform7", "uniform8", "tile", "row", "frontier", "tile_all", "row_all")


def digest(s):
    assert len(s) == 64 and all(i in "0123456789abcdef" for i in s)


def check(row, table, proof, cap):
    sources = dict(row["run"]["sources"])
    for f in ("measure_low_bits.py", "low_bits.py"):
        assert sources.pop(f) == budget.digest(ROOT/f)
    m, k = link(dict(row, run=dict(row["run"], sources=sources)), table, cap)
    assert k % 16 == 0 and row["run"]["table_bytes"] == 65536*3+137*2
    assert 0 < row["run"]["table_s"] < row["run"]["setup_s"]
    assert proof["check"]["status"] == "exact"
    tmask = int(budget.select(table, "tile", "middle")["modes"][0]["mask_hex"], 16)
    rmask = int(proof["proof"]["candidate"], 16)
    assert row["masks"] == {"tile":hex(tmask), "row":hex(rmask)}
    choices = []
    wraps, totals = [], []
    for mode in row["profiles"]:
        items, pop = mode["tags"], mode["exceptions"]
        assert len(items) == len(pop) == m
        rates = []
        for v, x in zip(items, pop):
            assert len(v) == 4 and all(type(j) is int and j >= 0 for j in v)
            assert sum(v)*16 == k and type(x) is int
            assert 3*v[3] <= x-v[1]-2*v[2] <= 16*v[3]
            rates.append(sum(a*b for a,b in zip(v, WIDTHS)))
        choices.append(rates)
        totals.append(list(map(sum, zip(*items))))
        wraps.append(sum(pop))
    assert len(choices) == 2
    both = list(zip(*choices))
    tiles = [tuple(map(sum,zip(*both[i:i+64]))) for i in range(0,m,64)]

    def amount(pairs, mask):
        assert 0 <= mask < (1 << len(pairs))
        return sum(v[(mask >> i) & 1] for i,v in enumerate(pairs))

    bodies = {"uniform7":sum(choices[0]), "uniform8":sum(choices[1]),
              "row":amount(both, rmask), "tile":amount(tiles, tmask),
              "row_all":sum(map(max, both)), "tile_all":sum(map(max,tiles))}
    points = budget.read_points(table["results"]["tiled"], "deterministic")
    bodies["frontier"] = max(amount(tiles, mask) for _,_,mask in points)
    assert (bodies["tile"] <= bodies["frontier"] <= bodies["tile_all"]
            <= bodies["row_all"])
    assert bodies["row"] <= bodies["row_all"]
    raw = m*k//2
    sizes = {key:1+2*m+min(raw,(v+7)//8) for key,v in bodies.items()}
    flags = {key:((v+7)//8 >= raw) for key,v in bodies.items()}
    elapsed = 0.
    for seq, name in enumerate(NAMES):
        e = row["trials"][name]
        assert e["reference_first"] == ((row["pos"]+seq) % 2 == 0)
        assert e["raw"]["bytes"] == raw+2*m and e["raw"]["mode"] == -1
        assert e["charged"]["bytes"] == sizes[name] and e["charged"]["mode"] == int(not flags[name])
        assert e["raw"]["words"] == e["charged"]["words"]
        assert e["assemble_s"] >= 0
        elapsed += e["assemble_s"]
        for how in ("raw", "charged"):
            t = e[how]
            digest(t["wire"])
            digest(t["words"])
            for label in ("pack_s", "unpack_s", "verify_s"):
                assert math.isfinite(t[label]) and t[label] >= 0
                elapsed += t[label]
    assert elapsed <= row["transfer_s"]+1.e-7
    return dict(pos=row["pos"], layer=row["layer"], name=row["name"],
                m=m, k=k, raw=raw+2*m, scalebytes=2*m, activations=table["x_bits"]//8,
                wraps=wraps, totals=totals, bytes=sizes, direct=flags, bodies=bodies,
                points=len(points), checks=row["codes_checked"])


def total(data):
    z = dict(n=len(data), weights=sum(r["m"]*r["k"] for r in data),
             raw=sum(r["raw"] for r in data), scale=sum(r["scalebytes"] for r in data),
             activations=sum(r["activations"] for r in data),
             wraps=[sum(r["wraps"][i] for r in data) for i in range(2)],
             points=sum(r["points"] for r in data), checks=sum(r["checks"] for r in data),
             recipes_with_wraps=[sum(r["wraps"][i]>0 for r in data) for i in range(2)])
    z["methods"] = {}
    for name in SIZES:
        body = [r["bytes"][name]-r["scalebytes"] for r in data]
        fits = {str(q/4):sum(v*32 <= q*r["k"]*r["m"] for v,r in zip(body,data))
                for q in (13,14,15)}
        ratio = [v*8/(r["k"]*r["m"]) for v,r in zip(body,data)]
        z["methods"][name] = dict(bytes=sum(body)+z["scale"], fits=fits,
              raw_fallback=sum(r["direct"][name] for r in data),
              bpc=8*sum(body)/z["weights"] if data else None,
              range=[min(ratio),median(ratio),max(ratio)] if data else None,
              byte_savings=z["raw"]-sum(body)-z["scale"])
    return z


def report():
    logs, cap = pins()
    files = sorted((ROOT/"transfer").glob("lowbits-???.json"))
    receipts = [read(f) for f in files]
    cases = []
    for f, row in zip(files, receipts):
        i = row["pos"]
        assert f.name == f"lowbits-{i:03d}.json"
        table, proof, *_ = mid.get(i, logs)
        case = check(row, table, proof, cap)
        case["receipt"] = budget.digest(f)
        cases.append(case)
    complete = {r["pos"] for r in cases}
    assert len(complete) == len(cases)
    times = costs(receipts, ("read", "encode", "profile", "check", "transfer"))
    times["table_s"] = math.fsum(setup[1] for setup in {
        (r["run"]["setup_s"],r["run"]["table_s"],r["run"]["first"]) for r in receipts})
    trials = [r["trials"][key] for r in receipts for key in NAMES]
    times["assemble_s"] = math.fsum(x["assemble_s"] for x in trials)
    for key in ("raw", "charged"):
        times[key] = {t:math.fsum(x[key][t] for x in trials)
                      for t in ("pack_s", "unpack_s", "verify_s")}
    return dict(scheduled=168, missing=sorted(set(range(168))-complete), times=times,
                summary=total(cases), families={name:total([x for x in cases if x["name"] == name])
                         for name in sorted(set(x["name"] for x in cases))}, rows=cases)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    print(json.dumps(report(), sort_keys=True, indent=2, allow_nan=False))
