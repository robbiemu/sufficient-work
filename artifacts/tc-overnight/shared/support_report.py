"""Check the follow-up suffix receipts and make the exclusions explicit.

No factors are stored here. Exact elimination on the raw inputs is a separate check.
"""
from fractions import Fraction
import json
import math

from budget import digest, load
from shear_report import ROOT, MODULI, TOTAL, prime_minor, unique, sparse, read


BASE = ROOT/"shears"


def check_times(driver, fields):
    name = BASE/(driver+".json")
    d = read(name)
    assert d["code"] == digest(ROOT/(driver+".py"))
    ref = read(BASE/"shear-thin-000.json")["run"]
    assert d["activation"] == ref["activation"] and d["sources"] == ref["sources"]
    for key,value in d["run"].items():
        if not key.endswith("_s"):
            assert value == ref[key]
    assert 0 < d["peak_kib"] < 8388608
    times = {}
    for key in ("read","encode","check",*fields):
        samples = [r[key+"_s"] for r in d["results"]]
        assert all(math.isfinite(x) and x >= 0 for x in samples)
        times[key] = math.fsum(samples)
    assert all(sum(r[k+"_s"] for k in times) <= r["all_s"]+1e-6 for r in d["results"])
    assert d["wall_s"] >= d["setup_s"]+math.fsum(r["all_s"] for r in d["results"])
    return d, dict(times,wall=d["wall_s"],setup=d["setup_s"],peak_kib=d["peak_kib"],
                   sha256=digest(name))


def wider(w,m,k,s):
    n = (m+s-1)//s
    assert (w["left"],w["right"],w["rank"]) == (n,k-n,s)
    assert all(1 <= dim <= 8192 for dim in (m,k)) and 64+s <= k-n
    failed = w["failures"]
    assert [p for p,_ in failed] == list(MODULI[:len(failed)])
    if not w["certified"]:
        assert len(failed) == 3
        return None
    p = MODULI[len(failed)]
    assert w["prime"] == p
    frame = w["frame"]
    unique(frame["keep"],64)
    prime_minor(dict(frame,p=p),k-n)
    assert len(frame["pivots"]) == len(frame["keep"])
    assert frame["free"] == sorted(set(range(k-n))-set(frame["pivots"]))
    assert len(frame["free"]) >= s
    r = w["response"]
    assert r["block"] == 384 and len(r["pivots"]) == math.ceil(m/384)
    assert all(0 < z < p for z in r["pivots"])
    assert math.prod(r["pivots"]) % p == r["det"] != 0
    assert len(bytes.fromhex(r["residue_sha256"])) == 32
    return r["det"]


def study():
    d, costs1 = check_times("deficiency",("basis","response"))
    o, costs2 = check_times("obstruction",("fixed","wider"))
    assert o["previous"] == costs1["sha256"]
    assert d["checked"] == dict(tile=168,thin=168) and o["checked"] == TOTAL
    old = {}
    for phase in ("tile","thin"):
        expected = []
        for i in range(TOTAL):
            p = BASE/f"shear-{phase}-{i:03d}.json"
            r = read(p)
            assert r["pos"] == i and r["phase"] == phase
            if not r["sparse"]["certified"]:
                old[p.name] = r
                expected.append(i)
        assert expected == d["failures"][phase]

    tests = sorted(k for k,r in old.items() if all(t=="activation minor"
                   for _,t in r["sparse"]["failed"]))
    assert sorted(r["source"] for r in d["results"]) == tests
    fixed_span = []
    for r in d["results"]:
        src = r["source"]
        rec = old[src]
        assert r["pos"] == rec["pos"] and r["parent"] == digest(BASE/src)
        f = r["frame"]
        s = r["sparse"]["s"]
        unique(f["basis"],64)
        unique(f["pivots"],64+s)
        assert f["rank"] == len(f["basis"]) == len(f["pivots"])
        assert f["rank"] <= f["nonzero_distinct"] <= f["columns"] == 64
        assert len(bytes.fromhex(f["echelon"])) == 32
        m,k,*_ = load(r["pos"])["costs"]["sizes"]
        w = 64 if rec["phase"] == "tile" else 1
        res = sparse(r,m,k,w)
        if "prime" in res:
            assert r["sparse"]["frame"]["keep"] == f["basis"]
        fixed_span.append(dict(pos=r["pos"],phase=rec["phase"],dim=f["rank"],
                               distinct=f["nonzero_distinct"],**res))
        rec["sparse"] = r["sparse"]

    response = sorted(k for k,r in old.items() if r["phase"]=="thin" and
                      not r["sparse"]["certified"] and
                      any(t=="response pivot" for p,t in r["sparse"]["failed"]))
    assert [r["source"] for r in o["results"]] == response
    rows = []
    for r in o["results"]:
        src = r["source"]
        rec = old[src]
        assert r["pos"] == rec["pos"] and r["parent"] == digest(BASE/src)
        m,k,*_ = load(r["pos"])["costs"]["sizes"]
        s = rec["sparse"]["s"]
        z = r["fixed"]
        for key in ("zero_left","zero_delta","in_span","blocked"):
            unique(z[key],m)
        assert z["blocked"] == sorted(set(z["zero_left"]+z["zero_delta"]+z["in_span"]))
        assert len(z["in_span"]) <= z["exact_tests"] <= m-len(z["zero_delta"])
        if z["screen"]:
            prime_minor(z["screen"],64+s)
        row = dict(pos=r["pos"], name=rec["name"], layer=rec["layer"], rank=s,
                   zero_left=len(z["zero_left"]),zero_delta=len(z["zero_delta"]),
                   in_span=len(z["in_span"]),blocked=len(z["blocked"]),
                   larger=wider(r["wider"],m,k,s))
        if z["blocked"]:
            i = z["blocked"][0]
            bit = int(Fraction(z["twice_constant"]) < 0)
            assert (i,bit,hex(0 if bit else 1 << i)) == (z["first"],z["bit"],z["excluded_mask"])
            row.update(first=i,bit=bit,excluded=z["excluded_mask"])
        rows.append(row)
    yes = sum(r["phase"]=="thin" and r["sparse"]["certified"] for r in old.values())
    return dict(original=d["failures"], span=fixed_span, inconclusive=len(response), rows=rows,
                original_no=sum(bool(r["blocked"]) for r in rows),
                original_yes=TOTAL-len(d["failures"]["thin"])+yes,
                total_blocked=sum(r["blocked"] for r in rows),
                wider_succeeds=sum(r["larger"] is not None for r in rows),
                costs=dict(deficiency=costs1,obstruction=costs2))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    print(json.dumps(study(),indent=2,sort_keys=True,allow_nan=False))
