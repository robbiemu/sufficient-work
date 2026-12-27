"""Check all scalar comparisons and small guard examples without reading any panels."""
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
import json
from math import isqrt, nextafter
from pathlib import Path
import sys

assert __debug__
ROOT = Path(__file__).resolve().parents[2]
SEL = ROOT / "selection"
sys.path.insert(0, str(ROOT / "probes"))
from checked_screen import Gram
from price_boxes import prices

E, RHO = Q(1, 1024), Q(4, 5)
METHODS = ("entry", "aggregate")
PROXIES, QUERIES = ("head", "attention"), ("single", "average")
CORPORA = ("easy", "challenge", "openbook", "hellaswag")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def upper(x):
    # Ceiling on the receipt grid, checked against the preceding grid point.
    bits = (x.denominator.bit_length() - x.numerator.bit_length() + 1) // 2
    s = 2**(40 + max(bits, 0))
    t = x * s**2
    k = 0 if not t else 1 + isqrt((t.numerator - 1) // t.denominator)
    assert k*k >= t and (k == 0 or (k-1)**2 < t)
    return Q(k, s)


def read_receipts():
    paid = SEL / "results/paid.json"
    receipt = SEL / "results/observations.json.gz"
    assert digest(receipt) == "5c8343074c821b74bd46d0e8fcbd01c26b9c84c797cc3cb709b1a68cdbf41746"
    data = json.loads(gzip.decompress(receipt.read_bytes()))
    assert digest(paid) == data["reference"]
    for name, pin in data["code"].items():
        path, = [ROOT / folder / name for folder in ("selection", "span", "probes")
                 if (ROOT / folder / name).is_file()]
        assert digest(path) == pin
    recorded = {Path(p).name:h for h,p in (line.split() for line in
                (SEL / "primary.sha256").read_text().splitlines())}
    tasks = {f"{c}{i}-{l}" for c,i,l in product(CORPORA, range(8), ("letter", "text"))}
    assert data["inputs"] == {k:recorded[k+".json.gz"] for k in tasks}
    prior = json.loads(paid.read_bytes())
    labels = {f"{t}-{p}-{q}" for t,p,q in product(tasks, PROXIES, QUERIES)}
    assert prior["rows"].keys() == data["rows"].keys() == labels
    return prior, data


def decisions(prior, data):
    counts = Counter()
    margins = {k:{} for k in METHODS}
    for key, row in data["rows"].items():
        old = prior["rows"][key]
        a,b = [set(old[k]) for k in ("head", "full")]
        assert len(old["head"]) == len(old["full"]) == len(a) == len(b) == 16
        assert a | b <= set(range(64)) and len(a & b) == old["actual"]["overlap"]
        assert row["state"] == "checked" and row["baseline"] == old["split"]["box"]
        assert row["good"] == old["good"] == (Q(old["actual"]["cos"]) >= RHO)
        X,Y,Z = map(Q, row["visible"])
        assert min(X,Y) > 0 and X*Y >= Z*Z
        if a == b:
            assert X == Y == Z
        proposal = Q(old["split"]["exact"]["scalar"])
        assert Q(501,1000) <= proposal <= Q(1999,1000)
        bounds = [{k:Q(v) for k,v in rec.items()} for rec in row["bounds"]]
        assert [z["lam"] for z in bounds] == ([1] if proposal == 1 else [proposal,1])
        approvals = row["baseline"] == "guaranteed"
        if approvals:
            assert row["good"] and Q(old["split"]["trial"]) == proposal
            assert float(bounds[0]["source"]) == old["split"]["bound"]
        fixed_charge = set()
        for z in bounds:
            r = z["lam"]
            A = 2 - RHO*(r+1/r)
            charge = z["aggregate"]/E - A*(RHO*(X*r+Y/r) + 2*upper(X*Y))
            assert charge >= 0 and (charge == 0) == (a == b)
            fixed_charge.add(charge)
            assert 0 <= z["center"]-z["source"] <= z["common"]
            assert min(z[k] for k in METHODS) >= 0
            assert (z["source"] > 0) == approvals
            counts["trials"] += 1
            counts["positive"] += approvals
            counts[min(METHODS,key=z.get)] += 1
            assert z["entry"] != z["aggregate"]
        assert len(fixed_charge) == 1
        for k in METHODS:
            values = [z["center"]-z["common"]-z[k] for z in bounds]
            assert row[k] == approvals == (max(values)>0) == (values[-1]>0)
            assert all(v != 0 and (v>0) == approvals for v in values)
            margins[k][key] = max(values)
    print("rows", len(data["rows"]), "trials", counts["trials"], "positive trials", counts["positive"])
    print("smaller fee by trial", *(f"{k} {counts[k]}" for k in METHODS))
    for k,values in margins.items():
        for sign in (1,-1):
            key = min((s for s,v in values.items() if sign*v > 0), key=lambda s:abs(values[s]))
            print(k, "closest best margin", key, f"{float(values[key]):.6f}")


def summaries(prior, data):
    print("stratum n good full split entry aggregate bad missed")
    for (part,start),p,q in product((("all",0),("held",2)), PROXIES, QUERIES):
        group = f"{part}-{p}-{q}"
        labels = [k for k in data["rows"] if k.endswith(f"-{p}-{q}") and
                  int(k.split("-")[0][-1]) >= start]
        rows = [data["rows"][k] for k in labels]
        good = sum(r["good"] for r in rows)
        split = sum(r["baseline"] == "guaranteed" for r in rows)
        full = sum(prior["rows"][k]["core"]["box"] == "guaranteed" for k in labels)
        old = prior["summary"][group]
        assert full == old["core_box"]["guaranteed"] and split == old["split_box"]["guaranteed"]
        assert good == old["good"] and len(rows) == old["n"] == (8-start)*8
        record = dict(n=len(rows), good=good, split=split)
        for k in METHODS:
            yes = sum(r[k] for r in rows)
            record[k] = dict(lost=0, missed=good-yes, pass_count=yes, wrong=0)
        assert record == data["summary"][group]
        print(group, len(rows), good, full, split, *(record[k]["pass_count"] for k in METHODS),
              len(rows)-good, good-split)
    clock = data["clock"]
    for k in sorted(clock):
        print(k, f"{clock[k]:.6f}")
    rest = data["seconds"]-sum(clock.values())
    assert rest > 0
    print("unitemized", f"{rest:.6f}", "total", f"{data['seconds']:.6f}")


def guards():
    a,b = range(16), range(1,17)
    h = Gram([[0]*4]*64, [0]*64, [[0]*4]*4, E)
    assert h.ok
    n = [0,16]+[0]*62
    for r in (nextafter(.5,1.), Q(1,2)+Q(2)**-16000, 2-Q(2)**-16000, nextafter(2.,1.)):
        z = prices(h,n,[0]*4,a,a,(9,9,9),trial=r)
        A = 2-RHO*(Q(r)+1/Q(r))
        assert z["trial"] == Q(r) and all(type(z[k]) is Q for k in METHODS)
        assert z["entry"] == 9*A*A*(1-E) > 0
        assert z["aggregate"] == 9*A*(A-E*(4-A)) < 0
    print("four near-endpoint trials with singular hidden observations")
    z = prices(h,n,[0]*4,a,b,(1,1,1))
    assert z["entry"] == z["aggregate"] == Q(203,1280)
    assert 9*(1-E) > 1+E
    x = 9+E
    assert abs(9-x) < E*x
    try:
        prices(h,n,[0]*4,a,b,(x,)*3)
    except ValueError as err:
        assert "budget" in str(err)
    else:
        raise AssertionError("expected rejection of inconsistent centers")
    print("incompatible centers can pass the guard or be rejected despite feasible aggregate boxes")
    n = [Q(25,4)]+[0]*15+[Q(49,4)]+[0]*47
    for r,base,j,k in ((1,0,666*9,746*9),(1.5,Q(8,45),6034,6434)):
        z = prices(h,n,[0]*4,a,b,(1,4,2),trial=r)
        assert z["entry"] == base-E*j/225 and z["aggregate"] == base-E*k/225
        print("collinear switches", r, z["entry"], z["aggregate"])


if __name__ == "__main__":
    prior, data = read_receipts()
    decisions(prior, data)
    summaries(prior, data)
    guards()
