"""Answer arbitrary hard second budgets using the two verified global curves."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json

import run

HERE = Path(__file__).resolve().parent
FOLDER = HERE/"receipts"
POLICIES = ("separate","fused")


def check_wire(raw,receipt):
    assert sha256(raw).hexdigest()==receipt["curve_sha256"]
    points = [(int(b),int(a),int(t,16)) for b,a,t in (s.split() for s in raw.splitlines())]
    assert run.cache_bytes(points)==raw
    assert len(points)==receipt["points"] and run.fr.staircase(points)
    return points


def save(source):
    for policy in POLICIES:
        raw = (source/(policy+".cache")).read_bytes()
        check_wire(raw,run.read_receipt(FOLDER,policy))
        out = HERE/"tables"/(policy+".txt.gz")
        out.parent.mkdir(exist_ok=True)
        if out.exists():
            assert gzip.decompress(out.read_bytes())==raw
        else:
            with out.open("xb") as f:
                f.write(gzip.compress(raw,compresslevel=6,mtime=0))


class Book:
    def __init__(self):
        stack = json.loads(run.checked("fused/stack.json"))
        self.banks = stack["banks"]
        assert len(self.banks)==96
        assert [i for b in self.banks for i in b["ids"]]==list(range(168))
        self.unit = F(2)**stack["meta"]["unit"]
        self.curves = {}
        self.receipts = {}
        self.middle = run.fusion.baseline(stack)
        for name in POLICIES:
            z = self.receipts[name] = run.read_receipt(FOLDER,name)
            raw = gzip.decompress((HERE/"tables"/(name+".txt.gz")).read_bytes())
            self.curves[name] = check_wire(raw,z)
            assert self.unit==F(z["unit"]) and self.middle==F(z["midpoint"]["budget"])*self.unit

    def query(self,budget):
        x = self.middle if budget=="middle" else F(budget)
        out = {}
        for name in POLICIES:
            out[name] = run.respond(name,str(x),self.receipts[name],self.curves[name],self.banks)
            row = out[name]
            if row["status"]=="optimal":
                assert F(row["second"])<=x and (row["before"] is None or x<F(row["before"]))
                assert [i for i,_,_ in row["actions"]]==list(range(168))
            else:
                assert x<F(row["minimum_second"])
        if all(r["status"]=="optimal" for r in out.values()):
            out["extra_first_loss"] = str(F(out["fused"]["first"])-F(out["separate"]["first"]))
        return out

    def audit(self):
        for name in POLICIES:
            rows = self.curves[name]
            menu = run.fusion.structure(self.banks,name)
            for i,(b,a,tag) in enumerate(rows):
                point,_ = run.fusion.readback(menu,tag)
                assert point==rows[i] and run.locate(rows,b)[0]==point
                prev = run.locate(rows,b-F(1,2))[0]
                assert prev==(rows[i-1] if i else None)
                if i in (0,len(rows)-1):
                    result = self.query(str(self.unit*b))[name]
                    assert F(result["first"])==a*self.unit
            floor = self.unit*rows[0][0]
            assert self.query(str(floor-self.unit))[name]["status"]=="infeasible"
            print(name,len(rows),"points verified, second minimum",floor)
        sweep = run.penalty(*(self.curves[p] for p in POLICIES),self.middle/self.unit,self.unit)
        assert sweep==run.read_receipt(FOLDER,"penalty")
        print("common cells",sweep["cells"])
        for key in ("minimum","midpoint","maximum"):
            x = self.query(sweep[key]["left"])
            assert x["extra_first_loss"]==sweep[key]["delta"]
            print(key,x["extra_first_loss"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("budget",nargs="?",help="rational or decimal second SSE, or middle")
    ap.add_argument("--archive",type=Path,help="import the two cache files from a verified replay")
    ap.add_argument("--audit",action="store_true")
    a = ap.parse_args()
    if a.archive:
        save(a.archive)
    if a.audit:
        Book().audit()
    if a.budget is not None:
        print(json.dumps(Book().query(a.budget),indent=2))
    elif not a.archive and not a.audit:
        ap.error("specify a budget or --audit")


if __name__=="__main__":
    assert __debug__
    main()
