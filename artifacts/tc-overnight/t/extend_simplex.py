"""Second, separately fixed policy on previously unresolved simplex probes."""
from contextlib import contextmanager
from fractions import Fraction as F
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile

from four_profile import configuration, inspect_rows, HERE4, MODES
from selection import ROOT, digest, file, read, setup
from simplex_pilot import FAMILIES, summary, orders
from theory.query_sweep import maximum, check_max
from theory.optional_bound import threshold


FIRST = "fa468e22c1d31f0b389a0664617b439b070840bfd691d5b546463b8fe38451a4"
PLAN = "068bf11a2181bd1b6cf1762466eb3af32e9ad7c3214380706ded7d67fc6a560e"
SOURCE = ROOT/"t/rank_simplex.cpp"


@contextmanager
def compiled():
    with tempfile.TemporaryDirectory(prefix="sw-simplex-") as dest:
        p = Path(dest)/"rank_simplex"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O2","-Wall","-Wextra",
                        str(SOURCE),"-o",str(p)],check=True)
        yield p


def table(h,f):
    assert sorted(h)==sorted(f)
    return [[a[i] for i in sorted(a)] for a in (h,f)]


def count(tab,w):
    a,b = tab
    return (orders(a,w)^orders(b,w)).bit_count()


def check_weight(tab,q,w,den,d):
    assert sum(w)==den and 16*min(w)>=(4-q)*den and den>0
    assert count(tab,w)==d


def split(program,tab,limit,q):
    assert all(abs(v)<2**76 for a in tab for row in a for v in row)
    payload = " ".join(map(str,[len(tab[0]),limit,q]+[v for a in tab for row in a for v in row]))
    row,tree = subprocess.check_output([str(program)],input=payload,text=True).splitlines()
    answer,*nums = row.split()
    cells,calls,depth,upper,bad,*weights = map(int,nums)
    assert cells==len(tree)<=262143 and calls==4+tree.count("+") and depth<=44
    assert set(tree)<=set(".+x?")
    check_weight(tab,q,weights,1<<48,bad)
    if answer=="pass":
        assert tree.count(".")==tree.count("+")+1 and bad<=upper<=limit
    elif answer=="violation":
        assert bad>limit and tree.endswith("x")
    else:
        assert answer in ("depth","cells")
    return dict(result=answer,visits=cells,evaluations=calls,depth=depth,upper_on_pruned=upper,
                observed=bad,weight=weights,den=1<<48,trace_sha256=sha256(tree.encode()).hexdigest())


def grid8(q):
    for i in range(9):
        for j in range(9-i):
            for k in range(9-i-j):
                yield tuple(8*(4-q)+4*q*x for x in (i,j,k,8-i-j-k))


def extend(program,keys,q,h):
    radius = F(q,4)
    worst,effort = maximum(*keys,(radius,))
    check_max(*keys,worst)
    bad,j,t = worst[radius]
    res = dict(roots=sum(r["roots"] for r in effort),ray=j,ray_t=str(t),ray_high=bad)
    if bad>h:
        return dict(res,status="violation",via="ray")
    tab = table(*keys)
    grid = [(count(tab,w),w) for w in grid8(q)]
    assert len(grid)==165
    d,w = max(grid)
    check_weight(tab,q,w,128,d)
    res.update(grid_high=d,grid_w=w)
    if d>h:
        return dict(res,status="violation",via="grid")
    cert = split(program,tab,h,q)
    result = cert["result"]
    return dict(res,status="unknown" if result in ("cells","depth") else result,via="split",split=cert)


def charge(rows,key,policy):
    total = {k:0 for k in ("extra_rows","roots","grid","calls","visits","extensions")}
    for row in rows:
        tests = row["tests"][key]
        for r in (tests[-1:] if policy=="audit" else tests[:1] if policy=="fixed" else tests[:-1]):
            extra = r.get("extra")
            if extra:
                total["extensions"] += 1
                total["extra_rows"] += r["m"]
                total["roots"] += extra["roots"]
                total["grid"] += 165*("grid_high" in extra)
                total["calls"] += extra.get("split",{}).get("evaluations",0)
                total["visits"] += extra.get("split",{}).get("visits",0)
            if r["status"]=="pass":
                break
    return total


def study(program):
    assert digest(ROOT/"plans/simplex-extension.md")==PLAN
    prev = ROOT/"reports/simplex.json"
    assert digest(prev)==FIRST
    before = read(prev)
    items = setup()
    permutations = configuration(items)
    revised = before["tasks"]
    corrections = []
    for i,row in enumerate(revised):
        src,req = file("final",i), HERE4/f"four-{i:02d}.json"
        assert digest(src)==row["canonical"] and digest(req)==row["request"]
        panel,data = read(src),read(req)
        assert row["subject"]==panel["subject"]==data["subject"]==items["final"][i]
        ids = permutations["indices"][row["subject"]]
        for key,q in FAMILIES.items():
            for r in row["tests"][key]:
                if r["status"]!="unknown":
                    continue
                m = r["m"]
                assert r["limit"]==threshold(m)
                keys = [inspect_rows(panel,data,ids[:m],k) for k in MODES]
                extra = extend(program,keys,q,r["limit"])
                r.update(status=extra["status"],extra=extra)
                corrections.append(dict(i=i,m=m,key=key,**extra))
    total = {key:{p:dict(summary(revised,key,p),extra=charge(revised,key,p))
                  for p in ("fixed","optional","audit")} for key in FAMILIES}
    return dict(input=FIRST,plan=PLAN,source=digest(SOURCE),changes=corrections,results=total)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    with compiled() as program:
        print(json.dumps(study(program),sort_keys=True,indent=1))
