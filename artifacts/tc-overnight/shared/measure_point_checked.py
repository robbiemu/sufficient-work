"""Cover the announced midpoint with one proof tree per stack contract."""
from fractions import Fraction as F
import json
import os
from pathlib import Path
import resource
from time import perf_counter

import budget
import fusion
import stack_point as sp
from night_guard import poll
from measure_fusion import save_json


def main():
    start = perf_counter()
    folder = Path("receipt")
    scripts = Path(__file__).resolve().parent
    root = sp.load(folder)
    for s,h in root["pins"].items():
        assert budget.digest(scripts/s)==h
    target = fusion.baseline(root)/(F(2)**root["meta"]["unit"])
    read_s = perf_counter()-start
    for policy in fusion.POLICIES:
        poll(force=True)
        entry = perf_counter()
        table = sp.tables(root,policy)
        assert sp.RESERVE<=fusion.WORK-root["answers"][policy]["work"]["used"]
        dest = folder/f"point-{policy}.json"
        reserve = dest.with_suffix(".reserve")
        assert not dest.exists()
        save_json(reserve,dict(stack=sp.STACK,solver=budget.digest(scripts/"stack_point.py"),
                              measure=budget.digest(Path(__file__)),boxes=sp.BOXES,charges=sp.RESERVE))
        t = perf_counter()
        result = sp.solve(table,target,poll)
        u = perf_counter()
        check = None
        if result["status"]=="optimal":
            check = sp.verify(table,target,result,poll)
            z = result["counter"]
            n = z["local"]+z["ordered"]+z["finishing"]+check["read"]+(2*z["opened"]+1)*len(table)
            assert n<=result["reserved"]
        v = perf_counter()
        out = dict(policy=policy,read_s=read_s if policy=="separate" else 0,setup_s=t-entry,
                   solve_s=u-t,verify_s=v-u,result=result,check=check,budget=str(target),
                   reserve=budget.digest(reserve),stack=sp.STACK,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        temp = dest.with_suffix(".partial")
        save_json(temp,out)
        assert json.loads(temp.read_bytes())==json.loads(json.dumps(out))
        os.link(temp,dest)
        temp.unlink()
        print(policy,result["status"],result.get("counter"),budget.digest(dest),
              perf_counter()-v,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
