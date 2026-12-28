"""Development layers only. Compare exact digit routes, Gram shapes and one-shot search."""
from time import perf_counter_ns as now
START = now()
from pathlib import Path
import argparse
import resource
import numpy as np
from night_guard import poll
poll(force=True)

from cohort import budgets
from oracle import layers, path_for, read, write, hashes, validate_reference
from sources import MODELS, Census
from int_products import Kernels
from products import Engine
from study import validate
from service import Service
import decisions as d
import dyadic


def explicit(w, qs, x, y, clock):
    # Task-specific XX', X Y' and YY'. Reuse the two contractions with w.
    ans = []
    for j in (0, 32):
        a, b = x[j:j+32], y[j:j+32]
        start = now()
        gram, cross, decoded = a.T @ a, a.T @ b, b.T @ b
        clock["gram_form"] += now()-start
        start = now()
        base = ((w @ gram)*w).sum(1)
        mix = w @ cross
        ans.append([base - 2*(mix*q).sum(1) + ((q @ decoded)*q).sum(1) for q in qs])
        clock["gram_apply"] += now()-start
        del gram, cross, decoded
    return np.array(ans)


def factored(w, qs, x, y, clock):
    raw = w @ x.T
    return np.array([((raw - q @ y.T)**2).reshape(len(w),2,32).sum(2) for q in qs]).transpose(2,0,1)


def gram_check(w, x):
    t = now()
    w, x = (a.astype(np.float64) for a in (w,x))

    def real(a, maxcode, divisor):
        word, step, _ = dyadic.quantize(a,maxcode,divisor)
        return word.astype(float)*np.ldexp(step.astype(float), -24)[:,None]

    args = w, [real(w,7,d) for d in (7,8)], x, real(x,127,127)
    result = dict(setup=now()-t, shape=w.shape, pairs=[])
    for funcs in ((explicit,factored),(factored,explicit)):
        values, times = {}, dict(gram_form=0, gram_apply=0)
        for fn in funcs:
            poll()
            begin = now()
            values[fn] = fn(*args, times)
            times[fn.__name__] = now()-begin
        assert np.allclose(values[explicit],values[factored],rtol=1e-7,atol=1e-8)
        times["max_difference"] = float(np.max(np.abs(values[explicit]-values[factored])))
        result["pairs"].append(times)
    return result


def run(model):
    source = validate()
    source["pilot"] = hashes(["pilot.py"])["pilot.py"]
    c = Census(model,"prior",poll)
    first = layers(model,"dev")
    engines = {route:Engine("bins/products.so",Kernels(),route) for route in ("compact","repair")}
    for i in first:
        dest = Path(f"receipts/pilot-{model}-{i}.json.gz")
        gold, receipt = read(path_for(model,"prior",i))
        validate_reference(gold, c, i)
        identity = dict(layer=i, model=model, source=source, oracle=receipt, capture=c.record)
        if dest.exists():
            old = read(dest)[0]
            assert all(old[k] == v for k, v in identity.items())
            assert set(old["rows"]) == set(c.layout)
            continue
        poll(force=True)
        record = dict(rows={}, **identity)
        xs, record["acquisition_ns"] = c.inputs(i)
        caches = {(j,name):{} for j in range(2) for name in engines}
        for pos,(name,(_,group,m,k)) in enumerate(c.layout.items()):
            weight, load = c.weight(i,name)
            truth = gold["maps"][name]
            assert all(truth["load"][k] == v for k,v in load.items() if k != "ns")
            if truth["cap"] is not None:
                record["rows"][name] = {"cap": truth["cap"], "load": load}
                del weight
                continue
            b = budgets(truth["floor"])[0]
            answer = d.exact_reply(truth["curve"], b)
            row = dict(load=load, trials=[])
            table = truth["table"]
            for j in range(2):
                times = {}
                for mode in list(engines)[::(-1)**(pos+j)]:
                    poll()
                    t0 = now()
                    reader = Service("direct",engines[mode],weight,xs[group],
                                     caches[j,mode],group,poll,model=="qwen7")
                    data = reader.ask(b)
                    total = now()-t0
                    assert reader.curve == list(map(tuple,truth["curve"]))
                    assert data and d.exact_reply(reader.curve,b) == answer
                    calls = reader.calls[0]["pieces"]
                    times[mode] = dict(total=total, solve=reader.ns["solve_verify"],
                                       routes=[x["route"] for x in calls])
                    del reader
                for limited in (True,False) if j == 0 else (False,True):
                    t = now()
                    for _ in range(16):
                        curve = d.exact_curve(table,ceiling=b if limited else None)
                        if curve:
                            d.checked(curve, table)
                        out = d.exact_reply(curve,b)
                        assert out == answer
                    times["one" if limited else "full"] = now()-t
                row["trials"].append(times)
            if i == first[0] and name == ("dense" if model == "pythia" else "k_proj"):
                record["gram"] = gram_check(weight,xs[group])
            record["rows"][name] = row
            del weight
        record.update(peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      elapsed=now()-START)
        write(dest,record)
        print("pilot",model,i,record["elapsed"]/1e9,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",choices=MODELS)
    run(parser.parse_args().model)
