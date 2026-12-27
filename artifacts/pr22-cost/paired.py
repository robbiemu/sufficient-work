"""Run the post-study arithmetic comparison under the original CPU wrapper."""
from time import perf_counter_ns as now, time_ns
START = now()
START_NS = time_ns()

from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import subprocess

from night_guard import poll
if __name__ == "__main__":
    poll(force=True)
from fused import Paired, p
from int_products import Kernels
from cohort import budgets
from sources import Census, MODELS, info
from oracle import hashes, layers, read, write
from study import Guard, compare, Journal, problem, validate
from service import MASK_ONLY, METHODS

PAIRS = {"fused":"bounded_cost", "endpoint":"price_first"}
OPTIONS = tuple(name for name in METHODS if name not in MASK_ONLY) + tuple(PAIRS)
ADDED = ("paired.py","fused.cpp","fused.py","test_fused.py","fused.md","routes.json","build.py")
LIB = "bins/fused.so"
BUILD = Path("receipts/fused-build.json.gz")


def build():
    import build as base
    import test_fused
    assert not BUILD.exists() and not Path(LIB).exists()
    source = validate()
    command = ["g++", *base.SHARED, *base.SOURCES["products"], "scripts/fused.cpp","-o",LIB]
    start = now()
    subprocess.run(command,check=True,timeout=30)
    compiled = now()-start
    test = test_fused.run(LIB,Kernels())
    poll(force=True)
    receipt = dict(source=source, scripts=hashes(ADDED), command=command, compiled_ns=compiled,
                   binary=base.digest(LIB), test=test, elapsed_ns=now()-START)
    write(BUILD,receipt)
    print("joint product checks",test,flush=True)


def schedule(pos,r):
    j = (pos+(r//2)*5)%len(OPTIONS)
    names = OPTIONS[j:]+OPTIONS[:j]
    return names if r%2==0 else names[::-1]


def evaluate(c, layer, engines, ref, old, guard, logs):
    t = now()
    xs, input_ns = c.inputs(layer)
    caches = [{key:{} for key in OPTIONS} for _ in range(4)]
    cache_sizes = [Counter() for _ in range(4)]
    rows = {}
    for pos, (name, (_,bank,m,k)) in enumerate(c.layout.items(), info(c.model,layer)[0]):
        guard()
        w, load = c.weight(layer,name)
        gold = ref["maps"][name]
        assert not gold["cap"] and gold["curve"]
        assert all(v==gold["load"][key] for key,v in load.items() if key!="ns")
        ordinary = budgets(old["maps"][name]["floor"])
        stress = [b+tweak for b,_,_ in gold["curve"] for tweak in (-1,0,1)]
        row = dict(pos=pos,load=load,bounded={},passes=[],stress_count=len(stress))
        for r in range(4):
            trial = []
            for key in schedule(pos,r):
                guard()
                method = PAIRS.get(key,key)
                engine = engines.get(key,engines["direct"])
                cache = caches[r][key]
                run = logs[key].row(pos,r,method,bank,xs[bank],cache,engine,row["bounded"],guard,
                    lambda: compare(method,engine,w,xs[bank],cache,bank,ordinary,c.model=="qwen7",
                                    gold,stress,row["bounded"],Guard()))
                trial.append(dict(run,variant=key))
                cache_sizes[r][key] = max(cache_sizes[r][key],sum(z.nbytes for z in cache.values()))
            row["passes"].append(trial)
        rows[name] = row
        del w
    assert all(set(cache)==set(xs) for rotation in caches for cache in rotation.values())
    return dict(rows=rows,input_ns=input_ns,x_cache=cache_sizes,elapsed_ns=now()-t,
                common_poll_ns=guard.ns, journal_write_ns=sum(g.write_ns for g in logs.values()),
                journal_read_ns=sum(g.read_ns for g in logs.values()),
                resumed=sum(g.resumed for g in logs.values()),
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def trial(args):
    source = validate()
    compiled, hp = read(BUILD)
    assert compiled["source"]==source and compiled["scripts"]==hashes(ADDED)
    assert compiled["binary"]==sha256(Path(LIB).read_bytes()).hexdigest()
    plan = json.loads(Path("scripts/routes.json").read_bytes())
    args.route, args.split = plan[args.model]["route"], "refresh"
    kernel = Kernels()
    engines = dict(direct=p.Engine("bins/products.so",kernel,args.route),
                   fused=Paired(LIB,kernel,args.route),
                   endpoint=Paired(LIB,kernel,args.route,endpoint=True))
    c = Census(args.model,args.split,poll)
    start = now()-START
    root = Path("receipts")/f"paired-{args.model}"
    root.mkdir(exist_ok=True)
    for layer in layers(args.model,"dev"):
        poll(force=True)
        dest = root/f"layer-{layer:02}.json.gz"
        t = now()
        lib, old, pins = problem(args,c,layer,source)
        identity = dict(source=source, capture=c.record,model=args.model,cohort=args.split,layer=layer,
                        route=args.route,paired=hp, **pins)
        if dest.exists():
            z = read(dest)[0]
            assert all(z[k]==v for k,v in identity.items()) and set(z["rows"])==set(c.layout)
            continue
        # The two paired engines reuse existing logical services. Keep
        # journals disjoint even when the method field is identical.
        folder = Path(f"inputs/.paired-{args.model}-{layer}")
        folder.mkdir(exist_ok=True)
        logs = {key:Journal(folder/key,dict(identity,variant=key)) for key in OPTIONS}
        prep = now()-t
        z = evaluate(c,layer,engines,lib,old,Guard(),logs)
        z.update(**identity,startup_ns=start,started_unix_ns=START_NS,audit_setup_ns=prep)
        poll(force=True)
        t = now()
        write(dest,z)
        print("joint",args.model,layer,z["elapsed_ns"],z["peak_kib"],now()-t,
              dest.stat().st_size,now()-START,z["resumed"],flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",choices=(*MODELS,"build"))
    args = parser.parse_args()
    if args.model=="build":
        build()
    else:
        trial(args)
