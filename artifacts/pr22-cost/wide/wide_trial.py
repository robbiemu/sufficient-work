"""Retrospective 7B comparison with checked recutting and measured disposal."""
from time import perf_counter_ns as now, time_ns
START, WALL = now(), time_ns()

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import resource
from types import SimpleNamespace
import weakref

from night_guard import poll
if __name__=="__main__":
    poll(force=True)
import numpy as np
from norm_split import CheckedEngine
from wide_rules import EXTRA, OPTIONS, rule, schedule
from study import (Guard, Journal, measure, desired, undo, check_cells, problem, validate,
                   Kernels, pin)
from cohort import budgets
import decisions as d
from oracle import layers, hashes, write, read
from sources import info, Census

TARGET = Path("receipts/width-qwen7-refresh")
CHECK = TARGET/"activation-check.json.gz"


def raw_owners(sources):
    refs = []
    for item in sources:
        while isinstance(item,np.ndarray):
            refs.append(weakref.ref(item))
            item = item.base
    return refs


def watch(sources):
    """Observe released Python owners and array objects without retaining them."""
    refs = []
    for part in sources:
        refs.append(weakref.ref(part))
        refs.extend(weakref.ref(obj) for key,obj in vars(part).items()
                    if isinstance(obj,np.ndarray) and key!="raw")
    return refs


def visit(key,engine,w,x,cache,bank,asks,gold,saved):
    guard, context = Guard(), {}
    t = now()
    method = rule(key,w.shape[1])
    dispatch = now()-t
    try:
        service, _, replies, clocks, storage = measure(
            method,engine,w,x,cache,bank,asks,True,context,guard)
    except d.frontier.ResourceLimit as error:
        elapsed = now()-t
        service = context["service"]
        answers = [undo(v,service.g) for v in context.get("replies",[])]
        if method!="float":
            assert answers==[desired(gold["curve"],b,method) for b in asks[:len(answers)]]
        return dict(unknown=True,variant=key,method=method,cache_miss=service.miss,
                    elapsed_ns=elapsed,dispatch_ns=dispatch,request=service.index,
                    prior_work=service.meter["expanded"],partial=error.args[0] if error.args else {},
                    prefix_ns=[v+dispatch for v in context.get("prefix",[])],
                    prefix_replies=answers,prefix_poll=context.get("poll",[]),
                    prefix_serialize=context.get("encode",[]),
                    calls=service.calls,ordinary=len(service.calls),
                    cells=check_cells(service.archive,gold["table"],saved))
    start = now()
    clocks["prefix"] = [v+dispatch for v in clocks["prefix"]]
    clocks["setup"] += dispatch
    # The boundary schedule is empty here. In particular no late solve can
    # release a pending weight outside our measured disposal.
    clocks.update(stress=0, stress_poll=0)
    responses = [undo(data,service.g) for data in replies]
    wrong = [j for j,(b,v) in enumerate(zip(asks,responses,strict=True))
             if v != desired(gold["curve"],b,method)]
    if method!="float":
        assert not wrong
    if service.frame is not None:
        assert sha256(service.frame).hexdigest()==gold["packet"]
    # Keep only detached audit cells. In particular a provisional table
    # cannot survive the release through a second reference in the receipt.
    new = {}
    checks = check_cells(service.archive,gold["table"],new)
    for digest in new.keys()-saved.keys():
        saved[digest] = json.loads(json.dumps(new[digest]))
    del new
    result = dict(method=method,variant=key,cache_miss=service.miss,clocks=clocks,
                  dispatch_ns=dispatch,state=storage,post_stress=storage,
                  calls=service.calls,ordinary=len(service.calls),cells=checks,
                  replies=pin(responses),reply_bytes=sum(map(len,replies)),wrong=wrong,
                  stress_replies=pin([]),stress_wrong=[])
    if method=="float":
        result["uncertified"] = [responses,[]]
    owners = [weakref.ref(service),*watch(service.w)]
    result["audit_ns"] = now()-start
    t = now()
    del context, service
    result["release_ns"] = now()-t
    assert all(r() is None for r in owners)
    return result


def evaluate(c,layer,engine,ref,old,logs):
    begin, guard = now(), Guard()
    xs, read_ns = c.inputs(layer)
    cache = [{key:{} for key in OPTIONS} for _ in range(4)]
    rows, raw_release = {}, 0
    for pos,(name,(_,bank,m,k)) in enumerate(c.layout.items(),info(c.model,layer)[0]):
        guard()
        w, load = c.weight(layer,name)
        gold = ref["maps"][name]
        if gold["cap"] is not None:
            return dict(unknown=True,rows=rows,oracle_cap=gold["cap"],pos=pos,
                        input_ns=read_ns,load=load,elapsed_ns=now()-begin)
        assert gold["curve"] and w.shape==(m,k)
        assert all(v==gold["load"][s] for s,v in load.items() if s!="ns")
        asks = budgets(old["maps"][name]["floor"])
        row = dict(pos=pos,load=load,passes=[],bounded={},stress_count=0)
        for r in range(4):
            trial = []
            for key in schedule(pos,r):
                guard()
                store = cache[r][key]
                record = logs[key].row(pos,r,rule(key,k),bank,xs[bank],store,engine,
                    row["bounded"],guard,lambda:visit(key,engine,w,xs[bank],store,
                                                       bank,asks,gold,row["bounded"]))
                assert record["variant"]==key and record["method"]==rule(key,k)
                trial.append(record)
                if record.get("unknown"):
                    row["passes"].append(trial)
                    rows[name] = row
                    return dict(unknown=True,rows=rows,input_ns=read_ns,elapsed_ns=now()-begin,
                                pos=pos,rotation=r,variant=key)
            row["passes"].append(trial)
        rows[name] = row
        raw = raw_owners([w])
        t = now()
        del w
        raw_release += now()-t
        assert all(v() is None for v in raw)
    sizes, release = [Counter() for _ in cache],[Counter() for _ in cache]
    for r in range(4):
        for key in schedule(pos,r):
            store = cache[r][key]
            assert set(store)==set(xs)
            sizes[r][key] = sum(a.nbytes for a in store.values())
            owners = watch(store.values())
            t = now()
            store.clear()
            release[r][key] = now()-t
            assert all(v() is None for v in owners)
    raw = raw_owners(xs.values())
    t = now()
    del xs
    raw_release += now()-t
    assert all(v() is None for v in raw)
    return dict(rows=rows,input_ns=read_ns,raw_release_ns=raw_release,
                x_bytes=sizes,x_release_ns=release,common_poll_ns=guard.ns,
                journal_write_ns=sum(g.write_ns for g in logs.values()),
                journal_read_ns=sum(g.read_ns for g in logs.values()),
                resumed=sum(g.resumed for g in logs.values()),
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                elapsed_ns=now()-begin)


def run():
    source, extra = validate(), hashes(EXTRA)
    results, stamp = read(CHECK)
    assert results["source"]==source and results["extra"]==extra
    cfg = SimpleNamespace(model="qwen7",split="refresh",route="repair")
    policy = Path("scripts/routes.json").read_bytes()
    selected = json.loads(policy)["qwen7"]
    assert selected["route"]==cfg.route
    assert selected["pilot"]==[sha256(Path(f"receipts/pilot-qwen7-{j}.json.gz").read_bytes()).hexdigest()
                                for j in layers("qwen7","dev")]
    engine = CheckedEngine("bins/products.so",Kernels(),cfg.route)
    c = Census(cfg.model,cfg.split,poll)
    startup = now()-START
    for i in layers("qwen7","hold"):
        poll(force=True)
        path = TARGET/f"layer-{i:02}.json.gz"
        t = now()
        ref,old,pins = problem(cfg,c,i,source)
        identity = dict(source=source,extra=extra,check=stamp,model=c.model,cohort=c.split,
                        route=cfg.route,layer=i,policy=sha256(policy).hexdigest(),capture=c.record,**pins)
        if path.exists():
            z = read(path)[0]
            assert all(z[k]==v for k,v in identity.items())
            if z.get("unknown"):
                raise RuntimeError("resource limit, saved partial comparison is terminal")
            assert set(z["rows"])==set(c.layout)
            continue
        folder = Path(f"inputs/.width-{i}")
        folder.mkdir(mode=0o700,exist_ok=True)
        logs = {key:Journal(folder/key,dict(identity,variant=key)) for key in OPTIONS}
        prep = now()-t
        z = evaluate(c,i,engine,ref,old,logs)
        z.update(**identity,startup_ns=startup,started_unix_ns=WALL,audit_setup_ns=prep)
        poll(force=True)
        t = now()
        write(path,z)
        if z.get("unknown"):
            raise RuntimeError("resource limit, saved partial comparison is terminal")
        print("paired qwen7 refresh",i,z["elapsed_ns"],z["peak_kib"],now()-t,
              path.stat().st_size,now()-START,z["resumed"],flush=True)


if __name__=="__main__":
    import sys
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:]==["check"]:
        from test_norm import check
        TARGET.mkdir(exist_ok=True)
        s = validate()
        answer = check("bins/products.so",Kernels())
        poll(force=True)
        write(CHECK,dict(source=s,extra=hashes(EXTRA),result=answer))
        print("wide activation controls passed")
    elif sys.argv[1:]==["compare"]:
        run()
    else:
        raise SystemExit("expected check or compare")
