"""Full-service paired timings from fresh inputs. Only the audit sees reference cells."""
from time import perf_counter_ns as now, time_ns
START = now()
STARTED_UNIX_NS = time_ns()
from collections import Counter
from copy import deepcopy
from hashlib import sha256
import argparse
import json
from pathlib import Path
import resource
import sys

from night_guard import poll
if __name__ == "__main__":
    poll(force=True)
import numpy as np
from cohort import PAIRS, budgets
from sources import MODELS, Census, info
from int_products import Kernels
from products import Engine
from oracle import hashes, layers, path_for, pin, read, write, validate_reference
from trial_log import Journal
from service import MASK_ONLY, METHODS, Service, undo
import decisions as d

SOURCES = ("study.py","trial_log.py","overlap.py","admission.py","fixed-inputs.md","service.py","decisions.py","products.py","products.cpp",
           "sources.py","oracle.py","cohort.py","tiles.cpp","repair.cpp","repair.py",
           "int_products.py","centers.py","block_search.py","frontier.py",
           "loss_sketch.py","dyadic.py","night_guard.py","one_cpu16.sh","memory.md","arithmetic.md","choose.py",
           "run.sh","plan.md","controls.md","larger.md","qwen7.json")


class Guard:
    """Report the full time inside the poll calls, including cheap checks."""
    def __init__(self):
        self.ns = 0

    def __call__(self):
        t = now()
        poll()
        self.ns += now()-t


def schedule(pos, r):
    pivot = (pos + (r//2)*(len(METHODS)//2)) % len(METHODS)
    options = METHODS[pivot:] + METHODS[:pivot]
    return options if r % 2 == 0 else options[::-1]


def desired(curve, b, mode):
    want = d.exact_reply(curve, b)
    return (want[0], None) if mode in MASK_ONLY and want is not None else want


def check_cells(entries, truth, receipts):
    """Verify every intermediate table after delivery against direct finite arithmetic."""
    checks = []
    for mode, side, mask, rows in entries:
        pos = {"both": (0, 1), "first": (0,), "second": (1,)}[side]
        assert len(rows) == len(truth)
        num = 0
        for i, pair in enumerate(rows):
            assert len(pair) == 2
            for j, item in enumerate(pair):
                expected = truth[i][j if mask is None else mask >> i & 1]
                for axis, (v, radius) in zip(pos, item, strict=True):
                    assert type(v) is type(radius) is int and v >= 0 and radius >= 0
                    if mode == "exact":
                        assert v == expected[axis] and radius == 0
                    if mode == "bounds":
                        assert abs(v-expected[axis]) <= radius
                    num += 1
        digest = pin(rows)
        if mode != "exact" and digest not in receipts:
            receipts[digest] = rows
        checks.append(dict(pin=digest, compared=num))
    return checks


def size_of(values):
    """Python objects held by the serving index. No audit tables or scratch arrays."""
    todo, seen, total = [values], set(), 0
    while todo:
        value = todo.pop()
        if id(value) in seen or value is None:
            continue
        seen.add(id(value))
        total += sys.getsizeof(value)
        if isinstance(value, (list,tuple)):
            todo.extend(value)
        if isinstance(value, dict):
            todo.extend(value)
            todo.extend(value.values())
    return total


def measure(method, backend, weight, xs, cache, group, requests, big, context, guard):
    # There is no reference table, nominated winner or future ceiling in the service.
    t0 = now()
    svc = Service.__new__(Service)
    context["service"] = svc
    svc.__init__(method, backend, weight, xs, cache, group, guard, big)
    ready = now()
    clock, replies, polls, encode = [], [], [], []
    context.update(prefix=clock, replies=replies, poll=polls, encode=encode)
    for b in requests:
        replies.append(svc.ask(b))
        clock.append(now()-t0)
        polls.append(guard.ns)
        encode.append(svc.ns["serialize"])
    timers = dict(setup=ready-t0, prefix=clock, poll=guard.ns, stages=dict(svc.ns),
                  prefix_poll=polls, prefix_serialize=encode)
    storage = svc.state()
    storage["python_index"] = size_of((svc.curve, svc.clipped, svc.plan, svc.frame, svc.memo,
                                       svc.exact_prices,
                                       svc.first, svc.second, svc.ceiling, svc.take,
                                       getattr(svc, "best", None)))
    return svc, guard, replies, timers, storage


def audit(run, ref, requests, stress, saved):
    svc, guard, replies, timers, storage = run
    t0 = now()
    ordinary = len(svc.calls)
    out, failures = [], []
    for j,(b,wire) in enumerate(zip(requests, replies, strict=True)):
        answer = undo(wire, svc.g)
        expect = desired(ref["curve"], b, svc.name)
        if answer != expect:
            assert svc.name == "float"
            failures.append(j)
        out.append(answer)
    # Boundary probes must not prefill a shared activation cache for
    # another projection's subsequent ordinary requests.
    before = svc.x
    svc.x = deepcopy(before)
    for chunk in svc.w:
        if chunk.target is not None:
            assert chunk.target[0] is before
            chunk.target = (svc.x, *chunk.target[1:])
    pre = guard.ns
    start = now()
    replies2, stress_cap = [], None
    try:
        for b in stress:
            replies2.append(svc.ask(b))
    except d.frontier.ResourceLimit as err:
        stress_cap = dict(completed=len(replies2), partial=err.args[0] if err.args else {},
                          prior_work=svc.meter["expanded"])
    timers.update(stress=now()-start, stress_poll=guard.ns-pre)
    states2 = svc.state()
    touch = [undo(x, svc.g) for x in replies2]
    wrong = [j for j,(b,v) in enumerate(zip(stress[:len(touch)],touch,strict=True))
             if v != desired(ref["curve"], b, svc.name)]
    if svc.name != "float":
        assert not failures and not wrong
    if svc.frame is not None:
        assert sha256(svc.frame).hexdigest() == ref["packet"]
    check = check_cells(svc.archive, ref["table"], saved)
    stats = dict(method=svc.name, cache_miss=svc.miss, ordinary=ordinary,
                 clocks=timers, state=storage, post_stress=states2, replies=pin(out),
                 wrong=failures, stress_replies=pin(touch), stress_wrong=wrong,
                 calls=svc.calls, cells=check, reply_bytes=sum(map(len, replies)))
    if stress_cap is not None:
        stats["stress_cap"] = stress_cap
    if svc.name == "float":
        stats["uncertified"] = [out,touch]
    stats["audit_ns"] = now()-t0-timers["stress"]
    return stats


def compare(method, backend, weight, xs, cache, group, requests, big, ref, stress, saved, guard):
    t = now()
    context = {}
    run = None
    try:
        run = measure(method, backend, weight, xs, cache, group, requests, big, context, guard)
        result = audit(run, ref, requests, stress, saved)
    except d.frontier.ResourceLimit as error:
        # A search cap is a charged unknown, never a negative reply.
        svc = context["service"]
        partial = error.args[0] if error.args else {}
        result = dict(method=method, cache_miss=svc.miss, unknown=True, elapsed_ns=now()-t,
                      where="stress" if run else "service", request=svc.index, calls=svc.calls,
                      ordinary=sum(c["request"] <= len(requests) for c in svc.calls),
                      prior_work=svc.meter["expanded"], partial=partial,
                      cells=check_cells(svc.archive, ref["table"], saved))
        prefix = [undo(reply, svc.g) for reply in context.get("replies", [])]
        if method != "float":
            assert prefix == [desired(ref["curve"], b, method) for b in requests[:len(prefix)]]
        result.update(prefix_replies=prefix, prefix_ns=context.get("prefix", []),
                      prefix_poll=context.get("poll", []), prefix_serialize=context.get("encode", []))
        del svc
    t = now()
    del run, context
    result["release_ns"] = now()-t
    return result


def evaluate(src, layer, backend, ref, old, guard, log):
    """One layer bundle. Share source reads only. Separate each arm and rotation."""
    start = now()
    xs, read_ns = src.inputs(layer)
    caches = [{name:{} for name in METHODS} for _ in range(4)]
    cache_sizes = [Counter() for _ in caches]
    result = {}
    pos = info(src.model,layer)[0]
    for name, (_, group, m, k) in src.layout.items():
        guard()
        w, cost = src.weight(layer, name)
        gold = ref["maps"][name]
        assert all(v == gold["load"][h] for h,v in cost.items() if h != "ns")
        requests = budgets(old["maps"][name]["floor"])
        if gold["cap"] is not None:
            # Preserve only the longest certified ordinary prefix. The
            # complete independent knot list is unavailable in this case.
            last = -1
            curve = []
            usage = Counter(expanded=gold["cap"]["expanded"])
            peak_before = usage["expanded"]
            for j, b in enumerate(requests):
                if b <= last:
                    continue
                try:
                    curve = d.exact_curve(gold["table"], guard, ceiling=b, meter=usage)
                except d.frontier.ResourceLimit as err:
                    usage["expanded"] += err.args[0]["expanded"]
                    requests = requests[:j]
                    break
                last = b
                if curve:
                    d.checked(curve, gold["table"])
            gold = dict(gold, curve=curve)
            stress = []
        else:
            stress = [b+e for b,_,_ in gold["curve"] for e in (-1,0,1)]
        row = dict(pos=pos, load=cost, passes=[], bounded={}, stress_count=len(stress))
        if gold["cap"] is not None:
            assert peak_before <= usage["expanded"] <= d.WORK
            row.update(oracle_cap=gold["cap"], prefix=len(requests), audit_expanded=usage["expanded"])
        for r in range(4):
            trial = []
            for method in schedule(pos, r):
                guard()
                cache = caches[r][method]
                record = log.row(pos, r, method, group, xs[group], cache, backend, row["bounded"], guard,
                    lambda: compare(method, backend, w, xs[group], cache, group, requests,
                                    src.model == "qwen7", gold, stress, row["bounded"], Guard()))
                trial.append(record)
                cache_sizes[r][method] = max(cache_sizes[r][method],
                    sum(x.nbytes for x in caches[r][method].values()))
            row["passes"].append(trial)
        result[name] = row
        del w
        pos += 1
    assert all(set(cache) == set(xs) for rotation in caches for cache in rotation.values())
    return dict(rows=result, input_ns=read_ns, x_cache=cache_sizes,
                elapsed_ns=now()-start, common_poll_ns=guard.ns, journal_write_ns=log.write_ns,
                journal_read_ns=log.read_ns, resumed=log.resumed,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def validate():
    assert sys.byteorder == "little" and resource.getrlimit(resource.RLIMIT_AS)[0] == 16 << 30
    import os
    assert os.sched_getaffinity(0) == {6}
    build = Path("receipts/build.json").read_bytes()
    audit = json.loads(build)
    assert all(sha256(Path("bins", f"{n}.so").read_bytes()).hexdigest() == x
               for n,x in audit["binaries"].items())
    assert hashes(audit["sources"]) == audit["sources"]
    return dict(scripts=hashes(SOURCES), build=sha256(build).hexdigest(), python=sys.version,
                numpy=np.__version__)


def previous_input_hash():
    proof = json.loads(Path("receipts/admission.json").read_bytes())
    assert proof["verified"] == 224 and proof["original_mismatched"] == 107
    assert hashes(proof["sources"]) == proof["sources"]
    return proof["captures"]["prior"]


def problem(args, c, layer, source):
    import previous
    lib, rpin = read(path_for(args.model,args.split,layer))
    validate_reference(lib, c, layer)
    prior = Path(f"receipts/previous-{args.model}/layer-{layer:02}.json.gz")
    old, receipt = read(prior)
    assert (old["cohort"],old["model"],old["layer"],old["route"]) == (
        "prior", args.model, layer, args.route)
    assert old["source"]["previous"] == hashes(previous.SOURCES)
    assert set(old["maps"]) == set(c.layout)
    if args.model == "qwen":
        assert old["capture"] is None and old["source"]["qwen_pins"] == previous.PIN_SHA256
    else:
        assert all(old["source"][k] == v for k,v in source.items())
        prior_file = Path(f"receipts/{args.model}-prior-{8 if args.model == 'qwen7' else 1}.json")
        assert old["capture"] == sha256(prior_file.read_bytes()).hexdigest()
        if args.model == "qwen7":
            assert previous_input_hash() == old["capture"]
    # Compare to the independent reconstruction. Only the previous receipt
    # supplies budgets. No new input or oracle answer reaches the services.
    prior_ref, prior_pin = read(path_for(args.model,"prior",layer))
    previous_input = c if c.split == "prior" else Census(args.model,"prior",poll)
    validate_reference(prior_ref, previous_input, layer)
    for name, row in old["maps"].items():
        gold = prior_ref["maps"][name]
        assert row["floor"] == gold["floor"]
        if args.model == "qwen":
            assert row["packet"] == gold["packet"]
        else:
            assert row["second"] == [[a[1], b[1]] for a,b in gold["table"]]
    return lib, old, dict(oracle=rpin, prior=receipt, prior_oracle=prior_pin)


def main(args):
    source = validate()
    plan = Path("scripts/routes.json").read_bytes()
    frozen = json.loads(plan)[args.model]
    assert frozen["route"] == args.route
    assert frozen["pilot"] == [sha256(Path(f"receipts/pilot-{args.model}-{i}.json.gz").read_bytes()).hexdigest()
                               for i in layers(args.model, "dev")]
    engine = Engine("bins/products.so", Kernels(), args.route)
    c = Census(args.model,args.split,poll)
    setup = now()-START
    target = Path(f"receipts/trial-{args.model}-{args.split}")
    target.mkdir(exist_ok=True)
    for layer in layers(args.model, args.phase):
        poll(force=True)
        path = target/f"layer-{layer:02}.json.gz"
        t0 = now()
        lib, old, pins = problem(args,c,layer,source)
        identity = dict(source=source, capture=c.record, model=args.model, cohort=args.split,
                        layer=layer, route=args.route, policy=sha256(plan).hexdigest(), **pins)
        if path.exists():
            z, _ = read(path)
            assert all(z[k] == v for k,v in identity.items()) and set(z["rows"]) == set(c.layout)
            continue
        log = Journal(f"inputs/.{args.model}-{args.split}-{layer}.trials", identity)
        guard = Guard()
        prep = now()-t0
        z = evaluate(c, layer, engine, lib, old, guard, log)
        z.update(**identity, startup_ns=setup, started_unix_ns=STARTED_UNIX_NS, audit_setup_ns=prep)
        poll(force=True)
        t0 = now()
        write(path,z)
        print("paired",args.model,args.split,layer,z["elapsed_ns"],z["peak_kib"],
              now()-t0, path.stat().st_size, now()-START, z["resumed"], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=MODELS)
    p.add_argument("split", choices=PAIRS)
    p.add_argument("phase", choices=("dev","hold"))
    p.add_argument("route", choices=("compact","repair"))
    main(p.parse_args())
