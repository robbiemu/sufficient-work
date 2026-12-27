"""Cost of one complete finite tradeoff sweep on each refreshed projection."""
from time import perf_counter_ns as now, time_ns
START, WALL = now(), time_ns()

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
import weakref

from night_guard import poll
if __name__ == "__main__":
    poll(force=True)
from menu_rules import Menu, DEN, OPTIONS, EXTRA, schedule, box, d
from norm_split import CheckedEngine
from oracle import layers, hashes, write, read, path_for, validate_reference
from sources import info, Census, MODELS
from study import Guard, Journal, Kernels, check_cells, validate, undo
from wide_trial import raw_owners, watch


def audit_answers(gold, output, bits):
    length = 1 + (bits+7)//8
    assert len(output) == (DEN+1)*length
    curve = gold["curve"]
    left = curve[0][0]
    gap = curve[-1][0] - left
    answers, wrong = [], []
    for j in range(DEN+1):
        m, price = undo(output[j*length:(j+1)*length], bits)
        assert price is None and 0 <= m < 1 << bits
        answers.append(m)
        ceiling = left + (j*gap)//DEN
        if m != d.point(curve, ceiling)[2]:
            wrong.append(j)
    return answers, wrong


def visit(key, engines, w, x, cache, bank, big, gold, saved):
    guard = Guard()
    t = now()
    engine = engines[key == "compact"]
    service = Menu(key, engine, w, x, cache, bank, guard, big)
    try:
        choices = service.initial()
        emit = now()
        data = service.encode(choices)
        end = now()
    except (box.Limit, d.frontier.ResourceLimit) as err:
        return dict(method=key, cache_miss=service.miss, terminal="limit",
                    elapsed_ns=now()-t, expanded=service.meter["expanded"],
                    calls=service.calls, ordinary=len(service.calls),
                    partial=err.args[0] if err.args else {})
    except (AssertionError, ValueError, OverflowError, ArithmeticError) as err:
        return dict(method=key, cache_miss=service.miss, terminal="construction",
                    elapsed_ns=now()-t, error=type(err).__name__,
                    calls=service.calls, ordinary=len(service.calls))
    audit = now()
    try:
        answers, wrong = audit_answers(gold, data, service.g)
    except (AssertionError, TypeError, ValueError, IndexError) as err:
        return dict(method=key, cache_miss=service.miss, terminal="answers",
                    elapsed_ns=end-t, error=type(err).__name__,
                    calls=service.calls, ordinary=len(service.calls))
    result = dict(method=key, cache_miss=service.miss, route=service.route,
                  elapsed_ns=end-t, poll_ns=guard.ns, emit_ns=end-emit,
                  ordinary=len(service.calls), calls=service.calls,
                  expanded=service.meter["expanded"], work=service.stats,
                  packed_bytes=len(service.frame or b""), peak_w=service.peak_w,
                  answers=answers, wrong=wrong, wire_bytes=len(data), digest=sha256(data).hexdigest())
    if wrong and key != "float":
        result["terminal"] = "answers"
    if service.frame is not None and sha256(service.frame).hexdigest() != gold["packet"]:
        result["terminal"] = "packet"
    # Preserve numerical audit fields without keeping the original list live.
    detached = {}
    try:
        result["cells"] = check_cells(service.archive, gold["table"], detached)
    except (AssertionError, ValueError, TypeError, IndexError):
        result["terminal"] = "cells"
        result["observed"] = service.archive
    for code in detached.keys() - saved.keys():
        saved[code] = json.loads(json.dumps(detached[code]))
    del detached
    refs = [weakref.ref(service), *watch(service.w)]
    result["audit_ns"] = now() - audit
    t = now()
    del service, choices
    result["release_ns"] = now()-t
    assert all(z() is None for z in refs)
    return result


def evaluate(c, layer, engines, ref, log):
    begin, guard = now(), Guard()
    xs, read_ns = c.inputs(layer)
    caches = [{method: {} for method in OPTIONS} for _ in range(4)]
    rows, raw_release = {}, 0
    for pos, (name, (_, bank, m, k)) in enumerate(c.layout.items(), info(c.model, layer)[0]):
        guard()
        w, load = c.weight(layer, name)
        gold = ref["maps"][name]
        assert gold["cap"] is None and gold["curve"] and w.shape == (m, k)
        assert all(v == gold["load"][s] for s, v in load.items() if s != "ns")
        row = dict(pos=pos, load=load, passes=[], bounded={})
        rows[name] = row
        for r in range(4):
            trial = []
            row["passes"].append(trial)
            for key in schedule(pos, r):
                guard()
                store = caches[r][key]
                eng = engines[key == "compact"]
                record = log.row(pos, r, key, bank, xs[bank], store, eng,
                    row["bounded"], guard, lambda: visit(key, engines, w, xs[bank],
                                                        store, bank, c.model == "qwen7",
                                                        gold, row["bounded"]))
                trial.append(record)
                if "terminal" in record:
                    return dict(terminal=record["terminal"], rows=rows, input_ns=read_ns,
                                elapsed_ns=now()-begin, rotation=r, pos=pos, method=key)
        raw = raw_owners([w])
        t = now()
        del w
        raw_release += now()-t
        assert all(z() is None for z in raw)
    sizes, release = [Counter() for _ in caches], [Counter() for _ in caches]
    for r in range(4):
        for key in schedule(pos, r):
            store = caches[r][key]
            assert set(store) == set(xs)
            sizes[r][key] = sum(a.nbytes for a in store.values())
            refs = watch(store.values())
            t = now()
            store.clear()
            release[r][key] = now()-t
            assert all(z() is None for z in refs)
    raw = raw_owners(xs.values())
    t = now()
    del xs
    raw_release += now()-t
    assert all(z() is None for z in raw)
    return dict(rows=rows, input_ns=read_ns, raw_release_ns=raw_release,
                x_bytes=sizes, x_release_ns=release, common_poll_ns=guard.ns,
                journal_write_ns=log.write_ns, journal_read_ns=log.read_ns,
                resumed=log.resumed, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                elapsed_ns=now()-begin)


def run(model):
    source, extra = validate(), hashes(EXTRA)
    policy = json.loads(Path("scripts/routes.json").read_bytes())
    assert policy[model]["route"] == "repair"
    kernel = Kernels()
    engines = [CheckedEngine("bins/products.so", kernel, route)
               for route in ("repair", "compact")]
    c = Census(model, "refresh", poll)
    target = Path(f"receipts/menu-{model}-refresh")
    target.mkdir(exist_ok=True)
    startup = now()-START
    for i in layers(model, "hold"):
        poll(force=True)
        dest = target/f"layer-{i:02}.json.gz"
        t = now()
        ref, stamp = read(path_for(model, "refresh", i))
        validate_reference(ref, c, i)
        identity = dict(source=source, extra=extra, capture=c.record, oracle=stamp,
                        model=model, cohort="refresh", layer=i)
        if dest.exists():
            z = read(dest)[0]
            assert all(z[k] == v for k, v in identity.items())
            if "terminal" in z:
                raise RuntimeError("saved terminal menu")
            assert set(z["rows"]) == set(c.layout)
            continue
        log = Journal(f"inputs/.menu-{model}-{i}", identity)
        prep = now()-t
        z = evaluate(c, i, engines, ref, log)
        z.update(**identity, startup_ns=startup, started_unix_ns=WALL, audit_setup_ns=prep)
        poll(force=True)
        t = now()
        write(dest, z)
        if "terminal" in z:
            raise RuntimeError("incomplete or incorrect menu")
        print("paired", model, "refresh", i, z["elapsed_ns"], z["peak_kib"],
              now()-t, dest.stat().st_size, now()-START, z["resumed"], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) != 2 or sys.argv[1] not in MODELS:
        raise SystemExit("expected model")
    run(sys.argv[1])
