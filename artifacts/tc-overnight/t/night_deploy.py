"""Live, single-policy wall clocks, with no access to canonical scores until return."""
import argparse
import json
import math
from pathlib import Path
import resource
from time import perf_counter

from night_data import prepare, load_model, digest, describe, encode, dump, SCRIPTS
from night_extra import uniform, weighted
from night_guard import poll
from night_metrics import order, pair_ids, pairs, rectangle, subset_for_cross
from night_panel import query, batches, source, BATCH

METHODS = ("full", "head", "rectangle", "weighted", "pairs", "uniform")


def turn(i, rotation):
    offset = (i + (3 if rotation == 2 else 0)) % len(METHODS)
    names = METHODS[offset:] + METHODS[:offset]
    return names[::-1] if rotation == 1 else names


def ids_without(values):
    return [i for i in range(64) if i not in values]


def call(model, enc, q, norm, ids, full, log, folded=None):
    norms = [float(norm)]
    if folded is not None:
        readout = q.emb.readout
        norms.append(float(readout.dot(readout)))
    if any(not math.isfinite(x) or x <= 0 for x in norms):
        raise ArithmeticError("undefined query norm")
    records, blocks = batches(model, enc, q, norm, ids, full, folded=folded)
    if (not all(math.isfinite(row[2]) for row in records.values()) or
            (folded is not None and not all(map(math.isfinite, folded)))):
        raise ArithmeticError("nonfinite returned score")
    log.append(dict(mode="full" if full else "head", count=len(ids), blocks=blocks))
    return {i:r[2] for i, r in records.items()}


def run(model, enc, draws, method):
    """Return a complete proposed ranking plus the scores actually used."""
    start = perf_counter()
    log, queries, gate = [], {}, None
    check_s, select_ids_s = 0., 0.
    h, f = {}, {}
    if method in ("head", "rectangle", "weighted"):
        q, norm, queries["head"] = query(model, enc, False)
        h = call(model, enc, q, norm, range(64), False, log)
        del q
    if method != "head":
        q, norm, queries["full"] = query(model, enc, True)
        if method == "full":
            f = call(model, enc, q, norm, range(64), True, log)
        else:
            t = perf_counter()
            prior = method in ("pairs", "uniform")
            if method == "pairs":
                ids = pair_ids(draws)
            elif method == "uniform":
                ids = draws["order"][:32]
            else:
                inside, outside = subset_for_cross(h, draws)
                ids = inside+outside
            folded = [] if prior else None
            select_ids_s = perf_counter()-t
            f = call(model, enc, q, norm, ids, True, log, folded)
            t = perf_counter()
            if prior:
                h = dict(zip(ids, folded, strict=True))
            gate = {"pairs":pairs, "uniform":uniform, "rectangle":rectangle,
                    "weighted":weighted}[method](h, f, draws)
            assert len(f) == gate["probes"]
            check_s = perf_counter()-t
            if not gate["approve"]:
                f.update(call(model, enc, q, norm, ids_without(f), True, log))
            elif prior:
                hq = q.emb.readout
                hn = hq.dot(hq)
                h.update(call(model, enc, hq, hn, ids_without(h), False, log))
                del hq
        del q
    using = "full" if len(f) == 64 else "head"
    v = f if using == "full" else h
    assert set(v) == set(range(64))
    ranking = order(v)
    clock = perf_counter()-start
    physical = {kind:sum(block["count"] for z in log if z["mode"] == kind
                        for block in z["blocks"]) for kind in ("head", "full")}
    return dict(method=method, using=using, ranking=ranking, gate=gate, queries=queries,
                full=f, head=h, log=log, physical=physical, select_ids_s=select_ids_s,
                check_s=check_s, decision_s=clock)


def validate(record, canonical, draws):
    from night_extra import checks
    start = perf_counter()
    h, f = ([r[2] for r in canonical[k]["rows"]] for k in ("head","full"))
    tests = {**canonical["metrics"]["tests"], **checks(h, f, draws)}
    method = record["method"]
    gate = tests.get(method)
    target = method if gate is None else ("head" if gate["approve"] else "full")
    result = dict(expected=target, same_rule=record["gate"] == gate,
                  same_method=record["using"] == target,
                  same_order=record["ranking"] == canonical[target]["order"])
    for mode, ref in (("head",h), ("full",f)):
        scores = record[mode]
        diffs = [abs(value-ref[j]) for j,value in scores.items()]
        indices = sorted(scores, key=lambda j:(-scores[j],j))
        result[mode] = dict(changed=sum(x != 0 for x in diffs), max_abs=max(diffs, default=0.),
                            same_restriction=indices == [j for j in canonical[mode]["order"] if j in scores])
    result.update(verification_s=perf_counter()-start)
    return result


def require_match(check):
    flags = [check[k] for k in ("same_method", "same_rule", "same_order")]
    flags.extend(check[k]["same_restriction"] for k in ("head", "full"))
    if not all(flag is True for flag in flags):
        raise ArithmeticError("regrouping changed decisions")


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    ap = argparse.ArgumentParser()
    ap.add_argument("--rotation", type=int, required=True, choices=range(3))
    ap.add_argument("--first", type=int, required=True)
    ap.add_argument("--count", type=int, required=True)
    ap.add_argument("--output", type=Path, default=Path("receipt"))
    a = ap.parse_args()
    start = perf_counter()
    through = a.first+a.count
    assert 0 <= a.first < through <= 8 and BATCH == 4
    root, data, draws, code, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    model = load_model(root, meta)
    meta.update(first=a.first, through=through, rotation=a.rotation, source=source(),
                driver=digest(__file__), extra=digest(SCRIPTS/"night_extra.py"),
                setup_s=perf_counter()-start)
    for i in range(a.first,through):
        subject = draws["audit"][i]
        task = draws["pilots"][subject]
        file = a.output/f"audit-{i:02d}.json"
        for method in turn(i, a.rotation):
            dest = a.output/f"timing-{a.rotation}-{i:02d}-{method}.json"
            if dest.exists():
                # Resume only complete matching receipts after a load interruption.
                saved = json.loads(dest.read_bytes())
                assert saved["subject"] == subject and saved["method"] == method
                assert saved["run"]["rotation"] == a.rotation and saved["panel"] == digest(file)
                for name in ("driver","extra","source","draw_sha256","panels_sha256"):
                    assert saved["run"][name] == meta[name]
                require_match(saved["validation"])
                continue
            poll(force=True)
            start = perf_counter()
            raw = data["panels"][subject]
            rows = encode(raw[:1]+raw[4:], code, meta["label_ids"])
            encode_s = perf_counter()-start
            record = run(model, rows, task, method)
            elapsed_s = perf_counter()-start
            # Everything below this line is independent validation or artifact I/O.
            panel = json.loads(file.read_bytes())
            assert (panel["subject"] == subject and panel["run"]["source"] == source()
                    and describe(rows)["token_sha256"] == panel["inputs"]["token_sha256"])
            check = validate(record, panel, task)
            record.update(subject=subject, idx=i, run=meta, panel=digest(file), validation=check,
                          encode_s=encode_s, elapsed_s=elapsed_s,
                          peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            dump(dest, record)
            print(dest.name, subject, record["using"], round(elapsed_s, 3),
                  check["same_rule"], check["same_order"], digest(dest), flush=True)
            require_match(check)


if __name__ == "__main__":
    main()
