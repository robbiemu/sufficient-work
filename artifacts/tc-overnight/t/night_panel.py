"""Matched task panels. No gradients or model weights leave the scratch directory."""
import argparse
import json
from pathlib import Path
import resource
from time import perf_counter

import torch

from night_data import SCRIPTS, prepare, load_model, describe, encode, digest, dump
from night_direction import Tape
from night_guard import poll
from night_metrics import authorize, evaluate as metrics, order
from night_score import evaluate, scores

SOURCE = ["night_data.py", "night_score.py", "night_direction.py", "night_guard.py",
          "night_metrics.py", "night_panel.py", "one_cpu.sh"]
BATCH = 4


def source():
    return {name: digest(SCRIPTS/name) for name in SOURCE}


def query(model, enc, full):
    poll()
    start = perf_counter()
    q, times = evaluate(model, enc[:1], full)
    qnorm = q.dot(q)
    assert torch.isfinite(qnorm).all() and (qnorm > 0).all()
    times.update(norm2=qnorm.item(), wall=perf_counter()-start)
    return q, qnorm, times


def batches(model, enc, q, norm, ids, full, tape=None, folded=None):
    samples = []
    entries = {}
    assert len(set(ids)) == len(ids)
    for pos in range(0, len(ids), BATCH):
        poll()
        start = perf_counter()
        group = list(ids[pos:pos+BATCH])
        # All calls use the same physical shape, including a padded last call.
        physical = group + [group[-1]]*(BATCH-len(group))
        assert not (tape is not None and group != physical)
        g, times = evaluate(model, [enc[i+1] for i in physical], full)
        ff = perf_counter()
        norms, dots, values = scores(g, q, norm)
        for i, example in enumerate(group):
            entries[example] = [norms[i].item(), dots[i].item(), values[i].item()]
        after = perf_counter()
        times.update(scored=group, contract=after-ff)
        if tape is not None:
            tape.store(g)
        if folded is not None:
            hh = g.emb.readout
            hn = q.emb.readout
            hscore = scores(hh, hn, hn.dot(hn))[2].tolist()
            folded.extend(hscore[:len(group)])
            del hh, hn
        cooked = perf_counter()
        del g
        times.update(wall=(after-start)+(perf_counter()-cooked), audit=cooked-after)
        samples.append(times)
    return entries, samples


def pass_scores(model, enc, full, tape=None):
    start = perf_counter()
    q, norm, qc = query(model, enc, full)
    check = [] if tape is not None else None
    entries, samples = batches(model, enc, q, norm, range(64), full, tape=tape, folded=check)
    values = [entries[i][2] for i in range(64)]
    ranking = order(values)
    del q
    elapsed = perf_counter()-start
    extra = sum(s["audit"] for s in samples)
    rec = dict(query=qc, samples=samples, rows=[entries[i] for i in range(64)], order=ranking,
               elapsed_s=elapsed, audit_s=extra, selection_s=elapsed-extra)
    return rec, values, check


def measure(model, enc, first):
    trial = {}
    with Tape(24) as tape:
        for kind in (first, "head" if first == "full" else "full"):
            is_full = kind == "full"
            trial[kind], _, control = pass_scores(model, enc, is_full, tape if is_full else None)
            if is_full:
                repeat = control
        h = [z[2] for z in trial["head"]["rows"]]
        f = [z[2] for z in trial["full"]["rows"]]
        # No calibration based on the disclosed pilot. Both orders are fixed independently.
        if repeat != h:
            raise ArithmeticError(f"head score replay differs: {max(abs(x-y) for x,y in zip(h,repeat))}")
        trial["direction"] = tape.finish(model, trial["head"]["order"][:16],
                                        trial["full"]["order"][:16])
    return trial, h, f


def seal(draws, folder, dest):
    if dest.exists():
        raise FileExistsError(dest)
    records, hashes = {}, {}
    for i, task in enumerate(draws["audit"]):
        file = folder/f"audit-{i:02d}.json"
        rec = json.loads(file.read_bytes())
        assert rec["subject"] == task and rec["stage"] == "audit" and rec["idx"] == i
        assert rec["run"]["source"] == source()
        records[task] = rec
        hashes[task] = digest(file)
    acceptance = authorize(records, draws["audit"])
    dump(dest, dict(accept=acceptance, pilots=hashes, draw_sha256=digest(SCRIPTS/"draws.json"),
                    source=source()))
    print(acceptance, digest(dest), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["development", "audit", "final", "seal"])
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--count", type=int, default=1)
    ap.add_argument("--output", type=Path, default=Path("receipt"))
    a = ap.parse_args()
    start = perf_counter()
    draw_file = SCRIPTS/"draws.json"
    stop = a.first+a.count
    if a.stage == "seal":
        seal(json.loads(draw_file.read_bytes()), a.output, a.output/"authorization.json")
        return
    root, data, draws, code, meta = prepare("data/panels.json", draw_file)
    assert 0 <= a.first < stop <= len(draws[a.stage])
    if a.stage == "final":
        file = a.output/"authorization.json"
        decision = json.loads(file.read_bytes())
        assert decision["source"] == source() and decision["draw_sha256"] == digest(draw_file)
        assert set(decision["pilots"]) == set(draws["audit"])
        assert all(decision["pilots"][s] == digest(a.output/f"audit-{i:02d}.json")
                   for i, s in enumerate(draws["audit"]))
        meta.update(seal=digest(file), accept=decision["accept"])
    model = load_model(root, meta)
    meta.update(source=source(), first=a.first, batch=BATCH, through=stop, setup_s=perf_counter()-start)
    for i in range(a.first, stop):
        poll(force=True)
        file = a.output/f"{a.stage}-{i:02d}.json"
        if file.exists():
            raise FileExistsError(file)
        subject = draws[a.stage][i]
        start = perf_counter()
        data_rows = data["panels"][subject]
        rows = encode(data_rows[:1]+data_rows[4:], code, meta["label_ids"])
        tt = perf_counter()-start
        labels = [x[1] for x in rows]
        first = ("head", "full")[i % 2]
        trial, h, f = measure(model, rows, first)
        t0 = perf_counter()
        verdict = metrics(h, f, labels, draws["pilots"][subject], trial["direction"]["centered"])
        stats = describe(rows)
        record = dict(subject=subject, stage=a.stage, idx=i, run=meta, first=first,
                      inputs=stats, labels=labels, metrics=verdict, encode_s=tt,
                      verdict_s=perf_counter()-t0, wall_s=perf_counter()-start,
                      peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, **trial)
        dump(file, record)
        print(file.name, subject, round(record["wall_s"], 3), record["peak_kib"], digest(file), flush=True)


if __name__ == "__main__":
    main()
