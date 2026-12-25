"""Replay panels through audit 09 by default, with stopped and current work separated.

Use python3.11 -B costs.py /path/to/tc-overnight [audit_count]. No model or torch.
"""
from contextlib import redirect_stdout
import io
from itertools import product
import json
from math import fsum, isfinite
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "reviews/gradient"))
import panel as old

n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
assert 0 <= n <= 26
draws = json.loads((root/"plans/draws.json").read_bytes())
prior = json.loads((root/"t/development-gradient.json").read_bytes())
files = ["t/night_data.py","t/night_score.py","t/night_direction.py","checks/night_guard.py",
         "t/night_metrics.py","t/night_panel.py","checks/one_cpu.sh"]
source = {Path(f).name:old.digest(root/f) for f in files}


def identity(r, stage, i):
    m, name = r["run"], r["subject"]
    assert r["stage"] == stage and r["idx"] == i and draws[stage][i] == name
    assert r["first"] == ("head","full")[i%2] and m["first"] <= i < m["through"]
    assert m["threads"] == 1 and m["batch"] == 4 and m["num_params"] == 494032768
    assert m["draw_sha256"] == old.digest(root/"plans/draws.json") and m["source"] == source
    for k in ("checkpoint","revision","data_sha256","guard_sha256","panels_sha256","label_ids"):
        assert m[k] == prior[k]
    y, x = r["labels"], r["inputs"]
    assert len(y) == x["rows"] == 65 and set(y) <= set(m["label_ids"])
    assert x["input_tokens"] <= min(x["original_tokens"],64*65)
    assert x["original_tokens"]-x["input_tokens"] >= x["truncated"] >= 0
    assert x["answer_counts"] == {str(v):y.count(v) for v in set(y)}


def numerical(r):
    # Reuse the original independent numerical routines, without their wall check.
    h, f = (old.checked_order(r[k]) for k in ("head","full"))
    with redirect_stdout(io.StringIO()):
        c = old.direction(r["direction"])
    y, d = r["labels"], draws["pilots"][r["subject"]]
    rank = old.report(h,f)
    inside = [j for j in d["order"] if j in h[:16]][:10]
    outside = [j for j in d["order"] if j in h[16:]][:22]
    cross = sum(f.index(i)>f.index(j) for i,j in product(inside,outside))
    discord = sum((f.index(i)<f.index(j)) != (h.index(i)<h.index(j)) for i,j in d["pairs"])
    count = len({j for pair in d["pairs"] for j in pair})
    tests = dict(rectangle=dict(probes=32,crossings=cross,approve=cross<=1),
                 pairs=dict(probes=count,discordant=discord,approve=discord==0))
    label = sorted(range(64), key=lambda i:y[i+1]!=y[0])
    good = dict(top=rank["overlap"]>=12,order=rank["tau"]>=.5,direction=c is not None and c>=.8)
    good["joint"] = good["top"] and good["direction"]
    assert r["metrics"] == dict(ranking=rank,label_only=old.report(label,f),outcomes=good,
                                tests=tests,matching_labels=y[1:].count(y[0]))


def check_total(container, *parts):
    assert all(isfinite(x) and x >= 0 for x in (container,*parts))
    residual = container - fsum(parts)
    assert residual >= -1.e-6, (container, parts)
    return residual


def charge(r):
    m, g = r["run"], r["direction"]
    check_total(m["setup_s"],m["checks_s"],m["load_s"],m["tokenizer_s"])
    for p in (r["full"],r["head"]):
        for t in [p["query"],*p["samples"]]:
            check_total(t["wall"],t["prepare"],t["forward"],t["reverse"],t["factors"],t.get("contract",0))
            check_total(t.get("audit",0))
        check_total(p["selection_s"],p["query"]["wall"],*[s["wall"] for s in p["samples"]])
    check_total(r["full"]["audit_s"],g["write_s"])
    check_total(g["finish_s"],g["recover_s"],g["gemm_s"])
    # score_pair contains both elapsed times, each including its own audit work.
    pair = fsum(r[k]["elapsed_s"] for k in ("head","full"))
    saved = restored = stopped = 0.
    if "checkpoint" in r:
        a = r["checkpoint"]
        assert type(a["resumed"]) is bool and a["source"] == old.digest(root/"t/night_resume.py")
        assert all(len(bytes.fromhex(a[k])) == 32 for k in ("key","index_sha256"))
        check_total(a["score_pair_s"],pair)
        pair, saved, restored = a["score_pair_s"], a["save_s"], a["restore_s"]
        check_total(saved)
        if a["resumed"]:
            stopped = pair+saved
    current_pass = 0. if stopped else pair+saved
    spare = check_total(r["wall_s"],r["encode_s"],r["verdict_s"],g["finish_s"],restored,current_pass)
    return r["wall_s"], stopped, r["wall_s"]+stopped, spare


def group(name, files):
    runs, rows = {}, []
    for path,stage,i in files:
        r = json.loads((root/"t"/path).read_bytes())
        identity(r,stage,i)
        numerical(r)
        if name == "roundtrip":
            ref = json.loads((root/"t/panels/development-00.json").read_bytes())
            assert all(r[k] == ref[k] for k in ("inputs","labels","metrics"))
            for k in ("head","full"):
                assert all(r[k][j] == ref[k][j] for j in ("order","rows"))
                assert r[k]["query"]["norm2"] == ref[k]["query"]["norm2"]
            for j in ("parts","gram","raw","centered","stored_bytes","fingerprints"):
                assert r["direction"][j] == ref["direction"][j]
        runs[json.dumps(r["run"],sort_keys=True)] = r["run"]["setup_s"]
        rows.append(charge(r))
        print(Path(path).stem, *(f"{x:.9f}" for x in rows[-1]))
    print(name,len(rows),"receipts",len(runs),"distinct run records")
    setup = fsum(runs.values())
    wall, stopped, billed, spare = map(fsum,zip(*rows,strict=True))
    print(f"wall {wall:.9f} stopped {stopped:.9f} tracked {billed:.9f} setup {setup:.9f} "
          f"tracked+setup {billed+setup:.9f} spare {spare:.9f}")


print("seconds by receipt: current_wall stopped_pair_and_save tracked_total current_wall_remainder")
group("development", [(f"panels/development-{i:02d}.json","development",i) for i in range(5)])
group("roundtrip", [("roundtrip.json","development",0)])
if n:
    group("audit", [(f"panels/audit-{i:02d}.json","audit",i) for i in range(n)])
print("Receipt consistency passed. Stopped work beyond the saved pair and save requires job logs.")
