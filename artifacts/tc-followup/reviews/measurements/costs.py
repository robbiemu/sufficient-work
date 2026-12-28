"""Check the timing table from per-call keys, decisions and elapsed seconds."""
from collections import defaultdict
from itertools import combinations
from math import fsum

from recount import O, P, S, X, read

assert __debug__
pairs = defaultdict(list)
universe = set(range(64))


def order(values):
    return sorted(map(int, values), key=lambda i: (-values[str(i)], i))


def verify(label, direct, scores, sample, rules, reported, result, seconds):
    # Each policy shares the baseline's full keys on every row paid for.
    f = scores["full"]
    assert set(map(int,direct)) == universe and all(v == direct[i] for i,v in f.items())
    assert len(set(sample)) == len(sample) == 32
    assert min(seconds) > 0
    choice = "full"
    x = {j:i for i,j in enumerate(order(f))}
    for method, limit in rules:
        y = {j:i for i,j in enumerate(order(scores[method]))}
        m = sum((x[i]<x[j]) != (y[i]<y[j]) for i,j in combinations(sample,2))
        if m <= limit:
            choice = method
            break
    assert choice == reported and result == order(scores[choice])
    for method,v in scores.items():
        assert set(map(int,v)) == (universe if method==choice else set(sample))
    pairs[label].append((choice!="full", len(f), *seconds))


qdraw = read(O/"plans/draws.json")["pilots"]
qpath = O/"t/timings"
for rotation in [0,1]:
    for i in range(8):
        a,b = [read(qpath/f"timing-{rotation}-{i:02}-{m}.json") for m in ["full","uniform"]]
        assert a["panel"] == b["panel"] and a["run"]["threads"] == b["run"]["threads"] == 1
        assert set(a["queries"]) == set(b["queries"]) == {"full"}
        assert b["physical"] == {"full":len(b["full"]), "head":64-len(b["full"])}
        verify("Qwen audit", a["full"], {k:b[k] for k in ["full","head"]},
               qdraw[b["subject"]]["order"][:32], [("head",48)],
               b["using"], b["ranking"], (a["elapsed_s"],b["elapsed_s"]))

draw = read(P/"draws.json")
other = defaultdict(float)
for folder in ["timings","attention-clock"]:
    for r in [1,2]:
        for i in range(16):
            a,b = [read(S/folder/f"{r}-{i:02}-{m}.json") for m in ["full","kendall"]]
            assert a["name"] == b["name"]
            f,z = a["measurement"],b["measurement"]
            assert z["probe"] == draw[b["name"]]["kendall"][:32]
            verify(folder,f["full"],{k:z[k] for k in ["full","head"]},z["probe"],
                   [("head",48)],"head" if z["approved"] else "full",z["result"],
                   (f["seconds"],z["seconds"]))
            if folder == "timings":
                for m in ["recall","direction"]:
                    t = read(S/folder/f"{r}-{i:02}-{m}.json")["measurement"]
                    assert not t["approved"] and t["full"] == f["full"] and t["result"] == f["result"]
                    other[m] += t["seconds"]

tdraw = read(P/"transfer-draws.json")
fdraw = read(P/"fresh-draws.json")
program = 0
for size in ["70","160"]:
    for r in [1,2]:
        for kind in ["common","quartz","program","wiki"]:
            for j in range(2):
                key = kind+str(j)
                stem = f"{size}-{r}-{key}-"
                a = read(S/"transfer-clock"/(stem+"full.json"))
                for m in ["pilot","adaptive"]:
                    z = read(S/"transfer-clock"/(stem+m+".json"))
                    assert z["sample"] == tdraw[key+"-single"]["kendall"][:32]
                    rules = [("attention",48)] if m=="pilot" else [("head",25),("attention",40),("suffix",25)]
                    verify(size+" "+m,a["scores"]["full"],z["scores"],z["sample"],rules,
                           z["method"],z["result"],(a["seconds"],z["seconds"]))
                    if size=="160" and key=="program0" and m=="adaptive":
                        program += a["seconds"]-z["seconds"]
    for r in ["first","second"]:
        for key in fdraw:
            a,b = [read(S/"fresh"/f"{size}-{key}-{r}-{m}.json.gz") for m in ["full","policy"]]
            assert b["sample"] == fdraw[key]["single"][:32]
            verify(size+" fresh",a["full"],{k:b[k] for k in ["full","proxy"]},
                   b["sample"],[("proxy",48)],"proxy" if b["pilot"] else "full",b["order"],
                   (a["cost"],b["cost"]))

table = (X/"reports/measurements.md").read_text().split("## Resident cost")[1]
labels = ["Qwen audit","timings","attention-clock","70 pilot","70 adaptive",
          "160 pilot","160 adaptive","70 fresh","160 fresh"]
for label in labels:
    calls = pairs[label]
    accepted,n,a,b = map(fsum,zip(*calls))
    ncall = len(calls)
    cells = [str(ncall//2), f"{accepted:.0f}/{ncall}", f"{n:,.0f}", f"{a:.3f}", f"{b:.3f}",
             f"{100*(1-b/a):.2f}%".replace("-","−")]
    assert "| "+" | ".join(cells)+" |" in table
    print(label,*cells)
print("program0",f"{program:.6f}","other primary",{k:round(v,6) for k,v in other.items()})

# Rebuild the distinct accounting comparison with full and carried audit work.
audit = direct = head = 0
for stage in ["audit","final"]:
    for i in range(26):
        z = read(O/"t/panels"/f"{stage}-{i:02}.json")
        direct += z["encode_s"]+z["full"]["selection_s"]
        if stage=="final":
            head += z["encode_s"]+z["head"]["selection_s"]
        else:
            audit += z["wall_s"]
            audit += sum(r["seconds"] for r in z.get("chunks",{}).get("parts",{}).values() if r["earlier"])
            cp = z.get("checkpoint",{})
            if cp.get("resumed"):
                audit += cp["score_pair_s"]+cp["save_s"]
print("Qwen audit, final head, total, direct, ratio",*[round(v,6) for v in
      (audit,head,audit+head,direct,(audit+head)/direct)])
