"""Independent check of issued 64-row numerical receipts. Inputs are explicit paths.
Usage from artifacts/tc-overnight: python3.11 -B /path/to/panel.py t/development-00.json
"""
from hashlib import sha256
from itertools import combinations, product
import json
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
import sys

def digest(p):
    return sha256(Path(p).read_bytes()).hexdigest()

def close(a,b):
    assert isclose(a,b,rel_tol=2e-11,abs_tol=1e-11), (a,b)

def report(proposal, full):
    inversions=sum(full.index(i)>full.index(j) for i,j in combinations(proposal,2))
    hit=sum(i in full[:16] for i in proposal[:16])
    return dict(inversions=inversions,tau=1-inversions/1008,overlap=hit,recall=hit/16,
                exact_order=proposal==full,exact_set=hit==16,
                scores_at_equal_rank=sum(i==j for i,j in zip(proposal,full,strict=True)))

def checked_order(r):
    assert len(r["rows"])==64 and len(r["samples"])==16
    assert r["query"]["count"]==1
    q=r["query"]["norm2"]
    assert isfinite(q) and q>0
    scores=[]
    for norm,num,observed in r["rows"]:
        assert all(map(isfinite,(norm,num,observed))) and norm>0 and abs(observed)<1+1e-11
        scores.append(num/sqrt(q*norm))
        close(scores[-1],observed)
    order=sorted(range(64),key=scores.__getitem__,reverse=True)
    assert order==r["order"]
    assert all(batch["count"]==4 for batch in r["samples"])
    assert [i for b in r["samples"] for i in b["scored"]]==list(range(64))
    close(fsum(b["audit"] for b in r["samples"]),r["audit_s"])
    close(r["selection_s"]+r["audit_s"],r["elapsed_s"])
    assert r["query"]["wall"]+fsum(b["wall"] for b in r["samples"])<=r["selection_s"]+1e-6
    return order

def direction(r):
    assert r["stored_bytes"]==64*24*64*4*(5*896+1152)
    assert r["fingerprints"]==2*16*24
    assert len(r["parts"])==26
    G=r["gram"]
    for M in [G,*r["parts"]]:
        assert len(M)==3 and all(len(row)==3 for row in M)
        for i,j in product(range(3),repeat=2):
            close(M[i][j],M[j][i])
            assert M[i][i]>=0 and M[i][j]**2<=M[i][i]*M[j][j]*(1+1e-10)+1e-12
    for i,j in product(range(3),repeat=2):
        close(G[i][j],fsum(p[i][j] for p in r["parts"]))
    raw=G[1][2]/sqrt(G[1][1]*G[2][2]) if G[1][1]>0 and G[2][2]>0 else None
    num=fsum([G[1][2],G[0][0],-G[0][2],-G[1][0]])
    x,y=[fsum([G[i][i],G[0][0],-G[i][0],-G[0][i]]) for i in (1,2)]
    scale=max(G[i][i] for i in range(3))
    ratio=min(x,y)/scale if scale>0 else None
    centered=num/sqrt(x*y) if x>0 and y>0 else None
    for v,key in ((raw,"raw"),(centered,"centered")):
        if v is None:
            assert r[key] is None
        else:
            assert abs(v)<1+1e-10
            close(v,r[key])
    print("raw",raw,"centered",centered,"min centered squared norm / largest diagonal",ratio)
    return centered

def check(path):
    d=json.loads(path.read_text())
    print(path,digest(path))
    draws=json.loads(Path("plans/draws.json").read_text())
    task,idx,stage=d["subject"],d["idx"],d["stage"]
    assert draws[stage][idx]==task and d["first"]==["head","full"][idx%2]
    run=d["run"]
    assert run["threads"]==1 and run["batch"]==4 and run["num_params"]==494032768
    assert run["draw_sha256"]==digest("plans/draws.json")
    prior=json.loads(Path("t/development-gradient.json").read_text())
    for k in ("checkpoint","revision","data_sha256","guard_sha256","panels_sha256","label_ids"):
        assert run[k]==prior[k], k
    files=["t/night_data.py","t/night_score.py","t/night_direction.py","checks/night_guard.py",
           "t/night_metrics.py","t/night_panel.py","checks/one_cpu.sh"]
    assert run["source"]=={Path(f).name:digest(f) for f in files}
    assert run["first"]<=idx<run["through"]
    labels,inp=d["labels"],d["inputs"]
    assert len(labels)==inp["rows"]==65 and set(labels)<=set(run["label_ids"])
    assert inp["input_tokens"]<=min(inp["original_tokens"],64*65)
    assert inp["original_tokens"]-inp["input_tokens"]>=inp["truncated"]>=0
    assert inp["answer_counts"]=={str(v):labels.count(v) for v in set(labels)}
    print(stage,idx,task,"truncated",inp["truncated"],"/ 65 queries and candidates")
    head,full=[checked_order(d[k]) for k in ("head","full")]
    assert d["direction"]["write_s"]<=d["full"]["audit_s"]+1e-6
    billed=sum([d["head"]["elapsed_s"],d["full"]["elapsed_s"],d["direction"]["finish_s"],
                d["encode_s"],d["verdict_s"]])
    assert d["wall_s"]>=billed-1e-6
    print("receipt wall seconds",d["wall_s"],"remainder after nonoverlapping timers", d["wall_s"]-billed)
    centered=direction(d["direction"])
    label=sorted(range(64),key=lambda i:labels[i+1]!=labels[0])
    if task == prior["subject"]:
        close(d["head"]["query"]["norm2"],prior["tied"][0][0])
        q1=d["full"]["query"]["norm2"]
        q4=prior["norms"][0]
        print("same query full norm squared, batch 1 and 4",q1,q4,"relative change",q1/q4-1)
    print("same-label candidates among first 16 in head and full orders",
          [sum(labels[j+1]==labels[0] for j in order[:16]) for order in (head,full)])
    top=report(head,full)
    dr=draws["pilots"][task]
    inside=[x for x in dr["order"] if x in head[:16]][:10]
    outside=[x for x in dr["order"] if x in head[16:]][:22]
    crossing=sum(full.index(x)>full.index(y) for x,y in product(inside,outside))
    discord=sum((full.index(i)-full.index(j))*(head.index(i)-head.index(j))<0 for i,j in dr["pairs"])
    count=len({x for pair in dr["pairs"] for x in pair})
    endpoints=dict(top=top["recall"]>=.75,order=top["tau"]>=.5,direction=centered is not None and centered>=.8)
    endpoints["joint"]=endpoints["top"] and endpoints["direction"]
    tests=dict(rectangle=dict(probes=32,crossings=crossing,approve=crossing<=1),
               pairs=dict(probes=count,discordant=discord,approve=discord==0))
    verdict=dict(ranking=top,label_only=report(label,full),outcomes=endpoints,tests=tests,
                 matching_labels=labels[1:].count(labels[0]))
    assert d["metrics"]==verdict
    print("ranking",top)
    print("label only",verdict["label_only"])
    print("policies",tests,"outcomes",endpoints)
    print("recorded score, order, direction, probe and cost checks passed")

if __name__=="__main__":
    assert len(sys.argv)>1
    for name in sys.argv[1:]:
        check(Path(name))
