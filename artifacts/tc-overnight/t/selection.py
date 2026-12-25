"""Replay preregistered selection decisions and accounting without a model.

Run from any directory with Python 3.11+, assertions enabled. By default
require all 57 panels and the pre-final authorization. --seal checks the
audits and authorization only. --prefix is for progress checks, not reporting.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, fsum, isclose, isfinite, sqrt
from pathlib import Path
from statistics import fmean, median

from night_metrics import ENDPOINTS, evaluate, order
from night_extra import checks

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PANELS = HERE / "panels"
AUTH = HERE / "authorization.json"
PLAN = ROOT / "plans"
DRAWS = PLAN / "draws.json"
STAGES = ("development", "audit", "final")
SIZES = (5, 26, 26)
POLICY = dict(rectangle="top", pairs="order", uniform="order", weighted="order")
NAMES = ["embedding", "small"]+[f"block_{j:02d}" for j in range(24)]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def file(stage, i):
    return PANELS / f"{stage}-{i:02d}.json"


def setup():
    d = read(DRAWS)
    assert digest(DRAWS) == "b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec"
    assert digest(PLAN/"training.md") == d["training_plan_sha256"]
    assert [len(d[g]) for g in STAGES] == list(SIZES)
    assert set(d["pilots"]) == {s for g in STAGES for s in d[g]} and len(d["pilots"]) == 57
    for v in d["pilots"].values():
        assert sorted(v["order"]) == list(range(64))
        assert len(v["pairs"]) == 16 and all(0 <= i < j < 64 for i, j in v["pairs"])
    return d


def check_meta(r, d, stage, i):
    assert (r["stage"], r["idx"], r["subject"]) == (stage, i, d[stage][i])
    assert r["first"] == ("head","full")[i % 2]
    run = r["run"]
    code = {k:digest(HERE/k) for k in ("night_panel.py","night_score.py","night_direction.py",
                                      "night_metrics.py","night_data.py")}
    code.update({k:digest(ROOT/"checks"/k) for k in ("one_cpu.sh","night_guard.py")})
    assert run["source"] == code and run["draw_sha256"] == digest(DRAWS)
    assert run["num_params"] == 494032768 and run["threads"] == 1 and run["batch"] == 4
    assert run["first"] <= i < run["through"] <= len(d[stage])
    control = read(HERE/"development-gradient.json")
    for k in ("checkpoint","revision","panels_sha256","data_sha256","guard_sha256","label_ids"):
        assert control[k] == run[k], k
    if stage == "final":
        assert run["seal"] == digest(AUTH) and run["accept"] == read(AUTH)["accept"]
    else:
        assert "seal" not in run and "accept" not in run
    labels, inp = r["labels"], r["inputs"]
    assert inp["rows"] == len(labels) == 65 and set(labels) <= set(run["label_ids"])
    assert inp["answer_counts"] == {str(x):labels.count(x) for x in set(labels)}
    assert 0 < inp["input_tokens"] <= 65*64
    assert 0 <= inp["truncated"] <= min(65,inp["original_tokens"]-inp["input_tokens"])


def time_record(r):
    """Separate measured calls and interrupted prep. No allocation of lost time here."""
    cp = r.get("checkpoint", {})
    wall = r["wall_s"]
    earlier = 0.
    elapsed = r["head"]["elapsed_s"]+r["full"]["elapsed_s"]
    chunks = r.get("chunks",{})
    if chunks:
        assert not cp and chunks["source"] == digest(HERE/"night_chunks.py")
        tags = ["base"]+[f"gram-{j:02d}" for j in range(24)]
        for k in ("head","full"):
            tags += [k+"-query"]+[f"{k}-{j:02d}" for j in range(16)]
        parts = chunks["parts"]
        assert len(tags)==59 and set(parts)==set(tags)
        assert all(type(p["earlier"]) is bool and len(bytes.fromhex(p["digest"]))==32 and
                   min(p["seconds"],p["current_s"]) >= 0 and
                   (p["earlier"] or p["seconds"]<=p["current_s"]) for p in parts.values())
        assert wall+1e-6 >= fsum(p["current_s"] for p in parts.values()) + r["encode_s"] + r["verdict_s"]
        earlier = fsum(p["seconds"] for p in parts.values() if p["earlier"])
        assert isclose(earlier,chunks["carried_s"],abs_tol=1e-10)
    if cp:
        assert cp["source"] == digest(HERE/"night_resume.py")
        assert cp["score_pair_s"]+1e-7 >= elapsed and min(cp["save_s"],cp["restore_s"]) >= 0
        sl = cp["score_pair_s"] + cp["save_s"]
        earlier = sl if cp["resumed"] else 0.
        assert wall + earlier + 1e-6 >= (sl + cp["restore_s"] + r["direction"]["finish_s"]
                                         + r["encode_s"] + r["verdict_s"])
    assert wall + earlier + 1e-6 >= elapsed + r["direction"]["finish_s"] + r["encode_s"] + r["verdict_s"]
    for k in ("head","full"):
        x = r[k]
        assert len(x["samples"]) == 16 and x["query"]["count"] == 1
        assert [j for b in x["samples"] for j in b["scored"]] == list(range(64))
        assert all(b["count"] == 4 for b in x["samples"])
        assert isclose(x["audit_s"],fsum(b["audit"] for b in x["samples"]),abs_tol=1e-8)
        assert isclose(x["elapsed_s"],x["audit_s"]+x["selection_s"],abs_tol=1e-8)
        assert x["selection_s"]+1e-6 >= x["query"]["wall"]+fsum(b["wall"] for b in x["samples"])
    return dict(current=wall, prior_saved=earlier, combined=wall+earlier,
                encode=r["encode_s"], verdict=r["verdict_s"],
                head=r["head"]["selection_s"], full=r["full"]["selection_s"],
                full_extra=r["full"]["audit_s"], direction=r["direction"]["finish_s"],
                pair_save=cp.get("save_s",0.), pair_restore=cp.get("restore_s",0.),
                chunk_journal=fsum(p["current_s"] for p in chunks.get("parts",{}).values()))


def scores(x):
    q = x["query"]["norm2"]
    assert isfinite(q) and q > 0 and len(x["rows"]) == 64
    out = []
    for norm, dot, observed in x["rows"]:
        assert isfinite(norm) and norm > 0 and isfinite(dot)
        assert abs(observed) < 1.000000001 and isclose(observed,dot/sqrt(norm*q),abs_tol=1e-13)
        out.append(observed)
    assert x["order"] == order(out)
    return out


def components(m):
    """Centered squared norms, distance and cross inner product from second moments."""
    def v(i,j):
        return fsum((m[i][i],m[j][j],-m[i][j],-m[j][i]))
    for i in range(3):
        assert isfinite(m[i][i]) and m[i][i] >= 0
        for j in range(3):
            assert isclose(m[i][j],m[j][i],abs_tol=1e-10)
            assert m[i][j]**2 <= m[i][i]*m[j][j]*(1+1e-10)+1e-10
    xs = (v(0,1),v(0,2),v(1,2))
    assert min(xs) >= -1e-10*max(m[i][i] for i in range(3))
    return dict(head2=xs[0],full2=xs[1],distance2=xs[2],
                cross=fsum((m[1][2],m[0][0],-m[0][2],-m[1][0])))


def direction(x):
    gram, parts = x["gram"], x["parts"]
    assert len(parts) == len(NAMES) and x["fingerprints"] == 768
    assert x["stored_bytes"] == 64*24*64*4*(5*896+1152)
    for i in range(3):
        for j in range(3):
            assert isclose(gram[i][j],fsum(g[i][j] for g in parts),abs_tol=1e-10)
    allc, sub = components(gram), [components(g) for g in parts]
    for value,k in ((allc,"centered"),(dict(head2=gram[1][1],full2=gram[2][2],cross=gram[1][2]),"raw")):
        a,b = value["head2"],value["full2"]
        if min(a,b) <= 0:
            assert x[k] is None
        else:
            assert isclose(x[k],value["cross"]/sqrt(a*b),abs_tol=1e-10)
            assert abs(x[k]) <= 1+1e-10
    return dict(zip(NAMES,sub,strict=True))


def padded(n):
    return 4*((n+3)//4)


def calls(method, check):
    """Model the recorded order of live calls. Padding is physical, per call, excluding queries."""
    n = check["probes"]
    assert 0 < n < 64
    prior, use = method in ("pairs","uniform"), check["approve"]
    rem = 64-n
    return dict(full_query=1, head_query=int(not prior), full_pilot=n,
                full_fallback=0 if use else rem, head_only=rem*int(use) if prior else 64,
                physical_full=padded(n)+(0 if use else padded(rem)),
                physical_head=padded(rem)*int(use) if prior else 64, folded_head=n if prior else 0)


def panel(d, stage, i):
    p = file(stage,i)
    r = read(p)
    check_meta(r,d,stage,i)
    h, f = [scores(r[k]) for k in ("head","full")]
    sub = direction(r["direction"])
    pilot = d["pilots"][r["subject"]]
    truth = evaluate(h,f,r["labels"],pilot,r["direction"]["centered"])
    assert truth == r["metrics"]
    gates = {**truth.pop("tests"),**checks(h,f,pilot)}
    match = {j for j,k in enumerate(r["labels"][1:]) if k == r["labels"][0]}
    assert len(match) == truth["matching_labels"]
    counts = {k:len(match & set(r[k]["order"][:16])) for k in ("head","full")}
    group = tuple(r["run"][k] for k in ("first","through","setup_s"))
    return dict(idx=i,stage=stage,task=r["subject"],sha256=digest(p),**truth,
                raw=r["direction"]["raw"],centered=r["direction"]["centered"],
                labels_in_top=counts,inputs=r["inputs"],gates=gates,
                calls={k:calls(k,x) for k,x in gates.items()},
                seconds=time_record(r),setup_group=group,components=sub)


def stats(values):
    data = [v for v in values if v is not None]
    if not data:
        return dict(defined=0)
    return dict(defined=len(data),mean=fmean(data),median=median(data),min=min(data),max=max(data))


def totals(rows):
    assert rows and all(set(r)==set(rows[0]) for r in rows)
    return {k:sum(x[k] for x in rows) for k in rows[0]}


def performance(rs, field):
    return dict(**{k:stats([r[field][k] for r in rs]) for k in ("recall","tau","overlap")},
                exact_set=sum(r[field]["exact_set"] for r in rs),
                exact_order=sum(r[field]["exact_order"] for r in rs),
                passes_top=sum(r[field]["overlap"] >= 12 for r in rs),
                passes_order=sum(r[field]["inversions"] <= 504 for r in rs))


def risk(rs, target, approve):
    issued = [r for r in rs if approve(r)]
    bad = [r["task"] for r in issued if not r["outcomes"][target]]
    missed = [r["task"] for r in rs if not r["outcomes"][target]]
    return dict(target=target,attempts=len(rs),assured=len(issued),fallback=len(rs)-len(issued),
                wrong=len(bad),wrong_tasks=bad,head_failures=missed,coverage=len(issued)/len(rs),
                wrong_per_attempt=len(bad)/len(rs),wrong_given_pass=len(bad)/len(issued) if issued else None)


def summarize(rs):
    assert rs
    t = totals([r["seconds"] for r in rs])
    groups = {r["setup_group"] for r in rs}
    decisions = {k:dict(**risk(rs,target,lambda r:r["gates"][k]["approve"]),
                        calls=totals([r["calls"][k] for r in rs])) for k,target in POLICY.items()}
    partials = {k:totals([r["components"][k] for r in rs]) for k in NAMES}
    den = totals(list(partials.values()))
    shares = {k:{m:g[m]/den[m] if den[m] > 0 else None for m in ("head2","full2","distance2")}
              for k,g in partials.items()}
    return dict(n=len(rs),rank=performance(rs,"ranking"),labels=performance(rs,"label_only"),
                **{k:stats([r[k] for r in rs]) for k in ("centered","raw")},
                head_always={k:risk(rs,k,lambda r:True) for k in ENDPOINTS},sampling=decisions,
                truncated=sum(r["inputs"]["truncated"] for r in rs),examples=65*len(rs),
                matching_counts=dict(sorted(Counter(r["matching_labels"] for r in rs).items())),
                all_possible_matches={k:sum(r["labels_in_top"][k]==min(16,r["matching_labels"])
                                            for r in rs) for k in ("head","full")},
                components_sums=partials,component_shares=shares,
                seconds=t,setup_s=fsum(x[2] for x in groups),setups=len(groups),
                paired_ratio=stats([r["seconds"]["head"]/r["seconds"]["full"] for r in rs]))


def authorization(rs):
    assert len(rs) == 26 and all(r["stage"]=="audit" and r["idx"]==i for i,r in enumerate(rs))
    ok = {k:all(r["outcomes"][k] for r in rs) for k in ENDPOINTS}
    supplied = read(AUTH)
    assert supplied == dict(accept=ok,pilots={r["task"]:r["sha256"] for r in rs},
                            draw_sha256=digest(DRAWS),source=read(file("audit",0))["run"]["source"])
    miss = Fraction(comb(46,26),comb(52,26))
    assert 4*miss < Fraction(1,20)
    return dict(sha256=digest(AUTH),accept=ok,fixed_six_miss_bound=str(miss),
                simultaneous_false_bank_bound=str(4*miss))


def study():
    d = setup()
    previous = {s:[panel(d,s,i) for i in range(len(d[s]))] for s in STAGES[:2]}
    lock = authorization(previous["audit"])
    runs = {**previous,"final":[panel(d,"final",i) for i in range(26)]}
    totals_by_stage = {s:summarize(rs) for s,rs in runs.items()}
    test = runs["final"]
    au, te = (totals_by_stage[s]["seconds"] for s in ("audit","final"))
    base = au["full"] + te["full"] + au["encode"] + te["encode"]
    bank = {}
    for k,allowed in lock["accept"].items():
        choice = "head" if allowed else "full"
        cost = te[choice]+te["encode"]
        bank[k] = dict(**risk(test,k,lambda r:allowed),final_seconds=cost,
                       audit_and_final_seconds=au["combined"]+cost,
                       audit_and_final_vs_full=(au["combined"]+cost)/base)
    return dict(authorization=lock,bank=bank,full_52_seconds=base,summary=totals_by_stage,rows=runs)


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    ap = argparse.ArgumentParser(description=__doc__)
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--prefix",choices=STAGES)
    modes.add_argument("--seal",action="store_true")
    a = ap.parse_args()
    if a.prefix or a.seal:
        d = setup()
        stage = a.prefix or "audit"
        rows = []
        for i in range(len(d[stage])):
            if a.prefix and not file(stage,i).exists():
                break
            rows.append(panel(d,stage,i))
        result = authorization(rows) if a.seal else summarize(rows)
    else:
        result = study()
    print(json.dumps(result,sort_keys=True,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
