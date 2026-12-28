"""Replay every sampled score, decision, ranking and acquisition in the transfer bank."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import policy as p
from evaluate import emit, poll
import transfer_policy as tp

HERE = Path(__file__).parent
PLANS = HERE.parent/"plans"
METHODS = ("full", "pilot", "adaptive")


def verify_keys(rec, g, draw):
    sample = [] if rec["policy"] == "full" else draw["kendall"][:32]
    full = p.score(g.sum(0), "single")
    scores = {k: p.score(g[v].sum(0), "single") for k, v in tp.indices((len(g)-3)//2).items()}
    if not sample:
        choice, counts = "full", {}
    else:
        choice, counts = tp.decide(full, scores, sample, rec["policy"])
    assert (choice, counts, sample) == (rec["method"], rec["pairs"], rec["sample"])
    scores["full"] = full
    assert rec["result"] == p.order(scores[choice])
    wanted = {"full"}
    if sample:
        wanted |= {"attention"} if rec["policy"] == "pilot" else set(tp.CUTS)
    assert set(rec["scores"]) == wanted
    errors = []
    for key, data in rec["scores"].items():
        subset = {int(i): v for i, v in data.items()}
        assert set(subset) == (set(range(64)) if key == choice else set(sample))
        assert p.order(subset, subset) == p.order(scores[key], subset)
        errors.extend(abs(v-scores[key][i]) for i, v in subset.items())
    assert max(errors) < 1e-8
    return float(max(errors)), len(errors)


def verify_decisions(saved, replay):
    if isinstance(saved, (list, dict)):
        assert type(replay) == type(saved) and len(replay) == len(saved)
        for k in saved if isinstance(saved, dict) else range(len(saved)):
            verify_decisions(saved[k], replay[k])
    elif isinstance(saved, float):
        assert np.isclose(saved, replay, rtol=1e-10, atol=1e-12)
    else:
        assert saved == replay


def provenance(root, code):
    for name, pin in code.items():
        for folder in (HERE, root, PLANS, HERE.parent/"worker", HERE.parents[1]/"tc-overnight"/"checks"):
            path = folder/name
            if path.is_file():
                assert sha256(path.read_bytes()).hexdigest() == pin, name
                break
        else:
            raise ValueError(name)


def replay(root, tag, draws, rotations):
    p.GROUPS = tp.labels(tp.MODELS[tag])
    measures = []
    checks, outcomes, elapsed, sources = {}, {}, {}, {}
    for key in ["dev0", *tp.keys()]:
        poll()
        filename = root/"transfer"/f"{tag}-{key}.json.gz"
        rec, g = p.read(filename)
        assert rec["model"] == tag and rec["key"] == key and rec["ids"] == list(range(68))
        provenance(root, rec["code"])
        sources[key] = sha256(filename.read_bytes()).hexdigest()
        elapsed[key] = rec["seconds"]
        if key.endswith("0"):
            check = rec["audit"]
            ix = check["ids"]
            assert ix == [0, 1, 16, 63, 64, 65, 66, 67]
            assert check["losses"] == [rec["losses"][i] for i in ix]
            t = np.triu_indices(len(ix))
            ref = g[:, ix, :][:, :, ix]
            direct = np.empty_like(ref)
            direct[:, *t] = direct[:, t[1], t[0]] = check["direct"]
            for method, idx in dict(full=list(range(len(g))), **tp.indices(tp.MODELS[tag])).items():
                a, b = ref[idx].sum(0), direct[idx].sum(0)
                d = np.diag(a)
                result = float((abs(a-b)/np.sqrt(d[:, None]*d[None, :])).max())
                assert abs(result-check["errors"][method]["all"]) < 1e-13
                checks[f"{key}-{method}"] = result
        else:
            assert rec["audit"] is None
        outcomes[key] = {}
        for q in p.QUERIES:
            data = tp.evaluate(g, draws[key+"-"+q], q)
            verify_decisions(rec["requests"][q], data)
            outcomes[key][q] = data
        if key not in tp.keys(2):
            continue
        for r in rotations:
            for policy in METHODS:
                path = root/"transfer-clock"/f"{tag}-{r}-{key}-{policy}.json"
                z = json.loads(path.read_bytes())
                assert z["key"] == key and z["rotation"] == r and z["model"] == tag
                assert z["policy"] == policy and 0 < z["query_s"] < z["seconds"]
                assert z["draw_s"] >= 0
                provenance(root, z["code"])
                e, n = verify_keys(z, g, draws[key+"-single"])
                measures.append(dict(key=key, rotation=r, policy=policy, selected=z["method"],
                    error=e, n=n, seconds=z["seconds"], draws=z["draw_s"], query=z["query_s"],
                    sha256=sha256(path.read_bytes()).hexdigest()))
    summary, actions = {}, {}
    for scope in (*tp.KINDS, "all"):
        keys = [k for k in tp.keys() if scope == "all" or k[:-1] == scope]
        summary[scope] = {q: tp.summarize([outcomes[k][q] for k in keys]) for q in p.QUERIES}
    for k in tp.keys():
        for q, result in outcomes[k].items():
            actions[k+"-"+q] = dict(adaptive=result["adaptive"], ties=result["full_ties"])
            for method in tp.CUTS:
                d = result[method]
                actions[k+"-"+q][method] = dict(targets=d["targets"], ties=d["ties"],
                    energy=d["query_share"], pilot=d["decision"]["kendall"]["approved"])
    clocks = {}
    if measures:
        ref = {(z["rotation"], z["key"]): z["seconds"] for z in measures if z["policy"] == "full"}
        for r in [*rotations, "all"]:
            by = {}
            for method in METHODS:
                sample = [z for z in measures if z["policy"] == method and r in ("all", z["rotation"])]
                by[method] = dict(n=len(sample), seconds=sum(z["seconds"] for z in sample),
                    faster=sum(z["seconds"] < ref[z["rotation"], z["key"]] for z in sample),
                    depths=dict(Counter(z["selected"] for z in sample)),
                    keys=sum(z["n"] for z in sample), max_error=max(z["error"] for z in sample))
            clocks[str(r)] = by
    return dict(summary=summary, decisions=actions, explicit=checks, clocks=clocks,
                times=measures, acquisition=elapsed, inputs=sources, risk=str(tp.RISK))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--models", nargs="+", default=list(tp.MODELS))
    ap.add_argument("--rotations", nargs="*", type=int, default=[1, 2])
    a = ap.parse_args()
    draws = json.loads((PLANS/"transfer-draws.json").read_bytes())
    a.out.mkdir(exist_ok=True, parents=True)
    for tag in a.models:
        data = replay(a.root, tag, draws, a.rotations)
        emit(a.out/f"transfer-{tag}.json", data)
        print(tag, "explicit max", max(data["explicit"].values()))
        for q, z in data["summary"]["all"].items():
            print(tag, q, z["adaptive"])
            for method in tp.CUTS:
                print(method, "tau,recall,center,exact", *[z[method][r]["good"]
                      for r in ("kendall", "recall", "direction", "exact")], "released/wrong",
                      z[method]["kendall"]["approved"], z[method]["kendall"]["wrong"])
        print(tag, data["clocks"].get("all"))


if __name__ == "__main__":
    assert __debug__
    main()
