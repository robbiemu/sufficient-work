"""Dependency-injected score oracle for live policy control flow. No timing claims."""
from collections import Counter
from contextlib import contextmanager
from itertools import product
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json

import night_deploy as live
from night_metrics import evaluate, order


@contextmanager
def strict_mock(h, f):
    done = {"head":set(), "full":set()}
    queries = set()
    readout = SimpleNamespace(dot=lambda other:1.)
    query_obj = SimpleNamespace(emb=SimpleNamespace(readout=readout))
    def query(model, rows, full):
        mode = "full" if full else "head"
        assert mode not in queries
        queries.add(mode)
        return (query_obj if full else readout), 1., {}
    def batches(model, rows, q, norm, ids, full, folded=None):
        assert q is (query_obj if full else readout)
        mode = "full" if full else "head"
        assert ((mode in queries) or (not full and "full" in queries)) and len(set(ids)) == len(ids)
        assert not set(ids) & done[mode]
        done[mode].update(ids)
        if folded is not None:
            assert full and not done["head"]
            folded.extend(h[i] for i in ids)
            done["head"].update(ids)
        v = f if full else h
        return {i:[1.,1.,v[i]] for i in ids}, [dict(count=4) for _ in range(0,len(ids),4)]
    with patch.object(live, "query", query), patch.object(live, "batches", batches):
        yield done, queries


def canonical(h, f, draws):
    x = {name:dict(rows=[[1.,1.,v] for v in a], order=order(a))
         for name,a in [("head",h), ("full",f)]}
    return dict(**x, metrics=evaluate(h,f,[0]*65,draws,1.))


def check(panel, draws):
    h,f = [[r[-1] for r in panel[k]["rows"]] for k in ("head","full")]
    for name in live.METHODS:
        with strict_mock(h,f) as (done, queries):
            result = live.run(None, [], draws, name)
            valid = live.validate(result, panel, draws)
            assert all(valid[x] for x in ("same_order","same_method","same_rule"))
            for k in ("head","full"):
                assert valid[k]["same_restriction"] and valid[k]["changed"] == 0
                assert done[k] == set(result[k])
            if name in ("pairs","uniform"):
                assert queries == {"full"}
            if name in ("rectangle","weighted"):
                assert queries == {"head","full"} and len(done["head"]) == 64
            assert result["physical"]["full"] >= len(done["full"])
            gate = result["gate"]
            if gate is not None:
                assert len(done["full"]) == (gate["probes"] if gate["approve"] else 64)
            yield (name,result["using"])


def main():
    folder = Path(__file__).resolve().parent
    draw = json.loads((folder.parent/"plans"/"draws.json").read_bytes())
    counts = Counter()
    for i,rot in product(range(8),range(3)):
        assert sorted(live.turn(i,rot)) == sorted(live.METHODS)
    for i,subject in enumerate(draw["development"]):
        d = draw["pilots"][subject]
        panel = json.loads((folder/f"panels/development-{i:02d}.json").read_bytes())
        counts.update(check(panel,d))
        for h,f in [([0]*64,[0]*64),(list(range(64)),list(reversed(range(64)))),
                    ([i%2 for i in range(64)],[i//3 for i in range(64)])]:
            counts.update(check(canonical(h,f,d),d))
    print(sum(counts.values()),"standalone decisions")
    for method in live.METHODS:
        print(method, "head", counts[method,"head"], "full",counts[method,"full"])
        if method not in ("head","full"):
            assert counts[method,"head"] and counts[method,"full"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
