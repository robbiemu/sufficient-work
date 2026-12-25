"""Exact physical budget queries from saved additive cost tables.

Example: python3.11 -B shared/budget.py 11 middle --policy tile
A user-supplied bound is in squared product-error units, not normalized ticks.
No network, numerical library, weights or activations are required.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

from frontier import (at, curve_digest, deterministic, evaluate, expected, grouped,
                      reduce_choices, verify_choice)

TABLES = Path(__file__).resolve().parent/"tables"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def ticks(costs):
    return costs["gcd"]*F(2)**costs["unit"]


@lru_cache(None)
def receipts():
    out = {}
    for p in sorted(TABLES.glob("quant*.out")):
        for line in p.read_text().splitlines():
            item = json.loads(line)
            i = item["pos"]
            assert i not in out and item["file"] == f"projection-{i:03d}.json.gz"
            out[i] = item
    return out


def load(i):
    meta = receipts()[i]
    data = (TABLES/meta["file"]).read_bytes()
    assert sha256(data).hexdigest()==meta["sha256"] and len(data)==meta["compressed_bytes"]
    raw = gzip.decompress(data)
    assert len(raw)==meta["source_bytes"]
    rec = json.loads(raw)
    assert rec["pos"]==i and rec["run"]["capture"]==digest(TABLES/"capture.json")
    return rec


def read_points(r,key):
    points = [(b,a,int(m,16)) for b,a,m in r[key]]
    digest_name = "mixed_sha256" if key=="expected" else "deterministic_sha256"
    assert curve_digest(points)==r[digest_name]
    return points


def select(rec,policy,bound,rebuild=False):
    if policy not in ("tile","tile-mean","row","row-mean"):
        raise ValueError("unknown policy")
    y = ticks(rec["costs"])
    key = "tiled" if policy.startswith("tile") else "row"
    mix = policy.endswith("-mean")
    r = rec["results"][key]
    table = grouped(rec["costs"]["rows"],r["width"])
    base,steps = reduce_choices(table)
    hull = expected(base,steps)
    assert curve_digest(hull) == r["mixed_sha256"]
    lo,hi = hull[0][0],hull[-1][0]
    presets = dict(first=lo,last=hi,below=lo-1,middle=F(lo+hi,2),
                   absmax=r["absmax"][0],clipped=r["clipped"][0])
    budget = F(presets[bound]) if bound in presets else F(bound)/y
    info = dict(pos=rec["pos"],layer=rec["layer"],projection=rec["name"],policy=policy,
                max_second=str(budget*y),first_feasible_second=str(lo*y),units=str(y),
                blocks=len(table),width=r["width"],w_bits=rec["w_bits"],x_bits=rec["x_bits"])
    if budget < lo:
        verify_choice(table,budget,None)
        return dict(**info,status="infeasible")
    relaxed = at(hull,budget,True)
    verify_choice(table,budget,relaxed)
    if mix or len(relaxed[1])==1:
        answer = relaxed
    elif key=="tiled":
        answer = at(read_points(r,"deterministic"),budget)
    elif r["completed"] and rebuild:
        points,work = deterministic(base,steps,r["start_slots"]-r["reserve"],r["start_work"])
        assert work["expanded"]==r["expanded"] and curve_digest(points)==r["deterministic_sha256"]
        answer = at(points,budget)
    else:
        witness = at(hull,budget)
        verify_choice(table,budget,witness)
        why = "run with --rebuild-row on a measurement host" if r["completed"] else "original row search capped"
        return dict(**info,status="unresolved",reason=why,lower_first=str(y*relaxed[0]),
                    feasible_first=str(y*witness[0]),feasible_mask_hex=format(witness[1][0][0],"x"))
    verify_choice(table,budget,answer)
    assert mix or len(answer[1])==1
    modes = []
    for mask,prob in answer[1]:
        b,a,_ = evaluate(table,mask)
        modes.append(dict(probability=str(prob),mask_hex=format(mask,"x"),
                          first=str(a*y),second=str(b*y)))
    return dict(**info,status="optimal",first_error=str(y*answer[0]),
                second_error=str(sum(F(z["probability"])*F(z["second"]) for z in modes)),modes=modes)


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index",type=int,help="measurement order, 0 through 167")
    parser.add_argument("budget",help="rational SSE or first, last, below, middle, absmax, clipped")
    parser.add_argument("--policy",choices=["tile","tile-mean","row","row-mean"],default="tile")
    parser.add_argument("--rebuild-row",action="store_true",
                        help="regenerate a previously completed large row staircase. May be expensive")
    args = parser.parse_args()
    if not 0<=args.index<168:
        parser.error("index out of range")
    print(json.dumps(select(load(args.index),args.policy,args.budget,args.rebuild_row),
                     sort_keys=True,indent=2))


if __name__=="__main__":
    main()
