"""Rebuild the policy decisions from stored cells, without weights, network or NumPy.

Layer files can be checked as they complete. The default mode requires all
layers in all cohorts, including the 16 GiB replication and all body hashes.
"""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

from check_frontier import check
from cohort import PAIRS, LAYOUT, budgets
from decisions import loss_sketch
from inputs import HERE, admission, capture, check_files, read, script
from service import METHODS
from transcript import replay


MODELS = {**LAYOUT, "qwen7": (28, "model.layers", {
    "q_proj": ("self_attn","qkv",3584,3584), "k_proj": ("self_attn","qkv",512,3584),
    "v_proj": ("self_attn","qkv",512,3584), "o_proj": ("self_attn","o",3584,3584),
    "gate_proj": ("mlp","gate_up",18944,3584), "up_proj": ("mlp","gate_up",18944,3584),
    "down_proj": ("mlp","down",3584,18944)})}


def layout(model, stage):
    depth, _, groups = MODELS[model]
    dev = [0,depth//2]
    order = [*dev,*(i for i in range(depth) if i not in dev)]
    for j,i in enumerate(order):
        if ("dev" if i in dev else "hold") == stage:
            yield i,j*len(groups),groups


def path(root, kind, model, i, split=None):
    key = f"{kind}-{model}" + (f"-{split}" if split else "")
    return root/key/f"layer-{i:02}.json.gz"


def read_ref(root, model, split, i, capture_pin):
    ref, code = read(path(root,"oracle",model,i,split))
    assert (ref["model"],ref["cohort"],ref["layer"],ref["capture"]) == (model,split,i,capture_pin)
    check_files(ref["source"])
    assert set(ref["maps"]) == set(MODELS[model][2])
    return ref, code


def masks(gold, model, split, pos, m, k):
    table = gold["table"]
    assert len(table)*64 == m
    verified = check(table,gold["curve"])
    assert verified["ok"], verified
    assert gold["cap"] is None and gold["floor"] == gold["curve"][0][0]
    assert gold["floor"] == sum(min(u[1],v[1]) for u,v in table)
    # Construct the two offsets and signed changes independently of the
    # grouped-coefficients helper used by the worker.
    offsets = [sum(u[j] for u,_ in table) for j in (0,1)]
    steps = [v[j]-u[j] for u,v in table for j in (0,1)]
    packet = loss_sketch.pack(m,k,offsets,steps)
    assert len(packet) == gold["packet_bytes"] and sha256(packet).hexdigest() == gold["packet"]
    if model == "qwen" and split == "prior":
        assert (loss_sketch.BANK/f"projection-{pos:03}.q4").read_bytes() == packet
    return verified


def source_files(src, build):
    check_files(src["scripts"])
    assert src["build"] == build


def prove_floor(prev, old, coords, shape):
    assert prev["pos"] == coords and tuple(prev["shape"]) == shape
    assert prev["floor"] == old["floor"]
    if "packet" in prev:
        assert prev["packet"] == old["packet"]
        assert prev["second_offset"] == sum(a[1] for a,b in old["table"])
        assert prev["second_delta"] == [b[1]-a[1] for a,b in old["table"]]
    else:
        assert prev["second"] == [[a[1],b[1]] for a,b in old["table"]]
        assert prev["call"]["side"] == "second" and prev["call"]["mode"] == "exact"
        assert prev["load"]["converted"] == old["load"]["converted"]
    w = prev["witness"]
    assert 0 <= w < (1 << len(old["table"]))
    assert sum(pair[w>>i & 1][1] for i,pair in enumerate(old["table"])) == prev["floor"]


def arm_order(position,r):
    n = len(METHODS)
    start = (position + (r//2)*(n//2)) % n
    result = METHODS[start:] + METHODS[:start]
    return result if r%2 == 0 else result[::-1]


def layer(root, model, split, layer, offset, groups, setup, capture_pin, earlier, tally):
    routes, policy, build = setup
    route = routes[model]["route"]
    ref, code = read_ref(root,model,split,layer,capture_pin)
    baseline, pre = read_ref(root,model,"prior",layer,earlier) if split == "refresh" else (ref,code)
    prev, before = read(path(root,"previous",model,layer))
    z, _ = read(path(root,"trial",model,layer,split))
    assert z["policy"] == policy
    assert z["prior_oracle"] == pre and z["prior"] == before and z["oracle"] == code
    assert prev["capture"] == (None if model == "qwen" else earlier)
    check_files(prev["source"]["previous"])
    if model == "qwen":
        check_files({"qwen-pins.json":prev["source"]["qwen_pins"]})
    else:
        source_files(prev["source"],build)
    source_files(z["source"],build)
    assert z["capture"] == capture_pin
    for obj, tag, key in [(prev,"prior","maps"),(z,split,"rows")]:
        assert (obj["layer"],obj["model"],obj["cohort"],obj["route"]) == (layer,model,tag,route)
        assert set(obj[key]) == set(groups)
    seen = set()
    tally["layers"] += 1
    assert z["elapsed_ns"] >= z["journal_write_ns"] + z["journal_read_ns"]
    for pos,(name,(_,group,m,k)) in enumerate(groups.items(),offset):
        prior = baseline["maps"][name]
        prove_floor(prev["maps"][name],prior,pos,(m,k))
        item = z["rows"][name]
        gold = ref["maps"][name]
        assert item["pos"] == pos and len(item["passes"]) == 4
        check_result = masks(gold,model,split,pos,m,k)
        tally[check_result["method"]] += 1
        tally["knots"] += len(gold["curve"])
        tally["tiles"] += len(gold["table"])
        tally["maps"] += 1
        assert not item.get("oracle_cap")
        for k0 in ("source","converted","bytes","dtype"):
            assert gold["load"][k0] == item["load"][k0] == prior["load"][k0]
        asks = budgets(prior["floor"])
        stress = [b+e for b,_,_ in gold["curve"] for e in (-1,0,1)]
        assert len(asks) == 64 and item["stress_count"] == len(stress)
        occupied = set()
        for r, trial in enumerate(item["passes"]):
            assert tuple(a["method"] for a in trial) == arm_order(pos,r)
            for row in trial:
                assert row["cache_miss"] == (group not in seen)
                tally["cells"] += replay(row,item["bounded"],gold,m,k,model=="qwen7",asks,stress)
                for call, fn in zip(row["calls"],row["cells"],strict=True):
                    if call["mode"] != "exact":
                        occupied.add(fn["pin"])
                if row["method"] == "float":
                    tally["float_wrong"] += len(row["wrong"])
                    tally["float_stress_wrong"] += len(row["stress_wrong"])
                else:
                    tally["ordinary"] += len(asks)
                    tally["boundary"] += len(stress)
        assert occupied == set(item["bounded"])
        seen.add(group)
    assert len(seen) == 4


def validate(root, models, splits, stages, plan_dir):
    build, digest = read(root/"build.json")
    check_files(build["sources"])
    config, policy = read(plan_dir/"routes.json")
    if "qwen7" in models:
        admission(root)
    for model in models:
        pilots = []
        for i,_,groups in layout(model,"dev"):
            obj, sha = read(root/f"pilot-{model}-{i}.json.gz")
            assert (obj["model"],obj["layer"]) == (model,i) and set(obj["rows"]) == set(groups)
            source_files(obj["source"],digest)
            check_files({"pilot.py":obj["source"]["pilot"]})
            assert obj["capture"] == capture(root,model,"prior")[1]
            assert obj["oracle"] == read(path(root,"oracle",model,i,"prior"))[1]
            pilots.append(sha)
        assert pilots == config[model]["pilot"]
        prior, earlier = capture(root,model,"prior")
        for split in splits:
            current, code = capture(root,model,split)
            assert current["checkpoint_pins"] == prior["checkpoint_pins"]
            for stage in stages:
                tally = Counter()
                for i,offset,groups in layout(model,stage):
                    layer(root,model,split,i,offset,groups,(config,policy,digest),code,earlier,tally)
                print(model,split,stage,json.dumps(tally,sort_keys=True),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE/"receipts")
    p.add_argument("--plan",type=Path,default=HERE)
    p.add_argument("--model",choices=MODELS,nargs="+",default=list(MODELS))
    p.add_argument("--split",choices=PAIRS,nargs="+",default=list(PAIRS))
    p.add_argument("--stage",choices=["dev","hold"],nargs="+",default=["dev","hold"])
    a=p.parse_args()
    validate(a.root,a.model,a.split,a.stage,a.plan)
