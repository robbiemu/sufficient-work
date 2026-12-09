"""Reproduce the bounded-score sparse path and the matched native four-seal ladder."""
from argparse import ArgumentParser
from hashlib import sha256
import importlib.util
import itertools
import json
from pathlib import Path
import sys

import numpy as np


SCHEDULE = (0,127,255,383)
TRAIN_PIN = "82b2999e4d8a90a185d43b64b00a66ec1f066a25eb498e7dd5f0ffb5b7df076f"
MATCHED_PIN = "e06e27cf16e32ebe9ea281e845b407536274c2635e4edfcdcc70df1aec8b9fd6"


def digest(path):
    from hashlib import file_digest
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def load(path,name):
    spec = importlib.util.spec_from_file_location(name,path)
    combine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(combine)
    return combine


def audit(q,k,v,out,report,observations,reader,iv,gate):
    k,v = reader.decode(k),reader.decode(v)
    lo,hi = iv.exp_bounds(*iv.scores_shifted_exact(q,k))
    value_energy = reader.poslo(iv.norm_bounds(v)[0]**2)
    errors=[]
    for h in range(len(q)):
        x = out[h].astype(float)
        rl,rh = gate.vector_sum(lo[h],hi[h],iv.down(v-x),iv.up(v-x))
        d = float(reader.sum_low(lo[h]))
        e = float(reader.sum_low(reader.poslo(lo[h]*value_energy)))
        if not e:
            assert np.all(x==0.) and np.all(v==0.)
            errors.append(0.)
            continue
        upper = gate.upper_ratio(float(gate.box_norm(rl,rh)),d,e)
        assert upper<=report["original_RMS_ceiling"][h] and upper<=.05,(h,upper,report)
        errors.append(upper)
    report["observed_original_RMS_upper"]=errors
    if observations is None:
        assert report["fallback"]
        return

    origin,tau,cache,boxes,earned,bought=observations
    n=len(v)
    m=report["pool"]
    s = q@k.T/np.sqrt(128)-origin[:,None]
    full_w=np.exp(s)
    full_uniform=np.ones(m)
    for region in boxes:
        for row,mark in region.row_mark.items():
            a,b=mark.interval(64)
            full_uniform[region.start+row] = float((a+b)/2)
    for h,(stop,word,ratio,chosen) in earned.items():
        assert np.array_equal(word,out[h])
        previous=[]
        for visit in report["visits"][:stop+1]:
            j=visit["level"]
            t=tau[h,j]
            must = np.flatnonzero(full_uniform[1:]<=full_w[h,1:m]/t)+1
            stage = next(x for x in visit["heads"] if x["head"]==h)
            assert len(must)==stage["hits"]
            assert sha256(must.astype("<u8").tobytes()).hexdigest()==stage["hit_sha256"]
            assert set(previous).issubset(must)
            previous=must
        assert np.array_equal(previous,chosen)
    missing=np.ones(m,dtype=bool)
    missing[sorted(bought)]=False
    f = np.zeros(n,dtype=bool)
    f[:m]=missing
    upper_mass=reader.sum_up(hi[:,f],axis=1)
    lower_known=reader.sum_low(lo[:,~f],axis=1)
    directed=iv.up(upper_mass/reader.poslo(upper_mass+lower_known))
    assert np.all(directed<=np.asarray(report["ordinary_unopened_upper"]))
    report["observed_ordinary_unopened_upper"]=directed.tolist()
    report["all_reached_mark_memberships_verified"]=True


def family(length,wide,forest):
    r = np.arange(length,dtype=np.int64)
    # Equal extents of signed coordinate groups and two independent value
    # variations, with neither a special high key nor a prescribed output.
    k=np.zeros((length,128))
    v=np.zeros_like(k)
    for j in range(16):
        k[:,j] = np.where((r//(2**(j%7))) & 1,.5,-.5)
    v[:,16] = 1.
    v[:,17] = np.where((r//5)&1,.25,-.1875)
    v[:,18] = np.where((r//11)&1,-.125,.125)
    v[:,19] = np.where((r//7)&1,.0625,-.0625)
    v[0,17:20]=0.
    if wide:
        v[1::2] = -v[1::2]
    q=np.zeros((4,128))
    for h in range(len(q)):
        q[h,h]=1.
        q[h,h+8]=-.75
        q[h,h+12]=.5
    return q,forest.words(k),forest.words(v)


def synthetic(args,codec,forest,reader,iv,gate,dense):
    pools=(8192,16384,32768,65536)
    q,k,v=family(pools[-1]+64,False,forest)
    writer=forest.Publisher(codec,v[0])
    result=[]
    for m in pools:
        old=writer.backing.rows
        pub=writer.append(k[old:m],v[old:m])
        x,row,state=reader.run(writer,q,k[m:m+64],v[:m+64],20261208+m,args.target,
                               args.refinements,"count",512*m,dense)
        audit(q,k[:m+64],v[:m+64],x,row,state,reader,iv,gate)
        row["publication"]=pub
        result.append(row)
        print(m,row["stops"],row["K_B"],row["V_B"],row["fallback"],flush=True)

    boundary=[]
    for forced,wide,budget in ((True,False,1024),(False,True,8192*512)):
        q,k,v=family(8192+64,wide,forest)
        index=forest.Publisher(codec,v[0])
        pub=index.append(k[:8192],v[:8192])
        x,row,state=reader.run(index,q,k[8192:],v,20261208,args.target,0,"count",budget,dense)
        audit(q,k,v,x,row,state,reader,iv,gate)
        assert row["fallback"]
        row.update(forced_budget=forced,wide_values=wide,publication=pub)
        boundary.append(row)
    return dict(kind="bounded score and centered value energy",snapshots=result,boundaries=boundary)


def native(args,codec,forest,reader,iv,gate,dense,base,baseline):
    reports=[]
    for nominal in args.lengths:
        case=next(x for x in baseline["cases"] if nominal==x["nominal"])
        archive=args.raw/f"pg19-{nominal}"/"layer_17.npz"
        assert digest(archive)==case["archive_sha256"]
        with np.load(archive,allow_pickle=False) as z:
            k,v,queries,positions=z["k"][:,0],z["v"][:,0],forest.decode(z["q"][:,:4]),z["query_positions"]
        sealed = {stage["offset"]:stage["pool"] for stage in case["publication"]}
        ref = {r["offset"]:r for r in case["rows"]}
        for policy in args.policies:
            writer=forest.Publisher(codec,v[0])
            result=[]
            for off in SCHEDULE:
                m=sealed[off]
                n=int(positions[off])+1
                old=writer.backing.rows
                pub=writer.append(k[old:m],v[old:m])
                compare={name:ref[off][name]["query_K_B"] for name in ("signed","split")}
                compare["V"]=ref[off]["common"]["V_B"]
                compare["norm"]=ref[off]["common"]["norm_read_B"]
                x,row,state=reader.run(writer,queries[off],k[m:n],v[:n],20261208+n,args.target,
                                       args.refinements,policy,compare["split"],dense)
                audit(queries[off],k[:n],v[:n],x,row,state,reader,iv,gate)
                row.update(offset=off,publication=pub,baseline_query=compare,exact_archive_sha256=case["archive_sha256"])
                result.append(row)
                print(nominal,policy,off,row["stops"],row["K_B"],row["V_B"],row["fallback"],flush=True)
            reports.append(dict(nominal=nominal,policy=policy,rows=result,lifecycle=bills(case,result)))
    return dict(kind="SmolLM3 PG-19 layer 17 group 0",cases=reports)


def bills(case,observed):
    raw_tail=case["common_write_B"]["cold_raw_K_tail_B"]+383*256
    cpub=raw_tail
    for r in observed:
        p=r["publication"]
        cpub += p["regional_writes_B"]+p["old_region_rereads_B"]+p["directory_write_B"]+p["center_write_B"]
        cpub += sum(v for k,v in p["backing"].items() if k.endswith(("_write_B","_reread_B")))
    comparators={}
    for layout in ("signed","split"):
        Kpub=raw_tail+sum(x["layouts"][layout]["fused_K_write_B"] for x in case["publication"])
        query=sum(r["baseline_query"][layout]+r["baseline_query"]["V"]+r["baseline_query"]["norm"] for r in observed)
        comparators[layout]=dict(fused_K_publication_B=Kpub,query_K_and_V_B=query,
                                 common_V_publication_B=observed[-1]["visible"]*256,
                                 value_norm_publication_B=len(SCHEDULE)*128)
    return dict(candidate_K_publication_B=cpub,candidate_common_V_publication_B=observed[-1]["visible"]*256,
                candidate_query_K_and_V_B=sum(r["K_B"]+r["V_B"] for r in observed),matched=comparators)


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ("repo","raw","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--mode",choices=("native","synthetic","all"),default="all")
    parser.add_argument("--lengths",nargs="+",type=int,default=[16384,32768,65536])
    parser.add_argument("--policies",nargs="+",choices=("count","suffix"),default=["count","suffix"])
    parser.add_argument("--target",type=int,default=1536)
    parser.add_argument("--refinements",type=int,default=6)
    args=parser.parse_args()
    base=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    folders=[args.repo/"scripts",base/"regional-hull/packed-backing",base/"regional-hull/growth",
             base/"directed-sampled-output",args.repo/"artifacts/kv-summary-sprint",args.repo/"artifacts/kv-bridge"]
    sys.path[:0]=[str(d) for d in folders]
    import forest,reader,gate,kv_cert_intervals as iv
    from packed_backing import encode_bank
    comp=load(base/"projected-bounds/screen/range_completion.py","dense_completion").dense_words
    train=args.raw/"ruler-65536/layer_17.npz"
    assert digest(train)==TRAIN_PIN and np.__version__=="2.5.5" and __debug__
    with np.load(train,allow_pickle=False) as raw:
        alphabet=encode_bank(raw["k"][:,0])
    output=dict(risk="0.05 per fixed exogenous four-head query under independent ideal bits",
                code={p.name:digest(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
                exponent_train_sha256=TRAIN_PIN)
    if args.mode in ("all","synthetic"):
        output["synthetic"]=synthetic(args,alphabet,forest,reader,iv,gate,comp)
    if args.mode in ("native","all"):
        matched=base/"native-discovery-follow-up/aggregate/receipts/matched-seals.json"
        assert digest(matched)==MATCHED_PIN
        output["native"]=native(args,alphabet,forest,reader,iv,gate,comp,base,json.loads(matched.read_bytes()))
        output["matched_sha256"]=MATCHED_PIN
    args.out.write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
