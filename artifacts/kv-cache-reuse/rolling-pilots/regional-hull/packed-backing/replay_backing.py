"""Replay the addressed native hull against its append-maintained packed exact backing."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

import paid_hull as hull
from packed_backing import Backing, PublishInput, check_round_trip, encode_bank


D = 128
RAW = 2*D
TRAIN_PIN = "82b2999e4d8a90a185d43b64b00a66ec1f066a25eb498e7dd5f0ffb5b7df076f"
FINE_TRANSFERS = ("basis_width_write_B","code_payload_write_B","page_line_write_B","page_reread_B","global_raw_rails_write_B")
COARSE_TRANSFERS = ("joint_write_B","conditional_write_B","directory_write_B","shared_phase_bank_write_B")


def publication(index, store, words, values, pool):
    old=index.raw_m
    assert store.rows==old
    arriving=words[old:pool]
    bought=store.reader(words[:0])
    prior_fine=len(index.fine.history)
    prior_joint=sum(map(len,index.records.values()))
    index.write(PublishInput(bought,arriving),pool,values)
    record=index.history[-1]
    packed=store.append(arriving)
    if "disabled" in record:
        fine=sum(sum(x[k] for k in FINE_TRANSFERS) for x in index.fine.history[prior_fine:])
        coarse=(sum(map(len,index.records.values()))-prior_joint+record["directory_write_B"])
        if old==0:
            coarse+=sum(map(len,index.books))
        return dict(pool=pool,disabled=record["disabled"],old_packed_K_ledger=bought.ledger(),
                    old_packed_K_B=bought.paid_bytes(),packed=packed,fine_transfers_B=fine,coarse_transfers_B=coarse,
                    input_raw_K_if_reread_B=len(arriving)*RAW)
    return dict(
        pool=pool, old_original_K_B=record["old_joint_raw_reads_if_fused_B"],
        old_packed_K_ledger=bought.ledger(), old_packed_K_B=bought.paid_bytes(),
        packed=packed, fine_transfers_B=sum(record["fine"][name] for name in FINE_TRANSFERS),
        coarse_transfers_B=sum(record[name] for name in COARSE_TRANSFERS),
        input_raw_K_if_reread_B=record["fine"]["input_raw_K_B"],
    )


def key_lifecycle(case, stages, issued, bill):
    offset, pool=issued["offset"],issued["pool"]
    # Raw arrivals first enter the exact suffix. Sealing now writes a separate
    # lossless packed page. Keep the previous common raw write on both bills.
    raw_tail=case["common_write_B"]["cold_raw_K_tail_B"]+offset*RAW
    packed_transfers=sum(sum(value for field,value in row["packed"].items() if field.endswith(("_write_B","_reread_B")))
                         for row in stages)
    fine_transfers=sum(x["fine_transfers_B"] for x in stages)
    coarse_transfers=sum(x["coarse_transfers_B"] for x in stages)
    old_reads=sum(x["old_packed_K_B"] for x in stages)
    own = raw_tail+packed_transfers+fine_transfers+coarse_transfers+old_reads
    comparisons={}
    seals=[s for s in case["publication"] if s["pool"]<=pool]
    for name in ("signed","split"):
        baseline_publication=raw_tail+sum(x["layouts"][name]["fused_K_write_B"]+x["layouts"][name]["directory_old_read_B"]
                                         for x in seals)
        current_query=issued[f"matched_{name}_K_B"]
        current_margin=current_query-issued["paid_K_B"]
        bill[name]+=current_margin
        comparisons[name]=dict(cumulative_baseline_K_publication_B=baseline_publication,
                               current_query_saving_K_B=current_margin,summed_query_saving_K_B=bill[name],
                               cumulative_K_saving_with_measured_queries_B=baseline_publication-own+bill[name])
    return dict(common_raw_tail_K_writes_B=raw_tail,packed_exact_backing_transfers_B=packed_transfers,
                old_packed_K_reads_B=old_reads,fine_transfers_B=fine_transfers,coarse_transfers_B=coarse_transfers,
                cumulative_candidate_publication_K_B=own,comparisons=comparisons)


def dense_regression(index, store, q, words, values, ref, guard, nominal):
    # A directory rejection before exact reads exercises the dense priced
    # reassembly from the same retained backing.
    saved = index.header
    index.disabled="fixture forcing a disabled sparse index"
    index.header=index.pack_header(index.raw_m)
    norm=struct.unpack("<d",index.norm)[0]
    try:
        dense=hull.serve_one(index,q,words,values,ref,guard,nominal,"conditional",norm,packed=store)
        control=hull.serve_one(index,q,words,values,ref,guard,nominal,"conditional",norm)
    finally:
        index.header=saved
        index.disabled=""
    assert dense["fallback"] and control["fallback"]
    assert dense["output_sha256"]==control["output_sha256"]
    assert dense["normalized_error_ceiling"]==control["normalized_error_ceiling"]
    expected=store.resident_bytes()+(ref["visible"]-ref["pool"])*RAW
    assert dense["fallback_K_B"]==expected
    assert dense["paid_K_B"]==expected+128
    return dense


def retained_reader_regression():
    book=np.zeros((),dtype=hull.POLY)
    book['a'][:,0]=4096
    book['M']=np.broadcast_to(np.eye(D,dtype=np.int16)*1024,(4,D,D))
    fine=hull.ph.Records(np.eye(D,dtype=np.int64)*512,np.full(D,2,dtype=int))
    index=hull.Writer([book.tobytes()]*2,fine)
    words=np.zeros((256,D),dtype="<u2")
    words[:128,0]=0x3f80  # 1
    words[128:,0]=0x40a0  # 5, changes the live global rail
    values=np.full_like(words,0x3f80)
    q=np.zeros((4,D),dtype=float)
    q[:,0]=1
    index.write(words,128,values)
    old=hull.Reader(index,q,0,"conditional",{})
    verifier=hull.Reader(index,q,0,"conditional",{})
    old.get((0,8))
    expected=verifier.get((32,8))
    old_grid=old.native_grid
    index.write(words,256,values)
    assert index.raw_m==fine.m==256 and index.native_grid!=old_grid
    assert old.native_grid==old_grid
    assert np.array_equal(old.get((32,8)),expected)
    return dict(old_rows=128,new_rows=index.raw_m,retained_read_fine_B=old.ledger()["fine_codes"],
                old_grid_sha256=sha256(old_grid).hexdigest(),new_grid_sha256=sha256(index.native_grid).hexdigest())


def center_grid_regression():
    # One 2^-17 value in a 128-row page has the exact FP16 mean 2^-24.
    # The half word is legal but the original native dot lattice is 2^-23.
    book=np.zeros((),dtype=hull.POLY)
    book["a"][:,0]=4096
    book["M"]=np.broadcast_to(np.eye(D,dtype=np.int16)*1024,(4,D,D))
    words=np.zeros((128,D),dtype="<u2")
    words[0,0]=0x3700
    marks=[book.tobytes()]*2
    records,_,_=hull.make_records(words,128,marks,True)
    record=np.frombuffer(records[0],dtype=hull.REGION)
    raw=hull.ph.prior.decode(words)
    assert raw[0,0]==2.**-17
    assert float(raw[:,0].mean())==2.**-24
    assert record["center"][0,0]==0
    q=np.zeros((4,D),dtype=float)
    q[:,0]=1
    upper=hull.bound(record,q,hull.coeffs(q,marks[0]))[:,0]
    directed=hull.iv.scores(q,raw)[1].max(1)
    assert np.all(upper>=directed)
    return dict(original_half_center=float(raw[:,0].mean()),stored_center=float(record["center"][0,0]),
                native_region_upper=upper.tolist(),original_native_upper=directed.tolist())


def failed_publication_regression():
    book=np.zeros((),dtype=hull.POLY)
    book["a"][:,0]=4096
    book["M"]=np.broadcast_to(np.eye(D,dtype=np.int16)*28672,(4,D,D))
    index=hull.Writer([book.tobytes()]*2,hull.ph.Records(np.eye(D,dtype=np.int64)*512,np.full(D,2,dtype=int)))
    words=np.zeros((129,D),dtype="<u2")
    words[:64,0]=0xc200  # -32, causes the coarse signed support to overflow.
    words[64:128,0]=0x4200
    value=np.full_like(words,0x3f80)
    store=Backing(encode_bank(words))
    stage=publication(index,store,words,value,128)
    assert "disabled" in stage and store.rows==index.raw_m==128
    query=np.zeros((4,D),dtype=float)
    query[:,0]=1
    ref=dict(pool=128,visible=129,offset=0,split={"query_K_B":0},signed={"query_K_B":0})
    result=hull.serve_one(index,query,words,value,ref,{},65536,"conditional",1.,packed=store)
    assert result["fallback"] and result["fallback_K_B"]==store.resident_bytes()+RAW
    assert max(result["normalized_error_ceiling"])<=.05
    actual=np.frombuffer(bytes.fromhex("0000803f"),dtype="<f4")[0]
    expected=np.full((4,D),actual,dtype="<f4")
    assert result["output_sha256"]==sha256(expected.tobytes()).hexdigest()
    return dict(publication=stage,dense=result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","cfg","reference","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--lengths",type=int,nargs="+",default=[65536])
    parser.add_argument("--external",choices=["all","ruler"],default="all")
    args=parser.parse_args()
    assert __debug__ and np.__version__=="2.5.5"
    packet=hull.configure(args.repo,args.cfg)
    cal=hull.ph.CAL
    if args.external=="ruler":
        cal=tuple(x for x in cal if x.startswith("ruler-"))
        hull.ph.CAL=hull.cells.CAL=cal
    matches=json.loads((packet/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())["cases"]
    reference={(r["nominal"],r["offset"]):r for c in json.loads(args.reference.read_bytes())["cases"] for r in c["rows"] if r["mode"]=="conditional"}
    heads={(r["case"],r["offset"]):r for r in json.loads((packet/"bound-slack/ladder/hierarchical-pg19.json").read_bytes())["results"]}
    train=args.raw/"ruler-65536/layer_17.npz"
    assert hull.ph.prior.digest(train)==TRAIN_PIN
    with np.load(train,allow_pickle=False) as z:
        codec=encode_bank(z["k"][:,0])
    run=dict(exponent_train_archive_sha256=TRAIN_PIN,paid_hull_sha256=hull.ph.prior.digest(Path(hull.__file__)),
             exponent_bank_sha256=sha256(codec).hexdigest(),unpacked_reference_sha256=hull.ph.prior.digest(args.reference),
             codec=check_round_trip(),center_lattice=center_grid_regression(),retained_fine_reader_append=retained_reader_regression(),failed_sparse_publication=failed_publication_regression(),cases=[],scope="Successful fused K publication with a distinct priced exponent store. Logical line transfers with query-local retention.")
    for case in matches:
        nominal=case["nominal"]
        if nominal not in args.lengths:
            continue
        name=f"pg19-{nominal}"
        assert name not in cal
        phases=(nominal-448,nominal-65)
        hull.cells.PHASES["target"]=phases
        source=args.raw/name/"layer_17.npz"
        assert hull.ph.prior.digest(source)==case["archive_sha256"]
        manifest=json.loads(source.with_name("manifest.json").read_text())
        assert hull.ph.prior.digest(args.cfg)==manifest["checkpoint_sha256"]["config.json"]
        basis,width=hull.ph.train(args.raw,"external-target",256)
        writer=hull.Writer(hull.learn(args.raw,phases,cal),hull.ph.Records(basis,width),phases)
        store=Backing(codec)
        with np.load(source,allow_pickle=False) as z:
            k=z["k"][:,0]; v=z["v"][:,0]; q=hull.ph.prior.decode(z["q"][:,:4])
            assert tuple(int(z["query_positions"][i]) for i in (0,383))==phases
        pub=[]
        output=dict(nominal=nominal,published=pub,rows=[])
        run["cases"].append(output)
        bill={"signed":0,"split":0}
        for ref in case["rows"]:
            m,offset=ref["pool"],ref["offset"]
            for seal in case["publication"]:
                if writer.raw_m<seal["pool"]<=m:
                    pub.append(publication(writer,store,k,v,seal["pool"]))
            guard=heads[(case["case"],offset)]
            issued=hull.serve_one(writer,q[offset],k,v,ref,guard,nominal,"conditional",struct.unpack("<d",writer.norm)[0],packed=store)
            expected=reference[(nominal,offset)]
            for field in ("output_sha256","transcript","stops","pivot","V_B","upper_RMS","ledger","native_rows_with_fine_codes"):
                # The packed operand bytes change. Scores, marks and summaries do not.
                assert issued[field]==expected[field], (nominal,offset,field)
            issued.update(unpacked_K_B=expected["paid_K_B"],packed_backing_resident_B=store.resident_bytes(),
                          lifecycle=key_lifecycle(case,pub,issued,bill))
            output["rows"].append(issued)
            print(nominal,offset,issued["paid_K_B"],issued["V_B"],issued["lifecycle"]["comparisons"],flush=True)
        if nominal==65536:
            output["dense_regression"]=dense_regression(writer,store,q[offset],k,v,ref,guard,nominal)
        args.out.write_text(json.dumps(run,indent=2,sort_keys=True)+'\n')


if __name__=="__main__":
    main()
