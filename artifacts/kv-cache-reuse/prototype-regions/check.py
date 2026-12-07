"""Independent format sizes, query-workspace sampling, and paid-fallback fixture."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys
import tracemalloc

import numpy as np

import mixed
import replay as rg


def main(args):
    base=args.repo.resolve()
    sys.path[:0]=[str(base/"scripts"),str(base/"artifacts/kv-cache-reuse/layer0")]
    import kv_cert_intervals as ci
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    rg.ci=ci;rg.physical=physical;rg.rounded_residual=rounded_residual
    rng=np.random.default_rng(193)
    # Two occurrences of class zero. The remaining 126 prefix rows are singletons.
    ids=np.r_[0,0,np.arange(1,127)].astype("<u2");n=131;m=len(ids)
    words=lambda f:physical.round_bf16(np.asarray(f,dtype="<f4"))
    pre=words(rng.normal(size=(127,128)))
    val=words(rng.normal(size=(127,128)))
    kn=physical.rotate(pre[ids,None,:],np.arange(m))[:,0]
    q=rg.decode(words(rng.normal(size=(6,128))))
    tk=rg.decode(words(rng.normal(size=(n-m,128))))
    tv=rg.decode(words(rng.normal(size=(n-m,128))))
    layout=rg.Layout("prototype",ids,kn,val,128)
    ly=mixed.Mixed(layout,kn,pre,mixed.packed.Packed(val),True,1,128,[1])
    ly.ksource.load();vbank=rg.decode(ly.vpacket.decode())
    gold,rms,_=rg.truth(q,np.r_[rg.decode(kn),tk],np.r_[rg.decode(val[ids]),tv])
    synthetic={}
    for force in (False,True):
        row,x,closed,_=rg.run_reader("near_pairs",ly,q,tk,tv,ly.ksource,vbank,1,None,{},batch=8,test_retry=force)
        actual=np.linalg.norm(gold-x,axis=1)/rms
        assert row["fallback"]==force and np.all(actual<=np.array(row["bound"])+1e-14)
        if force:assert row["components"]["fallback"]>0 and not np.any(closed)
        synthetic["retry" if force else "ordinary"]=dict(components=row["components"],bound=row["bound"],
            output_sha256=row["output_sha256"],ordinary_error=actual.tolist(),closed_rows=row["closed_rows"])
    ev=json.load(gzip.open(args.ledger,"rt")); mf=json.loads(args.manifest.read_bytes())
    prompts={r["id"]:r for r in mf["prompts"]}
    check=[]
    for h in ev["histories"]:
        p=h["id"];mr=prompts[p]
        m,ids,bank,tail,qw,kw,vw,_=rg.load_inputs(base,mr,args.captures,args.stores)
        measured=[]
        # Realize the shared header, directories, positions, flags and grid
        # payloads. The bulk/raw key and value payloads already round trip in packed.py.
        shared=None
        for group in range(2):
            pri=rg.Layout("prototype",ids,kw[:m,group],bank[:,1,group],128)
            ly=mixed.Mixed(pri,kw[:m,group],bank[:,0,group],mixed.packed.Packed(bank[:,1,group]),True,group,128,[1])
            # The layer header includes both groups with one shared layout. A
            # fixed tag identifies group 1 as eligible for the two-row codec.
            header=struct.pack("<8s5I",b"REGPAIR1",m,len(bank),ly.regions,128,2).ljust(128,b"\0")
            def padded(x):
                b=x.tobytes();return b.ljust(rg.align(len(b)),b"\0")
            directory=padded(ly.counts)+padded(ly.representatives)
            postings=padded(ly.postings)
            share=(header,directory,postings)
            if shared is not None:assert shared==share
            shared=share
            counts=np.frombuffer(directory,dtype="<u2",count=ly.regions)
            reps=np.frombuffer(directory,dtype="<u2",count=ly.regions,offset=rg.align(2*ly.regions))
            pos=np.frombuffer(postings,dtype="<u2",count=m)
            assert np.array_equal(ids[pos],np.repeat(reps,counts))
            flags=padded(np.packbits(ly.pair,bitorder="little")) if group==1 else b""
            if flags:
                assert np.array_equal(np.unpackbits(np.frombuffer(flags,dtype="u1"),bitorder="little")[:ly.regions],ly.pair)
            grids=b"".join(padded(g.params.astype("<f4")) for g in [ly.singleton_grid,*ly.pair_grids])
            assert len(flags)==ly.eligibility_bytes and len(grids)==ly.grids()
            original=h["layouts"][str(group)]["near_pairs"];assert ly.fields()==original
            components=dict(header=len(header),region_directory=len(directory),positions=len(postings),
                    flags=len(flags),grids=len(grids),code=ly.synopsis(),bulk_keys=ly.ksource.bulk.bill(),
                    eligible_raw_keys=len(ly.ksource.raw),values=ly.vpacket.bill())
            # Isolate query-local allocations on one observed call per group.
            # Every call's separately calculated selection-array traffic follows below.
            off=h["calls"][0]["offset"];n=mr["query_positions"][off]+1;q=rg.decode(qw[off,group*6:(group+1)*6])
            tracemalloc.start()
            ly.ksource.load();vbank=rg.decode(ly.vpacket.decode())
            result,x,closed,_=rg.run_reader("near_pairs",ly,q,rg.decode(tail[:n-m,0,group]),
                  rg.decode(tail[:n-m,1,group]),ly.ksource,vbank,group,None,{},batch=8)
            _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
            match=h["calls"][0]["methods"]["near_pairs"]["groups"][group]
            assert result["output_sha256"]==match["output_sha256"] and result["closed_mask_lsb_hex"]==match["closed_mask_lsb_hex"]
            measured.append(dict(group=group,sampled_offset=off,python_numpy_query_peak_bytes=peak,
                physical_common_and_group=components,serialized_common_hash=hashlib.sha256(b"".join(share)).hexdigest(),
                flag_grid_hash=hashlib.sha256(flags+grids).hexdigest()))
        traffic=[]
        for c in h["calls"]:
            lower=0;maxregions=0
            for g in c["methods"]["near_pairs"]["groups"]:
                assert not g["fallback"]
                regions=g["regions"];opened=g["opened_regions"];batch=8
                checks=[0]+list(range(batch,opened,batch))+([opened] if opened else [])
                assert opened==regions or opened%batch==0
                remaining=sum(regions-i for i in checks)
                # One read of mass_lo for Z, one mass_lo and one min_energy
                # for Q, and one uncertainty read in each stopping test.
                lower+=(3*6*8+8)*remaining
                maxregions=max(maxregions,regions)
            traffic.append(dict(offset=c["offset"],decision_array_input_bytes_lower=lower,
                    prices_if_one_external_spill_of_three_suffix_tables=2*3*6*8*maxregions*2))
        check.append(dict(id=p,groups=measured,decision_traffic=traffic))
    args.output.write_text(json.dumps(dict(ledger_sha256=rg.sha(args.ledger),source_sha256=rg.sha(__file__),
        synthetic=synthetic,histories=check),indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("repo","captures","stores","manifest","ledger","output"):
        parser.add_argument(k,type=Path)
    main(parser.parse_args())

