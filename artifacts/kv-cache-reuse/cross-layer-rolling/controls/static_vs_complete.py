"""Replay frozen selective V versus matched exact-packed K plus full coded V."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import sys

from replay import file_hash, array_hash, load, prepare, WORK
import numpy as np

BLOCK, DIM, HEADS, GROUPS, ROW_BYTES = 128, 128, 6, 2, 256
OFFSETS = (0,1,7,15,23,31,39,47,55,63)


class VerifiedWire:
    """Charge the physical addresses on data already round-tripped at publication."""
    def __init__(self, keys, values, pool, key_dir, value_dir, key_pages, value_pages):
        self.keys, self.values, self.pool = keys, values, pool
        self.key_dir, self.value_dir = key_dir, value_dir
        self.key_pages, self.value_pages = key_pages, value_pages

    def begin(self):
        self.kread, self.vread = self.key_dir, self.value_dir

    def traffic(self):
        return self.kread,self.vread

    def charge_retry_directories(self):
        self.kread += 2*self.key_dir
        self.vread += self.value_dir

    def bytes_at(self, i, j, pages):
        if i >= self.pool:
            return ROW_BYTES*(j-i)
        assert i % BLOCK == 0 and j-i==BLOCK and j<=self.pool
        return int(pages[i//BLOCK])

    def key(self,i,j):
        self.kread += self.bytes_at(i,j,self.key_pages)
        return self.keys[i:j]

    def value(self,i,j):
        self.vread += self.bytes_at(i,j,self.value_pages)
        return self.values[i:j]


def run(job):
    repo, captures, prompt, layer, out, offsets, etas, physical_checks = job
    path=out/f"{prompt['id']}-L{layer:02d}.json.gz"
    if path.exists():
        with gzip.open(path,"rt") as f:
            source=json.load(f)["source"]
        assert source["selection"]==list(offsets) and source["etas"]==list(etas) and source["capture"]==str(captures)
        return prompt["id"],layer,"cached"
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    growing=load("growing_reader",packet/"replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(packet))
    import check_mass_formats as fmt
    import coded_value_stream as cw
    import hybrid_engine as e
    from growing_wire import Values, seal_ledger

    e.RESIDUAL_BITS,e.TAIL_PRIORITY,e.COMPRESS_SPOOL=16,True,True
    e.TARGET=e.ci.down(e.ci.down(.05-.02)/e.ci.up(1.+.02))
    fn=f"layer_{layer:02d}.npz"
    data_path=captures/prompt["id"]/fn
    assert file_hash(data_path)==prompt["layer_file_sha256"][fn]
    with np.load(data_path,allow_pickle=False) as data:
        q,k,v,positions=(data[name] for name in ("q","k","v","query_positions"))
    assert [array_hash(a) for a in (q,k,v)] == [
        prompt["operand_sha256_le_u16"][str(layer)][key] for key in ("q","k","v")]
    assert positions.tolist()==prompt["query_positions"]
    assert k.shape==v.shape==(positions[-1]+1,GROUPS,DIM)
    assert q.shape==(len(positions),GROUPS*HEADS,DIM)
    assert np.array_equal(positions,np.arange(positions[0],positions[-1]+1))
    seals=(positions+1-64)//BLOCK*BLOCK
    reach=set(offset for offset in offsets if offset<len(positions))
    for offset in np.flatnonzero(seals[1:]!=seals[:-1])+1:
        reach.update((int(offset-1),int(offset)))
    assert 0 in reach
    rows, unseen_appends, control_checks=[],0,0
    eta_names={t:f"complete_{t:.3f}" for t in etas}
    names=("static",*eta_names.values())
    for group in range(GROUPS):
        ks,vs=e.decode(k[:,group]),e.decode(v[:,group])
        qs=e.decode(q[:,group*HEADS:(group+1)*HEADS])
        norm_vs=np.einsum("ij,ij->i",vs,vs)
        kstore=fmt.DeflateCache()
        vstores={nm:Values(tol) for nm,tol in (("static",.02),*((nm,t) for t,nm in eta_names.items()))}
        val={nm:vs.copy() for nm in names}
        widths=np.empty(len(vs),dtype="u1")
        fields,cap,pool=None,0.,0
        for offset,position in enumerate(positions):
            n,end=int(position)+1,int(seals[offset])
            phase="cold" if offset==0 else "seal" if end!=pool else "warm"
            if offset not in reach:
                assert phase=="warm" and end==pool
                unseen_appends += 2*ROW_BYTES
                continue
            writer={nm:({} if phase=="cold" else {"append_raw_pair_write":2*ROW_BYTES}) for nm in names}
            if end!=pool:
                assert phase=="cold" or end-pool==BLOCK
                key_before=len(kstore.stream)
                kstore.append(k[pool:end,group])
                reader=fmt.DeflateReader(kstore)
                key_dir,key_bytes=reader.fixed,reader.exact_bytes
                key_pages=np.diff(reader.entries.astype("u8")>>16)
                assert key_dir+int(key_pages.sum())==key_bytes
                for start in range(pool,end,BLOCK):
                    head,sizes=reader.peek(start//BLOCK)
                    native=reader.reveal(start//BLOCK,head,sizes,fmt.packed.REGIONS)
                    assert np.array_equal(native,k[start:start+BLOCK,group])
                    del head, sizes, native
                assert reader.fixed+reader.prefix+reader.suffix+reader.raw==key_dir+int(key_pages[pool//BLOCK:].sum())
                for nm,tape in vstores.items():
                    before=len(tape.stream)
                    coded,bits=tape.append(v[pool:end,group])
                    val[nm][pool:end]=coded
                    written=0
                    if nm=="static":
                        widths[pool:end]=bits
                        part,new_cap=e.seal(coded)
                        assert part is not None
                        fields=part if fields is None else tuple(np.concatenate((a,b)) for a,b in zip(fields,part))
                        cap=max(cap,new_cap)
                        written=growing.fields_written(pool,end)
                    writer[nm].update(seal_ledger(pool,end,key_before,len(kstore.stream),key_dir,before,len(tape.stream),
                                                 len(tape.directory()),written,n))
                value_dirs={nm:len(tape.directory()) for nm,tape in vstores.items()}
                value_pages={nm:np.diff(tape.entries) for nm,tape in vstores.items()}
                del reader
                pool=end
            assert 64<=n-pool<=191
            query=qs[offset]
            score=query@ks[:n].T / np.sqrt(DIM)
            raw=np.exp(score-score.max(axis=1,keepdims=True))
            raw/=raw.sum(axis=1,keepdims=True)
            dense=raw@vs[:n]
            rms=np.sqrt(raw@norm_vs[:n])
            key_total=key_bytes+ROW_BYTES*(n-pool)
            base,_=growing.sparse_call(query,ks[:n],val["static"][:n],fields,cap,pool,key_total,widths[:pool],
                                      None,None,False,dense,rms)
            arms={"static":base}
            for eta,nm in eta_names.items():
                value_total=vstores[nm].size+ROW_BYTES*(n-pool)
                cache=VerifiedWire(ks[:n],val[nm][:n],pool,key_dir,value_dirs[nm],key_pages,value_pages[nm])
                result=cw.decision(query,cache,n,eta)
                output,bound,retry,extra=result
                kpaid,vpaid=cache.traffic()
                if physical_checks and offset in (0,len(positions)-1):
                    original=vstores[nm].reader(kstore,k[pool:n,group],v[pool:n,group])
                    orig_out,orig_bound,orig_retry,orig_extra=cw.decision(query,original,n,eta)
                    assert np.array_equal(orig_out,output) and np.array_equal(orig_bound,bound)
                    assert (orig_retry,orig_extra,original.traffic())==(retry,extra,(kpaid,vpaid))
                    control_checks+=1
                    del original
                assert retry or (kpaid,vpaid)==(key_total,value_total)
                checked=growing.receipt_output(output,bound,dense,rms)
                bill={"key_read":kpaid-extra[0],"value_read":vpaid-extra[1],"fallback_read":sum(extra)}
                checked.update(bill=bill,fallback=retry)
                arms[nm]=checked
            for nm,a in arms.items():
                a["bill"].update(writer[nm])
                a["bytes"]=sum(a["bill"].values())
            rows.append(dict(group=group,offset=offset,phase=phase,rows=n,sealed=pool,arms=arms))
    source=dict(id=prompt["id"],workload=prompt["workload"],context=prompt["nominal_context"],layer=layer,
                selection=list(offsets),etas=list(etas),capture=str(captures),capture_npz_sha256=file_hash(data_path),
                source_sha256=file_hash(Path(__file__)),anchor_reproduced=prompt.get("anchor_reproduced"))
    receipt=dict(source=source,rows=rows,unseen_append_bytes_equal_in_all_arms=unseen_appends,physical_controls=control_checks)
    temp=path.with_suffix(".tmp")
    temp.write_bytes(gzip.compress((json.dumps(receipt,separators=(",",":"),allow_nan=False)+"\n").encode(),mtime=0))
    temp.replace(path)
    return prompt["id"],layer,len(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","capture","output"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--archive-manifest",type=Path)
    ap.add_argument("--case",action="append")
    ap.add_argument("--layer",nargs="+",type=int,default=tuple(range(28)))
    ap.add_argument("--offsets",nargs="+",type=int,default=OFFSETS)
    ap.add_argument("--full",action="store_true")
    ap.add_argument("--physical-controls",action="store_true")
    ap.add_argument("--eta",action="append",type=float)
    ap.add_argument("--jobs",type=int,default=6)
    args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    prepare(args.repo)
    if args.archive_manifest:
        prompts=json.loads(args.archive_manifest.read_text())["prompts"]
    else:
        prompts=[json.loads(p.read_text()) for p in sorted(args.capture.glob("*/manifest.json"))]
    if args.case:
        prompts=[p for p in prompts if p["id"] in args.case]
    etas=tuple(args.eta or (.045,))
    assert 0.02<min(etas) and max(etas)<0.05 and len(etas)==len(set(etas))
    assert prompts and (args.case is None or len(prompts)==len(args.case))
    jobs=[(args.repo,args.capture,p,layer,args.output,
           tuple(range(len(p["query_positions"]))) if args.full else tuple(args.offsets),
           etas,args.physical_controls) for p in prompts for layer in args.layer]
    with ProcessPoolExecutor(max_workers=args.jobs) as pw:
        passes=[pw.submit(run,job) for job in jobs]
        for done in as_completed(passes):
            print(*done.result(),flush=True)


if __name__=="__main__":
    main()
