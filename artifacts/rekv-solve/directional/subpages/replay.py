"""Refine small exact row spans that share a 32-row directional sidecar."""
import argparse
import inspect
import json
from pathlib import Path
import sys

import numpy as np

WORK = Path.cwd()
SOLVE = WORK / "artifacts/rekv-solve"
sys.path[:0] = [str(SOLVE / "directional"), str(WORK / "scripts")]
import reader as base
from kv_cert_reference import dense_reference_bounds, reference_error_bounds

PARENT = 32
WIDTH = 128
BYTE_ROW = 2 * WIDTH * 2
ALIGN = 128
PANEL = "edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a"


def align(value):
    return (int(value) + ALIGN - 1) // ALIGN * ALIGN


def quantize(parent, bits, quantile):
    # Each scale/offset is shared by all children of one raw page.
    if bits == 0:
        offset = parent.mean(axis=1).astype("<f4")
        return np.broadcast_to(offset[:, None], parent.shape).astype(float), None, offset
    data = parent
    if quantile:
        data = parent[:16].reshape(1,-1,WIDTH)
        low,high = np.quantile(data,(1-quantile,quantile),axis=1)
    else:
        low,high = data.min(axis=1),data.max(axis=1)
    last = (1 << bits) - 1
    step = ((high-low)/last).astype("<f2")
    step[step == 0] = 2.**-24
    wide_step = step.astype(float)[:, None]
    first_code = np.rint((data-low[:, None])/wide_step).clip(0,last)
    offset = (data-first_code*wide_step).mean(axis=1).astype("<f4")
    if quantile:
        step = np.broadcast_to(step,(len(parent),WIDTH))
        wide_step = step.astype(float)[:,None]
        offset = np.broadcast_to(offset,(len(parent),WIDTH))
    # Re-encode relative to the stored offset. The decoder can now recover
    # the same proxy using only these headers and the opened raw rows.
    level = np.rint((parent-offset[:, None])/wide_step).clip(0,last).astype(np.uint8)
    return offset[:, None].astype(float)+level*wide_step, step, offset


def cap(words, bits, rows, key, quantile):
    parents = words.reshape(-1,PARENT,WIDTH)
    proxy, step, offset = quantize(parents,bits,quantile)
    that = proxy.reshape(-1,rows,WIDTH)
    assert max(np.abs(words).max(),np.abs(that).max()) <= 2.**13
    if not quantile:
        assert np.array_equal(quantize(parents[:1],bits,0.)[0], proxy[:1])
    residual = words-that
    mean = base.up(base.norm(residual.mean(axis=1))+2.**-27)
    row_cap,op_cap = base.J.sealed_norm(residual,2.**-38)
    clipped = lambda x:base.prefixes(x,32)
    if key:
        assert step is not None
        steps = np.repeat(step.astype(float),PARENT//rows,axis=0)
        normalized = residual/steps[:,None,:]
        assert np.all((steps>=2.**-24)&(steps<=2.**15))
        assert np.abs(normalized).max()<=2.**20
        scaled_row,scaled_op=base.J.sealed_norm(normalized,2.**-13)
        seal=(that,steps,clipped(mean),clipped(row_cap),clipped(op_cap),clipped(scaled_row),clipped(scaled_op))
    else:
        center=that.mean(axis=1)
        assert np.abs(center).max()<=2.**14
        orig_row,orig_op=base.J.sealed_norm(words-center[:,None],2.**-37)
        seal=(that,center,clipped(mean),clipped(row_cap),clipped(op_cap),clipped(orig_row),clipped(orig_op))
    if bits:
        # The encoded bits are laid out as [parent][child][plane][row][channel].
        levels = np.rint((parents - offset[:,None])/step[:,None].astype(float)).clip(0,(1<<bits)-1).astype(np.uint8)
        codes = levels.reshape(-1,rows,WIDTH)
        planes = np.stack([np.packbits(codes >> bit & 1,axis=-1) for bit in range(bits)],axis=1)
        assert planes.nbytes == len(parents) * 512 * bits
        assert np.array_equal(sum(np.unpackbits(planes[:,b],axis=-1) << b for b in range(bits)),codes)
        decoded = np.repeat(offset.astype(float),PARENT//rows,axis=0)[:,None]
        decoded = decoded + codes * np.repeat(step.astype(float),PARENT//rows,axis=0)[:,None]
        assert np.array_equal(decoded,that)
    return seal


def seal(k,v,kb,vb,rows,recent,hot,quantile):
    per=PARENT//rows
    n=len(k)//per
    boundary=(n-recent)*per
    def assemble(x,b,h,key):
        older = cap(x[:boundary],b,rows,key,quantile)
        if not recent:
            return older
        newer = cap(x[boundary:],h,rows,key,0.)
        return tuple(np.concatenate((a,b)) for a,b in zip(older,newer))
    K,V=assemble(k,kb,hot,True),assemble(v,vb,0,False)
    low=base.norm_bounds(v)[0].max()
    high=max(base.norm(v).max(),base.norm(V[0]).max())
    anchor=V[1].mean(axis=0).astype("<f4").astype(float)
    capbytes=align(4*10*per)
    shared_header = 1536 if quantile else 1536*(n-recent)
    regular=(n-recent)*(512*(kb+vb)+capbytes)+shared_header
    mixed=recent*(512*hot+1280+capbytes)
    return (K,V,low,high,anchor,regular+mixed), (n,capbytes)


def measure(q,k,v,pivot):
    low,high=base.J.scores(q,k.reshape(-1,WIDTH))
    lo,up=base.exp_bounds(base.down(low-pivot[:,None]),base.up(high-pivot[:,None]))
    assert np.all(np.isfinite(up)) and up.max()<=2.**400
    if k.ndim==3:
        count,width,_=k.shape
        lo=lo.reshape(6,count,width)
        up=up.reshape(6,count,width)
        num=(up.transpose(1,0,2)@v).transpose(1,0,2)
    else:
        num=up@v
    return up,num,base.usum(base.up(up-lo))


def specialize(rows,sibling,packed_state):
    ctx=dict(vars(base),measure=measure,ROWS=rows,SIBLING=sibling,PACKED_STATE=packed_state)
    if sibling:
        if rows!=16:
            raise ValueError("conditional layout uses two 16-row children")
        from conditional import updater
        ctx["updater"]=updater
    def rewrite(fn, replacements):
        text=inspect.getsource(fn)
        for old,new in replacements:
            if text.count(old)!=1:
                raise RuntimeError(f"required reader anchor missing in {fn.__name__}: {old}")
            text=text.replace(old,new)
        exec(compile(text,f"{__file__}:{fn.__name__}","exec"),ctx)
    rewrite(base.coeff,(("m/32", "m/u.shape[-1]"),))
    rewrite(base.prepare,(
        ("len(k)*32","len(k)*ROWS"),
        ("range(0,len(k),32)", "range(0,len(k),1024//ROWS)"),
        ("slice(l,l+32)", "slice(l,l+1024//ROWS)"),
        ("M[:,:,None]/32", "M[:,:,None]/ROWS"),
        ("((P+31)//32+wide)", "((P+(1024//ROWS)-1)//(1024//ROWS)+wide)"),
        ("    def check(st):return issue(*st,scale,U,a)",
         "    if SIBLING:\n        opened=updater(q,k,v,header,u,E,A,B,t,a,U,M,N,me,Ne,Ee,we,PACKED_STATE)\n    def check(st):return issue(*st,scale,U,a)"),
    ))
    rewrite(base.replay,(
        ("width=max(.0006, .12/len(plan))", "width=max(.0006, .12*(32/ROWS)/len(plan))"),
        ("extra=6 if len(plan)>=50 else 2", "extra=(6 if len(plan)>=50 else 2)*(32//ROWS)"),
        ("        return (A[:,cand]+B[:,cand]*dis[:,None])/(scale*m0[:,None])",
         "        ca,cb=A[:,cand],B[:,cand]\n"
         "        if SIBLING and adaptive:\n"
         "            active=~live[cand^1]\n"
         "            fa,fb,_=opened.coefficients\n"
         "            ca=np.where(active,fa[:,cand],ca)\n"
         "            cb=np.where(active,fb[:,cand],cb)\n"
         "        return (ca+cb*dis[:,None])/(scale*m0[:,None])"),
    ))
    return ctx["prepare"],ctx["replay"]


def joined_fixed(data,receipt):
    """Replay the same initial-only sequence with one resident check interval."""
    history=receipt[10]
    if len(history)<=1 or receipt[9]["dense_completion"]:
        return receipt
    initial,check,opened,target,common,A,B,scale,*_=data
    page_count=A.shape[-1]
    seen=np.zeros(page_count,dtype=bool)
    sequence=np.concatenate([row[0] for row in history])
    for stop in range(len(history[0][0])+1,len(sequence)+1):
        prefix=sequence[:stop]
        st,wide,rebuild=opened(initial,prefix,seen)
        if (st[0]<=0.).any() or not all(np.isfinite(x).all() for x in st):
            continue
        y,_,upper,accepted=check(st)
        if accepted:
            metadata=dict(receipt[9])
            metadata.update(rebuilds=rebuild,reranks=0,cand_read=0,cand_write=0,
                            max_wave=len(prefix),extra_32_folds=(len(prefix)-1)//32)
            opened_mask=seen.copy()
            opened_mask[prefix]=True
            price=common+8192*(1+wide)+48*page_count*(1+rebuild)+16384*len(prefix)
            error=float((base.norm(y-target)/scale).max())
            assert error<=float(upper.max())<=.05
            return [price,len(prefix),1,0,data[-1]+wide,error,float(upper.max()),
                    base.hashlib.sha256((~opened_mask).tobytes()).hexdigest(),0,metadata,
                    [[prefix.tolist(),upper.tolist(),(st[0]/initial[0]).tolist()]]]
    return receipt


def ledger(receipt,rows,parents_recent,hot_bits,kb,vb,total,prefill,native_dense,quantile,cond=None,packed_state=False):
    operations=receipt[10]
    rpp=PARENT//rows
    boundary=total-parents_recent
    early=late=total_reads=staging=0
    conditional_transfer=0
    seen=set()
    cold=wave=0
    for op in operations:
        indices=np.asarray(op[0],dtype=np.int64)
        total_reads+=len(indices)
        staging+=2*align(4*len(indices))
        if cond is not None:
            pending=set(indices.tolist())
            partial=[v^1 for v in pending if v^1 not in pending and v^1 not in seen]
            complete=[v for v in pending if v^1 in seen]
            # Retain the observed 128-coordinate signed sum, per-head
            # shifts, masks and coefficients until the sibling is opened.
            conditional_transfer+=(384 if packed_state else 1280)*sum(bool(cond[c]) for c in partial+complete)
            seen.update(pending)
        if rows==32 or quantile:
            continue
        parent=indices//rpp
        cold+=int(np.count_nonzero(parent<boundary))*1536+int(np.count_nonzero(parent>=boundary))*1280
        unique=np.unique(parent)
        wave+=int(np.count_nonzero(unique<boundary))*1536+int(np.count_nonzero(unique>=boundary))*1280
        early+=int(np.count_nonzero(parent<boundary))
        late+=int(np.count_nonzero(parent>=boundary))
    assert total_reads==receipt[1]
    exact=total_reads*BYTE_ROW*rows
    shared=receipt[0]-16384*total_reads+exact+staging+1536
    # Additional sealing charges apply after the static 64-query window.
    # Dense is charged its exact append; both sides already pay 512 B.
    parent_cap=align(4*10*rpp)
    ordinary=512*(kb+vb)+(0 if quantile else 1536)+parent_cap
    new_page=16384+ordinary+128
    if parents_recent:
        new_page+=16384+512*hot_bits+1280+parent_cap+128
    append=(new_page+31)//32
    initial=(prefill+total*16384+640+63)//64
    shared+=conditional_transfer
    return dict(raw_receipt=receipt[:10],raw_exact=exact,cold_header=cold,shared_header=wave,
                append_sealing=append,query_stage=1536,command_stage=staging,conditional_transfer=conditional_transfer,
                prefill_per_64=initial,physical_cold=shared+cold+append+initial,
                physical_shared=shared+wave+append+initial,ideal_header_resident=shared+append+initial,
                dense=native_dense,regular_subpages=early,recent_subpages=late)


def run(args):
    wanted={int(i) for i in args.indices.split(",")} if args.indices else None
    namespace=argparse.Namespace(captures=str(args.panel),manifest_sha256=args.sha,
        indices=args.indices,all_offsets=False,prices=str(args.prices))
    rowsizes=tuple(map(int,args.rows.split(",")))
    layers=[tuple(map(int,t)) for t in args.formats.split(",")]
    policy=[tuple(t.split("_")) for t in args.modes.split(",")]
    methods={r:specialize(r,args.sibling,args.packed_state) for r in rowsizes}
    previous=None
    headers={}
    for row,q,k,v in base.inputs(namespace):
        ident=row["id"][:3]
        if ident!=previous:
            headers.clear()
            previous=ident
        layer=row["id"][1]
        pages=row["n"]//32
        direct=2 if layer==27 else 0
        recent=62 if layer==27 and not args.global_profile else 0
        pages-=direct
        stop=pages*32
        tk,tv=k[stop:],v[stop:]
        dense=min(row["packed_fixed"],row["packed_first"])+3584
        oracle=[]

        def complete():
            if not oracle:
                oracle.append(dense_reference_bounds(q,k,v))
            return base.checked_dense(oracle[0])
        for width in rowsizes:
            rawk,rawv=k[:stop].reshape(-1,width,WIDTH),v[:stop].reshape(-1,width,WIDTH)
            prepare,replay=methods[width]
            for layout in layers:
                kb,vb=layout if layer==0 else (max(6,layout[0]-1),layout[1])
                label=f"{width}/{kb}{vb}"
                header_key=(width,kb,vb)
                if header_key not in headers:
                    headers[header_key]=seal(rawk,rawv,kb,vb,width,recent,6,args.global_profile)
                h,(n,capbytes)=headers[header_key]
                assert pages==n
                prep=prepare(q,rawk,rawv,tk,tv,h,row,recent*32//width)
                results={}
                for code,margin,beta,reserve in policy:
                    r,y=replay(prep,recent*32//width,code,float(margin)*1e-6,float(beta),int(reserve)*32//width,
                               trace=True,complete=complete,dense_bytes=len(k)*BYTE_ROW,prefix_check=args.check)
                    prefill=h[-1]+direct*(512*6+1280+capbytes)
                    cond=prep[2].coefficients[2].any(axis=0) if args.sibling else None
                    charged=ledger(r,width,recent,6,kb,vb,pages,prefill,dense,args.global_profile,cond,args.packed_state)
                    if args.join and not code.startswith(("Q","P","G","A")):
                        fixed=joined_fixed(prep,r)
                        results["_".join((code,margin,beta,reserve))+"/join"]=ledger(
                            fixed,width,recent,6,kb,vb,pages,prefill,dense,args.global_profile,cond,args.packed_state)
                    if args.audit and code=="QU":
                        if not oracle:oracle.append(dense_reference_bounds(q,k,v))
                        err=reference_error_bounds(y,oracle[0])[1].max()
                        assert err<=r[6]
                        charged["independent_error"]=float(err)
                    results["_".join((code,margin,beta,reserve))]=charged
                print(json.dumps(dict(row=row,layout=label,parents=n,cap_bytes_per_parent=capbytes,sidecar=h[-1],
                                      policies=results),allow_nan=False),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel",type=Path)
    parser.add_argument("--sha",default=PANEL)
    parser.add_argument("--prices",type=Path,default=SOLVE/"split/cadence-calibration.jsonl.gz")
    parser.add_argument("--indices",default="0,4,8,12,16,20,24,28,64,68,72,76,80,84,88,92")
    parser.add_argument("--rows",default="8,16,32")
    parser.add_argument("--formats",default="83,72")
    parser.add_argument("--modes",default="QU_50_0_2,VU_50_0_2,FR_0_0_0,FR_0_1.5_0,FT_0_0_0,FR_70_1.5_0")
    parser.add_argument("--check",choices=("all","fixed","wave"),default="all")
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--join",action="store_true")
    parser.add_argument("--sibling",action="store_true")
    parser.add_argument("--packed-state",action="store_true")
    parser.add_argument("--global-profile",type=float,default=0.)
    run(parser.parse_args())


if __name__=="__main__":
    main()
