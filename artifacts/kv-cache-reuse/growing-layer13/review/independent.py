"""Audit selected growth events using physical selected V lines and independent targets."""
import argparse
from decimal import Decimal as Dec, localcontext
import gzip
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

for setting in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[setting] = "1"
import numpy as np


def digest(a):
    return hashlib.sha256(a).hexdigest()


def bf(words):
    w = words.astype(np.int32)
    e, f = w >> 7 & 255, w & 127
    return np.ldexp(((1 - 2*(w >> 15)) * (f + 128*(e > 0))).astype(float),
                    np.where(e > 0, e-134, -133))


def selected(tape, keep):
    """Read only charged lines: tile headers supply every row offset."""
    directory, stream = tape.directory(), tape.stream
    magic, pool, width, version = struct.unpack_from("<8sQQQ", directory)
    assert (magic, pool, width, version) == (b"KVVAL001", len(keep), 128, 1)
    starts = np.frombuffer(directory, "<u8", pool//128 + 1, 32)
    widths_by_tag = np.array([4, 6, 8, 16])
    decoded = []
    bill = len(directory)
    for tile, wants in enumerate(keep.reshape(-1, 128)):
        if not wants.any():
            continue
        beg, stop = map(int, starts[tile:tile+2])
        assert beg % 128 == stop % 128 == 0
        first = np.frombuffer(stream, np.uint8, 128, beg).copy()
        tags = ((first[:32, None] >> np.array([0, 2, 4, 6])) & 3).ravel()
        widths = widths_by_tag[tags]
        size = 16*widths + 4*(widths != 16)
        at = np.r_[32, 32 + size.cumsum()[:-1]]
        rows = np.flatnonzero(wants)
        lines = {0}
        for i in rows:
            lines.update(range(at[i]//128, (at[i] + size[i]-1)//128 + 1))
        scratch = np.zeros(stop-beg, dtype=np.uint8)
        scratch[:128] = first
        for line in lines - {0}:
            off = 128*line
            scratch[off:off+128] = np.frombuffer(stream, np.uint8, 128, beg+off)
        bill += 128 * len(lines)
        out = np.zeros((128, 128))
        for bits in widths_by_tag:
            chosen = rows[widths[rows] == bits]
            if len(chosen) == 0:
                continue
            offsets = at[chosen, None]
            if bits == 16:
                out[chosen] = bf(scratch[offsets + np.arange(256)].view("<u2"))
            else:
                scale = scratch[offsets + np.arange(4)].view("<f4").astype(float)
                packet = scratch[offsets + 4 + np.arange(16*bits)]
                coeff = np.unpackbits(packet, axis=1, bitorder="little").reshape(-1, 128, bits) @ (1 << np.arange(bits))
                coeff -= (coeff >= 1 << (bits-1)) * (1 << bits)
                out[chosen] = scale * coeff
        decoded.append(out[rows])
    return (np.concatenate(decoded) if decoded else np.empty((0, 128))), bill


def integer_features(q, k, lut):
    def quantize(x, axes):
        exponent = np.frexp(np.max(abs(x), axis=axes, keepdims=True))[1] - 15
        return np.clip(np.rint(x / np.exp2(exponent)), -32767, 32767).astype(np.int64), exponent.squeeze(axes)
    qi, qe = quantize(q, 1)
    ki, ke = quantize(k.reshape(-1,128,128), (1,2))
    d = qi @ ki.transpose(0,2,1)
    gap = np.ldexp((d.max(2, keepdims=True) - d).astype(float), (ke[:,None] + qe[None])[:,:,None])
    ix = np.minimum(len(lut)-1, np.floor(np.minimum(gap,255.)+.5)).astype(np.int64)
    return ((lut[ix].astype(np.int32).sum(1) + 3)//6).astype(np.uint8)


def exact_dot_weight_oracle(q, kw, vw):
    """One head. Integer dot differences and 60-decimal-place softmax/moments."""
    idx = np.arange(65536)
    ex = (idx >> 7) & 255
    bitvalues = np.array([
        (1 if i < 32768 else -1) * ((128 + (i & 127)) << (int(e)-1) if e else i & 127)
        for i,e in zip(range(65536), ex)], dtype=object)
    dots = bitvalues[kw] @ bitvalues[q]
    with localcontext() as ctx:
        ctx.prec = 60
        factor = (Dec(2) ** -266) / Dec(128).sqrt()
        maximum = max(dots)
        weights = np.array([(Dec(s-maximum)*factor).exp() for s in dots], dtype=object)
        z = sum(weights)
        vf = bitvalues[vw]
        unit = Dec(2) ** -133
        # Fixed-point values are integers in units 2^-133, so no input conversion loses bits.
        y = np.array([float(v*unit/z) for v in weights @ vf])
        energy = np.sum(vf * vf, axis=1)
        rms = float(((sum(weights*energy)/z).sqrt())*unit)
        return y, rms


def main():
    parser=argparse.ArgumentParser()
    for name in ("source", "capture", "manifest", "case", "output"):
        parser.add_argument(name)
    parser.add_argument("--offsets", nargs="+", type=int, required=True)
    parser.add_argument("--groups", nargs="+", type=int, default=[0,1])
    parser.add_argument("--decimal-offset", type=int)
    args=parser.parse_args()
    here=Path(args.source).resolve()
    destination=Path(args.output).resolve()
    sys.path.insert(0,str(here))
    spec=importlib.util.spec_from_file_location("growing_audit",here/"replay.py")
    g=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g)
    manifest=Path(args.manifest).resolve()
    p,=[v for v in json.loads(manifest.read_bytes())["prompts"] if v["id"]==args.case]
    operands=Path(args.capture).resolve()/args.case/"layer_13.npz"
    assert digest(operands.read_bytes())==p["layer_file_sha256"]["layer_13.npz"]
    with np.load(operands) as data:
        qq,kw,vw = (data[s] for s in ("q","k","v"))
        assert data["query_positions"].tolist()==p["query_positions"]
    sample=args.offsets
    assert sample==sorted(set(sample)) and sample[0]==0
    stops=[p["query_positions"][i] for i in sample]
    min_seals={i for i,z in enumerate(p["query_positions"]) if i and i<=max(sample) and (z+1-64)%128==0}
    assert min_seals <= set(sample)
    report={"case":args.case,"manifest":digest(manifest.read_bytes()),"operands":digest(operands.read_bytes()),
            "replay":digest((here/"replay.py").read_bytes()),"rows":[]}
    with TemporaryDirectory() as temp:
        hybrid=Path(temp)/"hybrid_engine.py"
        subprocess.run(["patch","-s","-o",str(hybrid),str(here.parent/"projection/cert_projection.py"),
                        str(here.parent/"hybrid-options.patch")],check=True)
        g.setup(temp)
        import compact_projection as compact
        import coded_projection as cp
        import growing_wire as gw
        import audit_deflate as ad
        engine=cp.engine
        init_private=gw.Values.__init__
        run_private, execute_private = g.sparse_call,engine.execute
        output_private = g.receipt_output
        open_private=engine.opening_plan
        for group in args.groups:
            taps={}
            state={"num_arm":0}
            lookup={bf(qq[i,6*group:6*group+6]).tobytes():i for i in sample}
            assert len(lookup)==len(sample)
            raw=bf(vw[:,group]); k=bf(kw[:,group])

            def physical(self,tolerance):
                init_private(self,tolerance); taps[tolerance]=self

            def opening(code,units,sig,scale,tail,fixed):
                mask,cut,e=open_private(code,units,sig,scale,tail,fixed)
                state["spool"]=np.array([ad.spool_size(t) for t in code.transpose(1,0,2)])
                powers=(np.where(mask[None],0,code).astype(np.int64)**2).sum(2)
                with localcontext() as ctx:
                    ctx.prec=58
                    for h in range(6):
                        true=sum(Dec(int(v)).sqrt()*Dec(float(u))*Dec(float(s)) for v,u,s in zip(powers[h],units[h],sig))
                        assert true<=Dec(float(e[h]))
                return mask,cut,e

            def observe(out,bound,target,rms):
                off=state["off"]; n=p["query_positions"][off]+1
                if state.get("dense_for")!=off:
                    q=bf(qq[off,6*group:6*group+6])
                    # Use a different reduction from the group replay. Repeating once per arm would add no information.
                    logits=np.einsum("ij,hj->hi",k[:n],q,optimize=False)/math.sqrt(128)
                    wt=np.exp(logits-logits.max(1)[:,None]); wt/=wt.sum(1)[:,None]
                    state["target"]=np.einsum("hi,ij->hj",wt,raw[:n],optimize=False)
                    state["rms"]=np.sqrt(np.einsum("hi,i->h",wt,(raw[:n]**2).sum(1)))
                    if off==args.decimal_offset and group==args.groups[0]:
                        state["decimal"]=exact_dot_weight_oracle(qq[off,6*group],kw[:n,group],vw[:n,group])
                    state["dense_for"]=off
                rates=np.linalg.norm(out-state["target"],axis=1)/state["rms"]
                assert np.all(np.isfinite(rates) & (rates<=bound) & (bound<=.05))
                result=output_private(out,bound,target,rms)
                assert np.max(np.abs(rates-result["observed"]))<3e-12
                state["stats"][state["arm"]]=dict(observed_max=float(rates.max()), bound_max=float(np.max(bound)))
                if off==args.decimal_offset and group==args.groups[0]:
                    yy,rr=state["decimal"]
                    exacterr=float(np.linalg.norm(out[0]-yy)/rr)
                    assert exacterr<=bound[0] and abs(rates[0]-exacterr)<3e-13
                    state["stats"][state["arm"]]["decimal_head0"]=exacterr
                return result

            def execute(q,keys,vals,pool,fields,cap,bank,publish,hook):
                current=state["snap"]
                if current is None:
                    assert bank==[]
                else:
                    covered=current["point"].shape[1]*128
                    oldmask=np.unpackbits(current["mask"],bitorder="little")
                    feats=integer_features(current["q"],k[:covered],compact.LUT)
                    true=(feats*oldmask.reshape(-1,128)).ravel()
                    for h in range(6):
                        replica=bank[0]["code"][h].ravel()
                        assert np.array_equal(replica[:covered],true) and not np.any(replica[covered:])
                    assert not np.any(bank[0]["point"][:,covered//128:]) and not np.any(bank[0]["gamma"][:,covered//128:])
                row,new=execute_private(q,keys,vals,pool,fields,cap,bank,publish,hook)
                assert not row["fallback"]
                mask=row["mask"].ravel()
                assert digest(np.packbits(mask,bitorder="little").tobytes())==row["mask_sha"]
                actual,lines=selected(taps[.02],mask)
                assert np.array_equal(actual,vals[:pool][mask])
                state["lines"]=lines+256*(len(keys)-pool)
                size=state["spool"]
                assert np.array_equal(size,row["compressed_spool"])
                state["read_spool"]=int(size[mask.reshape(-1,128).any(1)].sum())
                if publish:
                    assert new is not None and np.array_equal(new["q"],q) and np.array_equal(np.unpackbits(new["mask"],bitorder="little"),mask)
                    feature=integer_features(q,k[:pool],compact.LUT)*mask.reshape(-1,128)
                    total=feature.sum(1)
                    sel=np.zeros((pool,128))
                    sel[mask]=actual
                    center=bf(fields[0])
                    support=total>0
                    mu=np.einsum("pi,pid->pd",feature,sel.reshape(-1,128,128))[support]/total[support,None]-center[support]
                    point=np.ldexp(new["point"].astype(float),new["exp"][:,:,:,None]).reshape(-1,128)
                    assert np.all(np.linalg.norm(mu-point[support],axis=1)<=new["gamma"][0,support]+1e-13)
                    assert not np.any(point[~support])
                return row,new

            def sparse(q,keys,vals,fields,cap,pool,key_size,bits,kints,snapshot,publish,target,rms):
                ordinal=state["num_arm"]%2
                off=lookup[q.tobytes()]
                state.update(off=off,snap=snapshot,arm=("static","shared")[ordinal])
                if ordinal==0:
                    state["stats"]={}
                state["num_arm"]+=1
                receipt,after=run_private(q,keys,vals,fields,cap,pool,key_size,bits,kints,snapshot,publish,target,rms)
                assert receipt["bill"]["value_read"]==state["lines"]
                assert receipt["bill"]["spool_write"]==int(state["spool"].sum())
                assert receipt["bill"]["spool_read"]==state["read_spool"]
                if ordinal==1:
                    state["arm"]="complete"
                    history_out.append(state["stats"])
                return receipt,after

            history_out=[]
            with patch.object(gw.Values,"__init__",physical),patch.object(engine,"execute",execute),patch.object(engine,"opening_plan",opening),patch.object(g,"sparse_call",sparse),patch.object(g,"receipt_output",observe):
                rows=g.replay_group(group,dict(p,query_positions=stops),qq[sample],kw,vw,None)
            for real,item,stats in zip(sample,rows,history_out,strict=True):
                compact_rows={name:{s:a[s] for s in ("bytes","output_sha256","bill", *(("mask_sha256","snapshot_rows","snapshot_published") if name!="complete" else ()))}
                              for name,a in item["arms"].items()}
                assert all(s["bytes"]%128==0 and s["bytes"]==sum(s["bill"].values()) for s in compact_rows.values())
                report["rows"].append(dict(group=group,offset=real,n=item["rows"],pool=item["sealed"],arms=compact_rows,check=stats))
    destination.write_text(json.dumps(report,separators=(",",":"))+"\n")
    print(args.case,len(report["rows"]),"independently checked group events",flush=True)


if __name__=="__main__":
    main()
