#!/usr/bin/env python3
"""Replay actual fresh endpoint words and check source operands with independent MPFR."""
import argparse
from collections import Counter
import ctypes as C
from fractions import Fraction as F
import hashlib
import importlib.util
import json
from pathlib import Path
import os
import sys
from types import SimpleNamespace

import numpy as np


def load(name, path):
    spec = importlib.util.spec_from_file_location(name,path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def audit_scalar(gate, independent_path):
    lib = C.CDLL(str(independent_path/"scalars.dylib"))
    lib.budget_upper.argtypes=[C.c_ulong,C.c_ulong,C.c_double]
    lib.poisson_outer.argtypes=[C.c_double,C.c_double,C.c_double,C.c_int]
    lib.bennett_outer.argtypes=[C.c_double,C.c_double,C.c_double,C.c_double]
    logs, poisson, bennett = gate.logs, gate.poisson_out, gate.bennett_radius
    counts=Counter()

    def audit_log(bonus):
        result=logs(bonus)
        eta=F(1,20)*(F(1,1610)+(F(9,320) if bonus else 0))
        for n,l in zip((6,12,4),result,strict=True):
            ratio=n/eta
            assert lib.budget_upper(ratio.numerator,ratio.denominator,l)
            counts["log"]+=1
        return result

    def audit_poisson(x,width,upper):
        mu=poisson(x,width,upper)
        assert lib.poisson_outer(x,mu,width,upper), (x,mu,width,upper)
        counts["poisson"]+=1
        return mu

    def audit_bennett(s,b,width):
        r=bennett(s,b,width)
        assert lib.bennett_outer(s,b,r,width)
        counts["bennett"]+=1
        return r

    gate.logs, gate.poisson_out, gate.bennett_radius=audit_log,audit_poisson,audit_bennett
    return counts


class ByteTrace:
    """Count every line identity touched in each retained serialized byte stream."""
    def __init__(self,data):
        self.data=data
        self.lines=set()

    def __len__(self):
        return len(self.data)

    def __getitem__(self,slice_):
        assert slice_.step is None
        first,last=slice_.start,slice_.stop
        assert 0 <= first <= last <= len(self.data)
        if first != last:
            self.lines.update(range(first//128,-(-last//128)))
        return self.data[slice_]


def digest(data):
    return hashlib.sha256(data.tobytes()).hexdigest()


def check_endpoints(archive, p, issue, independent, receipts, fp32, offsets, output):
    group = fp32["group"]
    subject_receipts = {r["offset"]:r for r in fp32["checks"]}
    nominal = {r["offset"]:r["progressive"] for r in receipts["rows"]}
    with np.load(archive,allow_pickle=False) as z:
        qword = z["q"][:,4*group:4*(group+1)]
        kword = z["k"][:,group].copy()
        vword = z["v"][:,group].copy()
        positions = z["query_positions"]
    kscale=independent.min_bf_scale(kword)
    qscale=independent.min_bf_scale(qword[list(offsets)])
    k=independent.bf(kword)
    q=independent.bf(qword)
    v=independent.bf(vword)
    ki=(k*kscale).astype(np.int64)
    assert np.array_equal(ki/kscale,k)
    writer=p.Writer(p.load_producer(args.producer))
    counts=audit_scalar(issue.gate,args.independent)
    endpoints=[]
    for off in offsets:
        n = int(positions[off])+1
        m = (n-64)//128*128
        if writer.pool != m:
            writer.advance(kword,vword,m)
        row=dict(model="smollm3",workload="pg19-later-window-100000",nominal=65536,layer=17,
                 group=group,position=n-1,m=m,n=n)
        seeds=tuple(row[k] for k in ("model","workload","nominal","layer","group","position"))
        clock = issue.TapeOracle(m,p.ref.seed_for(seeds,0))
        trace = {key:ByteTrace(getattr(writer,key)) for key in ("base","fine","rank")}
        instrumented = SimpleNamespace(**trace,pool=m,offsets=writer.offsets,vmax=writer.vmax,producer=writer.producer)
        got, data = issue.paid_query(instrumented,q[off],kword[m:n],vword[:n],clock)
        frozen = subject_receipts[off]
        assert got["bill"] == frozen["actual_read_bill"]
        assert got["stops"] == frozen["stops"]
        assert got["transcript"] == nominal[off]["transcript"]
        assert got["output_sha256"] == frozen["output_words_sha256"]
        assert [max(e["ratio_upper"] for e in h[-1]["endpoints"]) for h in got["head_checks"]] == frozen["upper_RMS"]
        rank_mask=np.isin(np.arange(m),list(data[-1]))
        assert digest(np.packbits(rank_mask,bitorder="little")) == nominal[off]["rank_row_mask_sha256"]
        for kx, tx in trace.items():
            assert len(tx.lines)*128 == got["bill"][f"{kx}_B"]
        assert digest(np.asarray(sorted(trace["fine"].lines),dtype="<u4")) == got["bill"]["fine_line_ids_sha256"]
        assert digest(np.asarray(sorted(trace["rank"].lines),dtype="<u4")) == got["bill"]["rank_line_ids_sha256"]
        y=np.stack([np.frombuffer(bytes.fromhex(x),dtype="<f4") for x in got["output_words_little_endian_hex"]])
        assert digest(y)==got["output_sha256"]
        words=y.astype(np.float64)
        qi=(q[off]*qscale).astype(np.int64)
        assert np.array_equal(qi/qscale,q[off])
        assert 2*128*int(np.abs(ki).max())*int(np.abs(qi).max())<2**63
        raw=qi @ ki[:n].T
        assert np.all(raw[np.arange(4),got["pivot"]]==raw.max(1))
        delta=np.ascontiguousarray(raw-raw.max(1)[:,None])
        wl,wu=np.empty_like(delta,dtype=float),np.empty_like(delta,dtype=float)
        independent.lib.weights(delta,delta.size,-((kscale*qscale).bit_length()-1),128,wl,wu)
        assert np.all((0<=wl)&(wl<=wu)&(wu<=1))
        scale=max(independent.grid_for((words,)),independent.min_bf_scale(vword))
        V=(v[:n]*scale).astype(np.int64)
        X=(words*scale).astype(np.int64)
        assert np.array_equal(V/scale,v[:n]) and np.array_equal(X/scale,words)
        assert int(np.abs(V).max())*n < 2**63
        L=np.floor(independent.W*wl).astype(np.int64)
        U=np.ceil(independent.W*wu).astype(np.int64)
        dL,dU,N,Q=independent.dense_moments(V,L,U)
        row["replicas"]=[dict(shared_mark_sha256=frozen["posthoc"]["tape_sha256"])]
        tape=independent.mark_tape(row)
        heads=[independent.checks(h,got,row,V,scale,X[h],wl[h],wu[h],L[h],U[h],dL[h],dU[h],N[h],int(Q[h]),tape)
               for h in range(4)]
        for h, exact in enumerate(heads):
            assert exact["frozen_levels_verified"] == [exact["checks"]]*3
            final = got["head_checks"][h][-1]
            # Recompute the exact final 5% squared inequality at both mass endpoints.
            for e in final["endpoints"]:
                tot = F(final["bennett_radius_upper"])+F(final["arithmetic_residual_upper"])+F(e["penalty_upper"])
                assert tot**2 <= F(e["D"])*F(final["Q_lower"])/400
                assert F(e["ratio_upper"])**2 * F(e["D"])*F(final["Q_lower"]) >= tot**2
        print("Group",group,"offset",off,"levels",got["stops"],"maximum exact RMS error upper",
              max(h["dense_ratio_billionths_upper"] for h in heads)/1e9,flush=True)
        endpoints.append(dict(offset=off,heads=heads,bill=got["bill"],upper_RMS=frozen["upper_RMS"],
                              output_sha256=got["output_sha256"],rank_rows_sha256=nominal[off]["rank_row_mask_sha256"]))
    levels=sum(h["checks"] for ep in endpoints for h in ep["heads"])
    assert counts == dict(log=3*levels,poisson=4*levels,bennett=levels)
    output.write_text(json.dumps(dict(group=group,endpoints=endpoints,scalar_checks=counts),indent=2,sort_keys=True)+"\n")


ap=argparse.ArgumentParser(description=__doc__)
for arg in ("scratch","guard","independent","producer","output"):
    ap.add_argument(arg,type=Path)
ap.add_argument("group",type=int,choices=(0,3))
ap.add_argument("--offsets",type=int,nargs="+",default=[0,383])
args=ap.parse_args()
sys.path.insert(0,str(args.scratch))
import progressive_rows as p
import kv_cert_intervals as iv
independent = load("independent",args.independent/"independent.py")
issue=load("issue",args.guard/"replay.py")
issue.p,issue.iv,issue.gate=p,iv,load("outward_gate",args.guard/"gate.py")
issue.glo,issue.ghi=issue.gate.exact_grid(p.GRID)
archive=Path(os.environ["K_FRESH_CAPTURE"]) / "raw/smollm3/pg19-65536-later/layer_17.npz"
fp32=json.loads((args.scratch/f"fresh-fp32-g{args.group}.json").read_bytes())
assert hash_file(archive) == fp32["archive_sha256"]
assert all(hash_file(args.guard/name)==digest_ for name,digest_ in fp32["word_issuer_sha256"].items())
nominal=json.loads((args.scratch/f"fresh-transfer/L17-G{args.group}.json").read_bytes())
check_endpoints(archive,p,issue,independent,nominal,fp32,args.offsets,args.output)
