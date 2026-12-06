"""Independent charged replay of a frozen mixed-state terminal policy."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOLVE = HERE.parents[1]
WORKTREE = SOLVE.parents[1]
sys.path[:0] = [str(SOLVE / "split"), str(WORKTREE / "scripts")]

import compact_state as cs
import terminal
from exact32 import align, stream
from kv_cert_reference import dense_reference_bounds, reference_error_bounds


WIDE_FIXED = tuple(
    (name, width) for width in (128, 256, 512, 1024)
    for name in ("lpsn1~25", "lpsn1~50", "lpsn1~75", "lpvn4")
)
STATIC_FORECAST = (
    ("spc", 0, "last"), ("ssc", 25, "last"), ("ssc", 50, "rate"),
    ("ssc", 75, "last"), ("sse", 25, "rate"), ("sse", 50, "fwd"),
    ("sse", 75, "last"), ("ssh", 25, "last"), ("ssy", 25, "rate"),
    ("ssy", 50, "last"), ("ssy", 75, "fwd"), ("ssd", 25, "last"),
    ("ssd", 50, "rate"), ("ssd", 75, "fwd"),
)
FRESH_OFFSETS = (0, 20, 40, 60)
SIDE = 7552


def data_rows(panel, sha, which=None):
    raw = (panel / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == sha
    manifest = json.loads(raw)
    expected = tuple(manifest.get("primary_offsets", range(4)))
    assert expected in (tuple(range(4)), FRESH_OFFSETS)
    i = 0
    for p, prompt in enumerate(manifest["prompts"]):
        for layer in manifest["layers"]:
            leaf = f"layer_{layer:02}.npz"
            archive = panel / prompt["id"] / leaf
            assert sha256(archive.read_bytes()).hexdigest() == prompt["layer_file_sha256"][leaf]
            with np.load(archive, allow_pickle=False) as src:
                qw, kw, vw, positions = (src[k] for k in ("q", "k", "v", "query_positions"))
            assert positions.tolist() == prompt["query_positions"]
            for name, words in zip(("q", "k", "v"), (qw, kw, vw)):
                assert words.dtype == np.dtype("<u2")
                assert sha256(words.tobytes()).hexdigest() == prompt["operand_sha256_le_u16"][str(layer)][name]
            n = prompt["prefill_length"]
            n32 = (n//32)*32
            for g in range(2):
                if which is not None and not any(j in which for j in range(i, i+len(expected))):
                    i += len(expected)
                    continue
                exact = (kw[:n,g], vw[:n,g])
                packed128 = [sum(cs.J.packed(operand, first) for operand in exact)
                             for first in (False, True)]
                packed32 = 0
                for operand in exact:
                    backing, directory, _ = stream(operand[:n32])
                    packed32 += len(backing) + len(directory)
                k, v = cs.J.expand_bf16(kw[:,g]), cs.J.expand_bf16(vw[:,g])
                h = cs.J.seal(k, v, n, 8, 4)
                for slot in expected:
                    if which is None or i in which:
                        pos = int(positions[slot])
                        row = dict(i=i, id=[prompt["id"],layer,g,pos], dense=512*(pos+1), n=n, sha=prompt["layer_file_sha256"][leaf])
                        row["packed_fixed"], row["packed_first"] = [b + 512*(pos+1-n) for b in packed128]
                        row["packed32"] = packed32 + 512*(pos+1-n32)
                        yield p, slot, row, cs.J.expand_bf16(qw[slot,6*g:6*g+6]), k[:pos+1], v[:pos+1], h
                    i += 1


def wave_lengths(record):
    if "history" not in record:
        raise RuntimeError("staging requires the issued plan")
    return [len(wave["ids"] if isinstance(wave, dict) else wave[0]) for wave in record["history"]]


def billed(record, base, adaptation, amortize):
    raw_plan_io = 2*sum(align(4*length) for length in wave_lengths(record))
    query_input = 1536
    sealing = (SIDE+16384+31)//32
    p = base["n"]//32
    result = {k:v for k,v in record.items() if k!="history"}
    charge = result["charged"]
    result["staging"] = raw_plan_io
    result["query_input"] = query_input
    result["seal_append"] = sealing
    result["bill"] = charge + raw_plan_io + query_input + sealing
    # Grant the fixed arm its planning transfers and address staging free.
    result["bill_waiving_fixed_selection"] = (result["bill"] if adaptation else
        charge+query_input+sealing-record["recost"])
    # Give dense no setup overhead. The split format pays an exact input
    # read and sidecar write for prefill, amortized over decode queries.
    result["bill_with_prefill"] = result["bill"] + (p*(SIDE+16384)+amortize-1)//amortize
    return result


def run(args):
    cs.SHORT = "trio"
    if args.dictionary_training:
        import dictionary as dictionary_baseline
        words = dictionary_baseline.fit(args.dictionary_training)
    else:
        words = None
    which = None if not args.indices else set(map(int,args.indices.split(",")))
    previous = None
    prediction = None
    for ip, slot, row, q, k, v, header in data_rows(args.panel, args.manifest, which):
        data = cs.prep(q,k,v,row["n"],header,8,4,False)
        reference = []

        def exact():
            if not reference:
                reference.append(dense_reference_bounds(q, k, v))
            return reference[0]

        def complete():
            return cs.checked_dense(exact())

        adaptive, y = terminal.run(data,row,"apc",trace=True,complete=complete)
        sampled = (args.audit_all or slot == 0 and ip % 2 == 0 and row["id"][2] == 0)
        if sampled:
            upper = reference_error_bounds(y,exact())[1]
            assert np.max(upper) <= adaptive["bound"] <= .05
        else:
            upper = None
        records = {"apc0":billed(adaptive,row,True,args.amortize)}
        for name,width in WIDE_FIXED:
            m,y = cs.run(data,row,8,4,False,name,width,trace=True,complete=complete)
            records[f"{name}:{width}"] = billed(m,row,False,args.amortize)
        if adaptive["terminal"]:
            kt,vt = header[:2]
            b = cs.scores(q,k[len(kt)*32:])[1].max(1)
            _, snap_n, _ = cs.measure(q,cs.round_bf16(kt),vt,b)
            _, num, _ = cs.measure(q,kt,vt,b)
            snaps = (snap_n-num)/data[3][0][:,None,None]
            identifier = tuple(row["id"][:3])
            if identifier!=previous:
                prediction = None
                if words is not None and row["id"][1:3]==[0,0]:
                    prediction, known = dictionary_baseline.predict(words,vt)
                previous = identifier
            dictionary = None
            if prediction is not None:
                _, change, _ = cs.measure(q,cs.round_bf16(kt),prediction-vt,b)
                dictionary = (snaps,change/data[3][0][:,None,None])
            for mode, margin, free in STATIC_FORECAST:
                if mode=="ssd" and dictionary is None:
                    continue
                nudges = dictionary if mode=="ssd" else snaps if mode=="ssy" else None
                name = f"{mode}{margin}/{free}"
                m,y = terminal.run(data,row,mode=mode,margin=margin,free=free,
                                   trace=True,complete=complete,nudges=nudges)
                records[name] = billed(m,row,False,args.amortize)
        dense = min(row[field] for field in ("packed32","packed_fixed","packed_first")) + 3584
        print(json.dumps(dict(**row, dense_charged=dense, policies=records,
                              direct_upper=None if upper is None else float(upper.max())),
                         allow_nan=False),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel",type=Path)
    p.add_argument("--manifest",required=True)
    p.add_argument("--indices")
    p.add_argument("--amortize",type=int,default=64)
    p.add_argument("--audit-all",action="store_true")
    p.add_argument("--dictionary-training", type=Path)
    run(p.parse_args())


if __name__=="__main__":
    main()
