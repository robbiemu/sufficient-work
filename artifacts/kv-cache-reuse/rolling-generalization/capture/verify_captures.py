"""Check the published input and output hash chains, every BF16 operand and every reached seal."""
from argparse import ArgumentParser
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np


def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def array_hash(array):
    assert array.flags.c_contiguous
    return sha256(memoryview(array).cast("B")).hexdigest()


def verify_case(root, spec, input_sha):
    model,workload,n=spec["model_key"],spec["workload"],spec["nominal_context"]
    slug=f"{workload}-{n}"
    raw=root/"raw"/model/slug
    case=json.loads((raw/"manifest.json").read_text())
    assert all(case[k]==value for k,value in spec.items())
    pinned=json.loads((root/"models"/model/"pinned.json").read_text())
    assert all(case[k]==value for k,value in pinned.items())
    assert case["frozen_inputs_sha256"]==input_sha
    generation=np.asarray(case["generated_ids"],dtype="<u4")
    tokens=np.load(raw/"token_ids.npy",allow_pickle=False)
    inputs=root/"inputs"/model/slug
    prefill=np.load(inputs/"prefill.npy",allow_pickle=False)
    positions=np.asarray(case["query_positions"],dtype="<i8")
    steps,n0=spec["requested_generated"],spec["prefill_length"]
    assert n0+steps==n-64 and steps==384
    assert tokens.dtype==prefill.dtype==np.dtype("<u4")
    assert len(tokens)==case["length"]==n0+steps
    assert np.array_equal(tokens,np.concatenate((prefill,generation)))
    assert np.array_equal(positions,np.arange(n0,n0+steps))
    assert file_hash(raw/"token_ids.npy")==case["token_file_sha256"]
    assert file_hash(inputs/"prefill.npy")==spec["prefill_npy_sha256"]
    assert array_hash(tokens)==case["token_ids_sha256_le_u32"]
    assert array_hash(prefill)==spec["prefill_sha256_le_u32"]
    stop=case["generation_stop_token_ids"]
    if isinstance(stop,int):
        stop=[stop]
    eos=np.flatnonzero(np.isin(generation,stop)).tolist()
    assert eos==case["stop_token_offsets"] and (eos[0] if eos else None)==case["first_eos_offset"]
    pre_eos=eos[0] if eos else steps
    assert pre_eos==case["pre_eos_call_count"]
    layers,heads,groups,dim=(pinned[k] for k in ("layers","query_heads","kv_heads","dim"))
    expected={f"layer_{i:02d}.npz" for i in range(layers)}
    assert {p.name for p in raw.glob("layer_*.npz")}==set(case["layer_file_sha256"])==expected
    for i in range(layers):
        archive=raw/f"layer_{i:02d}.npz"
        assert file_hash(archive)==case["layer_file_sha256"][archive.name]
        with np.load(archive,allow_pickle=False) as arrays:
            assert set(arrays.files)=={"q","k","v","query_positions"}
            assert arrays["query_positions"].dtype==positions.dtype
            assert np.array_equal(arrays["query_positions"],positions)
            for key in ("q","k","v"):
                data=arrays[key]
                wanted=(steps,heads,dim) if key=="q" else (len(tokens),groups,dim)
                assert data.dtype==np.dtype("<u2") and data.shape==wanted
                assert array_hash(data)==case["operand_sha256_le_u16"][str(i)][key]
                for start in range(0,len(data),4096):
                    assert np.all((data[start:start+4096]&0x7f80)!=0x7f80),(slug,i,key,start)
    front=(positions+1-64)//128*128
    seals=(np.flatnonzero(np.diff(front))+1).tolist()
    assert seals==[127,255,383]
    return dict(id=case["id"],model=model,workload=workload,nominal_context=n,
                query_heads=heads,kv_heads=groups,heads_per_group=heads//groups,dimension=dim,
                layers=layers,calls=steps,visible_rows=[int(positions[0]+1),int(positions[-1]+1)],
                config_max_position_embeddings=case["config_max_position_embeddings"],
                extrapolation=bool(int(positions[-1]+1)>case["config_max_position_embeddings"]),
                first_eos_offset=case["first_eos_offset"],pre_eos_call_count=pre_eos,
                fixed_length_seal_offsets=seals,pre_eos_seal_offsets=[s for s in seals if s<pre_eos],
                generation_sha256_le_u32=array_hash(generation),prefill_sha256_le_u32=spec["prefill_sha256_le_u32"],
                token_file_sha256=case["token_file_sha256"],manifest_sha256=file_hash(raw/"manifest.json"),
                layer_archives_verified=layers,full_arrays_verified=layers*3)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("--allow-partial",action="store_true")
    args=ap.parse_args()
    root=args.root
    verify=root/"verification"
    verify.mkdir(exist_ok=True)
    plan=root/"inputs/manifest.json"
    pin=file_hash(plan)
    assert pin=="74c457777c26492e5906a158be5b51b9ed68047c57404a681e1823efbe17c45e",pin
    cases=json.loads(plan.read_text())["cases"]
    assert len(cases)==18 and len({r["id"] for r in cases})==18
    rows=[]
    for row in cases:
        key=row["model_key"]
        slug=f"{row['workload']}-{row['nominal_context']}"
        manifest=root/"raw"/key/slug/"manifest.json"
        if args.allow_partial and not manifest.exists():
            continue
        receipt=verify/f"{row['id']}.json"
        # Only incremental progress checks use the cache. A final verification reads every byte anew.
        fresh_already=False
        if args.allow_partial and receipt.exists():
            checked=json.loads(receipt.read_text())
            fresh_already=(checked["manifest_sha256"]==file_hash(manifest) and
                           checked["verifier_sha256"]==file_hash(Path(__file__)))
        if not fresh_already:
            checked=verify_case(root,row,pin)
            checked["verifier_sha256"]=file_hash(Path(__file__))
            receipt.write_text(json.dumps(checked,indent=2,sort_keys=True)+"\n")
        rows.append(checked)
        print(checked["id"],checked["calls"],checked["first_eos_offset"],flush=True)
    if len(rows)==len(cases):
        # Independently verify the two Qwen tokenizers agree on each captured prefix.
        for n in (16384,32768,65536):
            for w in ("pg19","ruler"):
                a,b=[np.load(root/"inputs"/m/f"{w}-{n}"/"prefill.npy",allow_pickle=False)
                     for m in ("qwen2","qwen3")]
                assert np.array_equal(a,b)
        summary=dict(input_manifest_sha256=pin,verified_cases=len(rows),cases=rows,
                     model_histories=len(rows),full_stack_calls=sum(r["calls"] for r in rows),
                     layer_invocations=sum(r["calls"]*r["layers"] for r in rows),
                     head_outputs=sum(r["calls"]*r["layers"]*r["query_heads"] for r in rows),
                     raw_layer_archives=sum(r["layers"] for r in rows),
                     full_raw_arrays=sum(r["full_arrays_verified"] for r in rows),
                     distinct_decode_time_seals=sum(len(r["fixed_length_seal_offsets"]) for r in rows),
                     cases_with_eos=sum(r["first_eos_offset"] is not None for r in rows),
                     pre_eos_stack_calls=sum(r["pre_eos_call_count"] for r in rows),
                     pre_eos_seals=sum(len(r["pre_eos_seal_offsets"]) for r in rows))
        (root/"capture-verification.json").write_text(json.dumps(summary,sort_keys=True,indent=2)+"\n")
        manifests={}
        for row in rows:
            path=root/"raw"/row["model"]/f"{row['workload']}-{row['nominal_context']}"/"manifest.json"
            stored=json.loads(path.read_text())
            original=(json.dumps(stored,sort_keys=True,indent=2)+"\n").encode()
            assert sha256(original).hexdigest()==row["manifest_sha256"]
            manifests[row["id"]]=stored
        packed=(json.dumps(manifests,sort_keys=True,separators=(",",":"))+"\n").encode()
        (root/"history-manifests.json.gz").write_bytes(gzip.compress(packed,compresslevel=9,mtime=0))


if __name__=="__main__":
    main()

