#!/usr/bin/env python3
"""Condition actual-greedy packed reads on frozen schedules and count exact harvest."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

import kv_cert_intervals as cert
from replay_kv_decoder_headroom import expand_bf16
from replay_leaf_width import build_index, digest, read_operands
import replay_paired_mass as reader
from replay_paired_mass import Call, PackedIndex, bits



def verify_schedule(p, offset, n, m, row):
    assert row["prompt"] == p["id"] and row["offset"] == offset
    assert row["position"] == n - 1 and row["n"] == n and row["pool"] == m
    return row["methods"]["first_entry"]


def process_group(prompt, pidx, layer, group, q, k, primary, stages):
    positions = np.asarray(prompt["query_positions"])
    ns = positions + 1
    pools = (ns - 64) // 128 * 128
    mmax = int(np.max(pools))
    order, _ = build_index(expand_bf16(k[:mmax]))
    choices = [("spatial", order, w) for w in (8,32,128,1024,16384)]
    choices += [("chronological_seals", np.arange(mmax),128)]
    for pool in np.unique(pools):
        old, _ = build_index(expand_bf16(k[:pool]))
        assert np.array_equal(order[:pool], old)
    versions = {(label,w,arm): np.full(len(layout)//w,-1,dtype=int)
                for label,layout,w in choices for arm in ("sample","joint")}
    rec = None
    for off in primary:
        n = int(ns[off])
        m = int(pools[off])
        if rec is None or rec.reader.n != m:
            rec = PackedIndex(k[:m])
        query = expand_bf16(q[off])
        call = Call(query, expand_bf16(k[m:n]), rec)
        prior = stages[prompt["id"],layer,group,off]
        stage = verify_schedule(prompt,off,n,m,prior)
        rng = np.random.Generator(np.random.PCG64(
            np.random.SeedSequence([7,pidx,layer,group,n-1])
        ))
        marks = 1. - rng.random(m)
        precise_sample,_ = call.sample_mask(marks,stage)
        joint,_ = call.ordinary(precise_sample,40)
        assert np.all(precise_sample <= joint)
        assert np.all(call.evidence(joint)[3] <= cert.down(1./40.))
        audits = []
        for arm, observed in (("sample",precise_sample),("joint",joint)):
            # Each true bit certifies that both raw key rows were decoded on
            # this exact visit. An earlier visit only contributes if all rows
            # in the complete region were available at that one visit.
            exact = np.repeat(observed,2)
            for label,layout,w in choices:
                count = m // w
                version = versions[label,w,arm][:count]
                active = version >= 0
                ages = off - version[active]
                assert np.all(ages > 0)
                memberships = layout[:count*w].reshape(count,w)
                assert np.all(memberships < m)
                publish = exact[memberships].all(axis=1)
                audits.append(dict(
                    arm=arm,layout=label,width=w,count=count,
                    prior_count=int(active.sum()),publish_count=int(publish.sum()),
                    mean_age=float(np.mean(ages)) if len(ages) else None,
                    max_age=int(np.max(ages)) if len(ages) else None,
                    distinct_directions=len(np.unique(version[active])),
                    metadata_writes_to_partition=76*int(publish.sum()) + (1544 if publish.any() else 0),
                ))
                version[publish] = off
        yield dict(
            prompt=prompt["id"],workload=prompt["workload"],layer=layer,group=group,
            context=prompt["nominal_context"],offset=off,position=n-1,pool=m,n=n,
            sampled_stage_dense_fallback=stage["fallback"],regions=audits,
            key_reads={a:rec.fixed+(n-m)*256+128*int((method & ~rec.raw).sum())
                       for a,method in (("sample",precise_sample),("joint",joint))},
            exact_lines={a:bits(method) for a,method in (("sample",precise_sample),("joint",joint))},
        )


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for f in ("captures","manifest","stages","output"):
        ap.add_argument(f,type=Path)
    a=ap.parse_args()
    panel=json.loads(a.manifest.read_bytes())
    with gzip.open(a.stages,"rt") as f:
        stages=json.load(f)
    assert stages["sha256"]["manifest"] == digest(a.manifest)
    by_id={(r["prompt"],r["layer"],r["group"],r["offset"]):r for r in stages["rows"]}
    rows=[]
    for pidx,p in enumerate(panel["prompts"]):
        if p["nominal_context"] != 32768:
            continue
        for file,expected in p["layer_file_sha256"].items():
            layer=int(Path(file).stem.split("_")[-1])
            qq,kk,_=read_operands(a.captures,p,file,expected)
            for g in range(2):
                rows.extend(process_group(p,pidx,layer,g,qq[:,6*g:6*(g+1)],kk[:,g],
                                          panel["primary_offsets"],by_id))
                print(p["id"],layer,g,flush=True)
    body=dict(
        rows=rows, scope="Conditional on sampled-stage schedule from exact BF16 offline",
        packed_unit_rows=2, complete_region_needs_single_old_query=True,
        sha256=dict(source=digest(Path(__file__)),manifest=digest(a.manifest),stages=digest(a.stages),
                    paid_reader=digest(Path(reader.__file__)),
                    packed_format=digest(Path(reader.packed.__file__)),
                    codebook=digest(reader.packed.DICTFILE))
    )
    with a.output.open("wb") as o:
        with gzip.GzipFile(filename="",mode="wb",fileobj=o,mtime=0) as f:
            f.write(json.dumps(body,sort_keys=True,separators=(",", ":"),allow_nan=False).encode())


if __name__=="__main__":
    main()
