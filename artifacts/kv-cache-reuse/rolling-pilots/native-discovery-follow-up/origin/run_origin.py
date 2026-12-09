#!/usr/bin/env python3
"""Compare a paid origin with canonical-pivot retrieval using the same writer."""
import argparse
from hashlib import sha256
import importlib.util
import inspect
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from origin import ScoreOrigin, signed_dot_bounds


def load_panel(path):
    module = importlib.util.spec_from_file_location("frozen_cohort",path)
    panel = importlib.util.module_from_spec(module)
    module.loader.exec_module(panel)
    return panel


def shifted_weights(library, dots, scale, ids):
    heads = np.arange(len(ids))
    positive = np.ascontiguousarray(dots-dots[heads,ids,None],dtype=np.int64)
    assert scale>0 and scale&(scale-1)==0
    lower,upper = np.empty_like(positive,dtype=float),np.empty_like(positive,dtype=float)
    library.weights(positive, positive.size, 1-scale.bit_length(), 128, lower, upper)
    assert np.isfinite(lower).all() and np.isfinite(upper).all()
    return lower,upper


def origin_audit(panel):
    code=inspect.getsource(panel.verify)
    old='    assert np.array_equal(dots.argmax(1), result["pivot"])\n'
    assert code.count(old)==1
    changed=(
        '    origins=np.asarray(result["score_origin_rows"],dtype=int)\n'
        '    witness=np.r_[0,np.arange(m,n)]\n'
        '    assert np.array_equal(witness[dots[:,witness].argmax(1)],origins)\n'
        '    gap=dots.max(1)-dots[np.arange(len(origins)),origins]\n'
        '    record["true_earliest_max"]=dots.argmax(1).tolist()\n'
        '    record["score_origin_logit_gap"]=(gap.astype(float)/(scale*np.sqrt(128))).tolist()\n'
        '    if np.any(gap):\n'
        '        lower,upper=shifted_weights(library,dots,scale,origins)\n'
    )
    code=code.replace(old,changed).replace('result["pivot"]','result["score_origin_rows"]')
    code=code.replace('exact_pivot=result[','score_origin_rows=result[')
    namespace=dict(vars(panel),shifted_weights=shifted_weights)
    exec(compile(code,str(panel.__file__),"exec"),namespace)
    return namespace["verify"]


def compare_site(label, results, archive, current):
    baseline_rows={row["offset"]:row for row in archive}
    comparison=[]
    for row,post in zip(results,current,strict=True):
        base=baseline_rows[row["offset"]]
        same=not (max(post.get("score_origin_logit_gap",[np.inf]))>0)
        if same:
            assert row.get("stops")==base.get("stops")
            assert row["output_sha256"]==base["output_sha256"]
            assert row["V_B"]==base["V_B"]
        comparison.append(dict(offset=row["offset"],same_weight_origin_as_max=same,
                               original_pivot_K_B=base["paid_K_B"],paid_K_B=row["paid_K_B"],
                               saved_K_B=base["paid_K_B"]-row["paid_K_B"],
                               baseline_fine_rows=base.get("native_rows_with_fine_codes"),
                               bought_fine_rows=row.get("native_rows_with_fine_codes"),
                               V_B=row["V_B"],origin_rows=row.get("score_origin_rows"),
                               paid_cap=row.get("upper_RMS",row.get("normalized_error_ceiling")),
                               original_RMS_upper=[x/10**9 for x in post["directed_realized_RMS_billionths"]],
                               ordinary_mass_upper=post.get("ordinary",{}).get("ordinary_upper"),
                               ordinary_exact_observed_upper=post.get("ordinary_unopened_fraction_directed")))
    return dict(site=label,calls=comparison)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","config","mpfr","panel","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--lengths",nargs="+",type=int,default=(16384,32768,65536))
    parser.add_argument("--fresh",type=Path)
    parser.add_argument("--old-paid",type=Path)
    parser.add_argument("--mixed",action="store_true")
    args=parser.parse_args()
    assert __debug__ and args.repo==Path.cwd() and np.__version__=="2.5.5"
    args.out.mkdir(exist_ok=True)
    panel=load_panel(args.panel)
    hull,backing,ordinary,audit,mpfr,sources=panel.prepare(args.repo,args.config,args.mpfr,args.out)
    origin=ScoreOrigin(hull)
    packet=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    cal=hull.ph.CAL
    if not args.mixed:
        cal=tuple(k for k in cal if k.startswith("ruler-"))
        assert set(cal)==set(panel.TRAIN)
        hull.ph.CAL=hull.cells.CAL=cal
    for name,pin in panel.TRAIN.items():
        assert panel.digest(args.raw/name/"layer_17.npz")==pin
    with np.load(args.raw/"ruler-65536/layer_17.npz",allow_pickle=False) as f:
        alphabet=backing.encode_bank(f["k"][:,0])
    prior=packet/"regional-hull/packed-backing"
    ledger=packet/"bound-slack/ladder/ladder-pg19-v2.json"
    specs={case["nominal"]:case for case in json.loads(ledger.read_bytes())["cases"]}
    if args.fresh:
        assert args.old_paid and not args.mixed
        qword,k,v,positions,manifest=panel.load_capture(args.fresh,args.config)
        sites=[("later-window",65536,qword,k,v,positions,panel.IDENTITY,panel.SCHEDULE,panel.SEALS,
                json.loads(args.old_paid.read_bytes())["rows"],manifest["layer_file_sha256"]["layer_17.npz"])]
    else:
        original=json.loads((prior/("paid64-final-center.json" if args.mixed else "ladder-final-center.json")).read_bytes())
        baselines={x["nominal"]:x["rows"] for x in original["cases"]}
        sites=[]
        for length in args.lengths:
            spec=specs[length]
            archive=args.raw/f"pg19-{length}"/"layer_17.npz"
            actual=panel.digest(archive)
            assert actual==spec["archive_sha256"]
            assert panel.digest(args.config)==json.loads(archive.with_name("manifest.json").read_bytes())["checkpoint_sha256"]["config.json"]
            with np.load(archive,allow_pickle=False) as f:
                qword=f["q"][:,:4].copy();k=f["k"][:,0].copy();v=f["v"][:,0].copy();positions=f["query_positions"].copy()
            seal={x["offset"]:x["pool"] for x in spec["publication"]}
            sites.append((str(length),length,qword,k,v,positions,("smollm3","pg19",length,17,0),
                          (0,383),seal,baselines[length],actual))

    paid=dict(scope="paid fixed score origin and original numeric threshold grid",calibration=list(cal),
              base_reader_pins=sources,code_pins={str(f.name):panel.digest(f) for f in
                [Path(__file__),Path(__file__).with_name("origin.py"),args.panel,args.mpfr,
                 Path(__file__).with_name("plan.md")]},cases=[])
    checked={"cases":[]}
    comparison=[]
    for label,length,qword,k,v,positions,identity,schedule,seals,baseline,archive in sites:
        panel.IDENTITY=identity
        verifier=origin_audit(panel)
        phases=(int(positions[0]),int(positions[383]))
        assert phases==(length-448,length-65)
        hull.cells.PHASES["target"]=phases
        pool=(positions+1-64)//128*128
        basis,widths=hull.ph.train(args.raw,"external-target",256)
        writer=hull.Writer(hull.learn(args.raw,phases,cal),hull.ph.Records(basis,widths),phases)
        store=backing.Backing(alphabet)
        all_rows,audit_rows=[],[]
        pub=[]
        paid["cases"].append(dict(site=label,archive_sha256=archive,publication=pub,rows=all_rows))
        checked["cases"].append(dict(site=label,rows=audit_rows))
        queries=hull.ph.prior.decode(qword)
        previous=0
        for off in schedule:
            m,n=int(pool[off]),int(positions[off])+1
            for boundary,size in sorted(seals.items()):
                if previous<size<=m:
                    stage=backing.publication(writer,store,k,v,size)
                    stage["offset"]=boundary
                    pub.append(stage)
                    previous=size
            assert m==store.rows
            result, state=origin.serve(panel,writer,store,queries[off],k,v,off,m,n)
            all_rows.append(result)
            panel.json_dump(args.out/"paid.json",paid)
            with patch.object(hull.iv,"shifted_dot_bounds",
                 lambda raw,ref,width:signed_dot_bounds(hull.iv,raw,ref,width)), \
                 patch.object(hull.p.wire,"upper_weights",origin.region_weights):
                rec=verifier(hull,ordinary,audit,mpfr,result,state,qword[off],queries[off],k,v)
            audit_rows.append(rec)
            panel.json_dump(args.out/"verification.json",checked)
            print(label,off,result["paid_K_B"],result.get("native_rows_with_fine_codes"),
                  rec.get("score_origin_logit_gap"),max(rec["directed_realized_RMS_billionths"]),flush=True)
        comparison.append(compare_site(label,all_rows,baseline,audit_rows))
    panel.json_dump(args.out/"comparison.json",dict(results=comparison))


if __name__=="__main__":
    main()
