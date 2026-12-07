#!/usr/bin/env python3
"""Audit the frozen first-entry and ordinary masks against pinned dense operands."""
import argparse
from collections import Counter
import gzip
import json
import math
import os
from pathlib import Path
import sys


PACKET = Path(__file__).resolve().parent
REPO = PACKET.parents[1]
BRIDGE = PACKET.parent / "kv-bridge"
GROUPS = (0, 1)
EXPECTED_CALL_COUNT = 256


def read_json(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        return json.load(stream)


def layer_index(name):
    return int(Path(name).stem.rsplit("_", 1)[1])


def manifest_identities(panel):
    identities = set()
    for prompt in panel["prompts"]:
        for name in prompt["layer_file_sha256"]:
            layer = layer_index(name)
            for offset in panel["primary_offsets"]:
                position = prompt["query_positions"][offset]
                for group in GROUPS:
                    ident = (prompt["id"], layer, group, position)
                    if ident in identities:
                        raise SystemExit(f"Manifest repeats call identity {ident}.")
                    identities.add(ident)
    if len(identities) != EXPECTED_CALL_COUNT:
        raise SystemExit(f"Manifest covers {len(identities)} calls. Expected {EXPECTED_CALL_COUNT}.")
    return identities


def read_receipt(path, expected):
    rows = read_json(path)["rows"]
    indexed = {(r["prompt"], r["layer"], r["group"], r["position"]): r for r in rows}
    if len(indexed) != len(rows):
        raise SystemExit(f"Duplicate call identities in receipt {path}.")
    missing = expected - indexed.keys()
    unexpected = indexed.keys() - expected
    if missing or unexpected:
        raise SystemExit(f"Receipt {path} has {len(missing)} missing and "
                         f"{len(unexpected)} unexpected calls relative to the manifest.")
    return indexed


def input_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--captures", required=True, type=Path,
                        help="pinned seventh BF16 capture directory from the capture recipe")
    parser.add_argument("--reader-root", type=Path, default=REPO,
                        help="checkout or archive of the packed-reader dependencies")
    parser.add_argument("--manifest", type=Path,
                        default=REPO / "artifacts/rekv-engineering/panel/pins/manifest.json",
                        help="seventh capture manifest (default: committed manifest)")
    parser.add_argument("--masks", type=Path, default=PACKET / "paired.json.gz",
                        help="paid mask receipt (default: committed paired.json.gz)")
    parser.add_argument("--retained", type=Path, default=PACKET / "retained-rms.json.gz",
                        help="initial RMS receipt (default: committed retained-rms.json.gz)")
    parser.add_argument("--stops", type=Path, default=BRIDGE / "stops_first_entry.json.gz",
                        help="frozen first-entry stops (default: committed stops_first_entry.json.gz)")
    parser.add_argument("--reference", type=Path, default=BRIDGE / "progressive_first_entry.json.gz",
                        help="first-entry accounting baseline (default: committed progressive_first_entry.json.gz)")
    parser.add_argument("--refined", type=Path, default=PACKET / "refined-rms.json.gz",
                        help="RMS continuation receipt (default: committed refined-rms.json.gz)")
    args = parser.parse_args()
    if not args.captures.is_dir():
        parser.error(f"--captures directory is missing at {args.captures}. "
                     "Supply the pinned seventh BF16 capture from the capture recipe.")
    for name in ("manifest", "masks", "retained", "stops", "reference", "refined"):
        path = getattr(args, name)
        if not path.is_file():
            parser.error(f"--{name} file is missing at {path}")

    panel = read_json(args.manifest)
    expected = manifest_identities(panel)
    receipts = tuple(
        read_receipt(path, expected)
        for path in (args.masks, args.retained, args.stops, args.reference, args.refined)
    )
    for prompt in panel["prompts"]:
        for name in prompt["layer_file_sha256"]:
            path = args.captures / prompt["id"] / name
            if not path.is_file():
                parser.error(f"Missing BF16 operand file from --manifest in --captures at {path}")

    reader_root = args.reader_root.resolve()
    for name in ("scripts/replay_kv_progressive_key_mass.py",
                 "artifacts/kv_decoder_exact_exponents_16k.json",
                 "artifacts/kv-summary-sprint/replay_li_levels.py"):
        if not (reader_root / name).is_file():
            parser.error(f"--reader-root is missing {reader_root / name}")
    args.reader_root = reader_root
    return args, panel, expected, receipts


args, panel, expected_calls, receipts = input_args()
sys.path[:0] = list(map(str, (
    args.reader_root / "scripts", args.reader_root / "artifacts/kv-summary-sprint",
    BRIDGE, PACKET.parent / "kv-lazy-tree",
)))
import numpy as np
import kv_cert_intervals as c
from replay_join import li, read_operands

# The original packed reader loads its exponent book relative to the working directory.
working_dir = Path.cwd()
try:
    os.chdir(args.reader_root)
    import replay_kv_progressive_key_mass as wire
finally:
    os.chdir(working_dir)

captures = args.captures
paired, rmsrows, stoprows, old, refined = receipts
counts = Counter()
completed_calls = set()
min_cut_margin = math.inf
min_dense_slack = math.inf
min_analytic_slack = math.inf
max_reported_error_difference = 0.
min_gate_distance = math.inf
max_analytic_margin = 0.

def unpack(arm, pairs):
    chunk = np.frombuffer(bytes.fromhex(arm["opened_hex"]), dtype=np.uint8)
    mask = np.unpackbits(chunk, bitorder="little")
    assert len(mask) == pairs
    return mask.astype(bool)

def packed_data(src):
    cache = wire.Cache()
    cache.append(src)
    reader = wire.Reader(cache)
    lobits, hibits, raw = [], [], []
    for i, original in enumerate(src.reshape(-1,128,128)):
        peek, widths = reader.peek(i)
        restored = reader.reveal(i, peek, widths, wire.REGIONS)
        assert np.array_equal(restored, original)
        lower = wire.decode(peek)
        upper = lower if widths is None else wire.decode(peek|((1<<widths)-1).astype(np.uint16))
        floor, ceiling = np.minimum(lower,upper), np.maximum(lower,upper)
        assert np.all(floor<=wire.decode(original)) and np.all(wire.decode(original)<=ceiling)
        lobits.append(floor)
        hibits.append(ceiling)
        raw.append(widths is None)
    assert reader.exact_bytes==reader.fixed+reader.raw+reader.prefix+reader.suffix
    counts["verified_packed_pages"]+=len(raw)
    counts["raw_pages"]+=sum(raw)
    return reader, np.concatenate(lobits),np.concatenate(hibits),np.repeat(raw,64)

def exact_ratio_lower(u_lo,d_hi):
    return c.down(u_lo/c.up(d_hi+u_lo))

def exact_ratio_upper(u_hi,d_lo):
    return c.up(u_hi/c.down(d_lo+u_hi))

for pi,p in enumerate(panel["prompts"]):
    for name,digest in p["layer_file_sha256"].items():
        layer=layer_index(name)
        qq,kk,vv=read_operands(captures,p,name,digest)
        for group in GROUPS:
            cache, last_m = None, 0
            dense_k, dense_v = wire.decode(kk[:,group]), wire.decode(vv[:,group])
            norm2=np.einsum("ij,ij->i",dense_v,dense_v)
            for off in panel["primary_offsets"]:
                pos=p["query_positions"][off]
                ident=p["id"],layer,group,pos
                row, rr, stage = paired[ident], rmsrows[ident], stoprows[ident]["methods"]["first_entry"]
                n,m=pos+1,row["pool"]
                assert n==row["n"] and m==(n-64)//128*128 and not stage["fallback"]
                if m!=last_m:
                    cache=packed_data(kk[:m,group])
                    last_m=m
                reader, lows, highs, raw=cache
                assert (reader.fixed,reader.prefix,reader.raw,reader.exact_bytes+(n-m)*256)==(
                    row["directory_bytes"],row["prefix_bytes"],row["raw_page_bytes"],row["packed_bytes"])
                q=wire.decode(qq[off,group*6:group*6+6])
                slo,shi=c.scores(q,dense_k[:n])
                corners=c.box_scores(q,lows,highs)
                low,high=corners[0][0],corners[1][1]
                shift=np.maximum(high.max(1),shi[:,m:].max(1))[:,None]
                assert np.array_equal(shift[:,0],row["mass_shift"])
                prelo,prehi=c.exp_bounds(c.down(low-shift),c.up(high-shift))
                prehi=np.minimum(1.,prehi)
                pair_hi=c.up(prehi[:,0::2]+prehi[:,1::2])
                exact_lo,exact_hi=c.exp_bounds(c.down(slo-shift),c.up(shi-shift))
                scale=(np.sqrt(prelo)*np.sqrt(prehi)).sum(1)+exact_lo[:,m:].sum(1)
                order=np.argsort(-np.max(pair_hi/scale[:,None],axis=0),kind="stable")
                # Reconstruct sampling from upper and lower first-entry levels independently.
                u=1.-np.random.default_rng(np.random.SeedSequence([7,pi,layer,group,pos])).random(m)
                tau=li.GRID
                end=np.array(stage["levels"])[:,None]
                pivotlo=slo.max(1)[:,None]
                pivothi=shi.max(1)[:,None]
                sample_lo,sample_hi=c.exp_bounds(c.down(low-pivothi),c.up(high-pivotlo))
                sample_hi=np.minimum(1.,sample_hi)
                def entry(a,b):
                    early=np.searchsorted(-tau,-c.up(b/u),side="left")
                    late=np.searchsorted(-tau,-c.down(a/u),side="left")
                    return np.where(early<=end,early,len(tau)),np.where(late<=end,late,len(tau))
                early,late=entry(sample_lo,sample_hi)
                possible_heavy=sample_hi>=tau[end]
                needed=((early!=late)|possible_heavy|(high>=pivotlo)).any(0)
                sample=needed.reshape(-1,2).any(1)|raw
                assert np.array_equal(sample,unpack(row["sample"],m//2))
                assert row["sample"]["paid_key_bytes"]==old[ident]["methods"]["first_entry_light_only"]["paid_key_bytes"]
                # Real-input exact-score interval also forces the same finite-grid events.
                rwlo,rwhi=c.exp_bounds(c.down(slo[:,:m]-pivothi),c.up(shi[:,:m]-pivotlo))
                real_early,real_late=entry(rwlo,np.minimum(1.,rwhi))
                assert np.array_equal(real_early,real_late)
                assert np.array_equal(rwlo>=tau[end],np.minimum(1.,rwhi)>=tau[end])
                unpaid=np.repeat(~sample,2)
                assert np.array_equal(real_early[:,unpaid],early[:,unpaid])
                assert np.array_equal(early[:,unpaid],late[:,unpaid])
                assert not possible_heavy[:,unpaid].any()
                sample_rows=(real_early<len(tau)).any(0)
                assert int(sample_rows.sum())==stage["sampled_rows"]
                nominal=q@dense_k[:n].T/np.sqrt(128.)
                weights=np.exp(nominal-nominal.max(1)[:,None])
                normalized=weights/weights.sum(1)[:,None]
                truth=normalized@dense_v[:n]
                rms_true=np.sqrt(normalized@norm2[:n])
                def check_arm(a,mask,cert_threshold=None):
                    poolkeep=np.repeat(mask,2)
                    dlo=c.positive_sum_bounds(np.c_[exact_lo[:,m:],exact_lo[:,:m][:,poolkeep]])[0]
                    upper=c.positive_sum_bounds(pair_hi[:,~mask])[1]
                    cap=exact_ratio_upper(upper,dlo) if (~mask).any() else np.zeros(6)
                    assert np.array_equal(dlo,a["D"]) and np.array_equal(upper,a["U"]) and np.array_equal(cap,a["cap"])
                    assert np.all(cap<=c.down(cert_threshold)) if cert_threshold else True
                    dense_upper=c.positive_sum_bounds(exact_hi[:,:m][:,~poolkeep])[1]
                    true_upper=exact_ratio_upper(dense_upper,dlo) if (~mask).any() else np.zeros(6)
                    assert np.all(true_upper<=cap)
                    global min_dense_slack
                    min_dense_slack=min(min_dense_slack,float((cap-true_upper).min()))
                    want=np.sum(normalized[:,:m][:,~poolkeep],axis=1)
                    assert np.allclose(want,a["true_missed"],atol=2e-14,rtol=2e-13)
                    nlines=int((mask & ~raw).sum())
                    assert nlines==a["lines"] and a["paid_key_bytes"]==row["packed_bytes"]-128*int((~mask).sum())
                    assert a["retained_value_bytes"]==256*(n-2*int((~mask).sum()))
                    assert a["sampled_value_rows_outside_retained"]==int((sample_rows & ~poolkeep).sum())
                    counts["verified_masks"]+=1
                    return np.r_[poolkeep,np.ones(n-m,dtype=bool)]
                check_arm(row["sample"],sample)
                for denom in (40,20):
                    arms=row["arms"][str(denom)]
                    masks={key:unpack(arms[key],m//2) for key in ("pure","joint","independent_union")}
                    assert np.array_equal(masks["independent_union"],masks["pure"]|sample)
                    assert np.all(masks["joint"]<=masks["independent_union"])
                    assert int((masks["pure"]&sample&~raw).sum())==arms["shared_lines"]
                    assert int((masks["independent_union"]&~masks["joint"]).sum())==arms["saved_vs_independent_union"]
                    check_arm(arms["independent_union"],masks["independent_union"],1/denom)
                    for method,seed in (("pure",raw),("joint",sample)):
                        a,mask=arms[method],masks[method]
                        keep=check_arm(a,mask,1/denom)
                        sequence=order[~seed[order]]
                        l=int((mask&~seed).sum())
                        assert l>0
                        assert np.all(mask[seed]) and mask[sequence[:l]].all() and not mask[sequence[l:]].any()
                        previous=mask.copy()
                        previous[sequence[l-1]]=False
                        # If even the non-rounded optimal test using the given bounds fails here,
                        # every shorter prefix fails since each added line only decreases U/(D+U).
                        u_floor=c.positive_sum_bounds(pair_hi[:,~previous])[0]
                        d_ceiling=c.positive_sum_bounds(np.c_[exact_lo[:,m:],exact_lo[:,:m][:,np.repeat(previous,2)]])[1]
                        fail_margin=float(exact_ratio_lower(u_floor,d_ceiling).max()-1/denom)
                        assert fail_margin>0
                        min_cut_margin=min(min_cut_margin,fail_margin)
                        counts["proved_earliest_ordered_cut"]+=1
                        if denom!=40:
                            continue
                        v=dense_v[:n][keep]
                        conditional=weights[:,keep]/weights[:,keep].sum(1)[:,None]
                        center=conditional@v
                        conditional_scale=np.sqrt(conditional@norm2[:n][keep])
                        vr=rr["arms"][method]
                        eta=np.asarray(a["cap"])
                        assert np.array_equal(eta,vr["eta"])
                        vmax=math.sqrt(float(norm2[:n].max()))
                        analytic=eta*(vmax+np.linalg.norm(center,axis=1))/(np.sqrt(1.-eta)*conditional_scale)
                        press=np.asarray(vr["pressure"])
                        assert np.all(analytic<=press)
                        min_analytic_slack=min(min_analytic_slack,float((press-analytic).min()))
                        obs=np.linalg.norm(center-truth,axis=1)/rms_true
                        assert np.all(obs<=press)
                        max_reported_error_difference=max(max_reported_error_difference,float(abs(obs-vr["observed_error"]).max()))
                        assert vr["passes"]==bool((press<=c.down(.05)).all())
                        if vr["passes"]:
                            expected_k=a["paid_key_bytes"]
                            expected_v_rows=int(keep.sum())
                            if method=="joint":
                                expected_v_rows+=int((sample_rows & ~keep[:m]).sum())
                        else:
                            expected_k=row["packed_bytes"]
                            expected_v_rows=n
                            assert np.max(vr["dense_fallback_pressure"])<=c.down(.05)
                        assert (expected_k,expected_k+256*expected_v_rows+128)==(vr["priced_key_bytes"],vr["priced_key_value_bytes"])
                        counts["verified_rms_arms"]+=1
                # Starting from the audited frozen joint seed, select additional lines by
                # binary search for the earliest directly certified prefix. This uses no
                # production batching formula, paid-line count or continuation decisions.
                final = refined[ident]
                starting = unpack(row["arms"]["40"]["joint"],m//2)
                start_lines = int((starting & ~raw).sum())
                def eta_for(mask):
                    h = c.positive_sum_bounds(pair_hi[:,~mask])[1]
                    d = c.positive_sum_bounds(np.c_[exact_lo[:,m:],exact_lo[:,:m][:,np.repeat(mask,2)]])[0]
                    return exact_ratio_upper(h,d) if (~mask).any() else np.zeros(6)
                def independently_value(mask, eta):
                    keep = np.r_[np.repeat(mask,2),np.ones(n-m,dtype=bool)]
                    conditional = weights[:,keep] / weights[:,keep].sum(1)[:,None]
                    center = conditional @ dense_v[:n][keep]
                    rms_keep = np.sqrt(conditional @ norm2[:n][keep])
                    analytic = eta*(math.sqrt(float(norm2[:n].max()))+np.linalg.norm(center,axis=1))/(np.sqrt(1.-eta)*rms_keep)
                    err = np.linalg.norm(center-truth,axis=1)/rms_true
                    return float(analytic.max()),analytic,err
                def direct_cut(seed, threshold):
                    ordered = order[~seed[order]]
                    def mask_at(k):
                        picked=seed.copy()
                        picked[ordered[:k]]=True
                        return picked
                    low_count,high_count=0,len(ordered)
                    while low_count<high_count:
                        mid=(low_count+high_count)//2
                        if np.all(eta_for(mask_at(mid))<=c.down(threshold)):
                            high_count=mid
                        else:
                            low_count=mid+1
                    finalmask=mask_at(low_count)
                    if low_count:
                        prev=mask_at(low_count-1)
                        u_floor=c.positive_sum_bounds(pair_hi[:,~prev])[0]
                        d_ceiling=c.positive_sum_bounds(np.c_[exact_lo[:,m:],exact_lo[:,:m][:,np.repeat(prev,2)]])[1]
                        assert exact_ratio_lower(u_floor,d_ceiling).max()>threshold
                    return finalmask,eta_for(finalmask)
                eta=eta_for(starting)
                mask=starting
                pressmax,analytic,err=independently_value(mask,eta)
                assert abs(final["initial_pressure"]-pressmax)<1.e-6
                min_gate_distance=min(min_gate_distance,abs(pressmax-.05))
                used=40
                for step in (100,200):
                    if pressmax<=.05:
                        break
                    used=step
                    mask,eta=direct_cut(mask,1/step)
                    pressmax,analytic,err=independently_value(mask,eta)
                    min_gate_distance=min(min_gate_distance,abs(pressmax-.05))
                    counts["refined_cuts"]+=1
                assert used==final["reached_one_in"] and not final["exact_fallback"] and pressmax<=.05
                assert np.array_equal(eta,final["ordinary_cap"])
                nretained=n-2*int((~mask).sum())
                extra=int((sample_rows&np.repeat(~mask,2)).sum())
                kbytes=row["packed_bytes"]-128*int((~mask).sum())
                assert nretained==final["retained_value_rows"] and extra==final["extra_sampled_value_rows"]
                assert kbytes==final["paid_key_bytes"] and kbytes+256*(nretained+extra)+128==final["joint_key_value_bytes"]
                assert final["extra_lines_for_rms"]==int((mask&~raw).sum())-start_lines
                pressure=np.asarray(final["pressure"])
                assert np.all(pressure>=analytic) and np.all(pressure<=c.down(.05))
                assert np.all(pressure>=err) and np.allclose(err,final["true_error"],atol=1e-12,rtol=1e-12)
                max_analytic_margin=max(max_analytic_margin,float((pressure-analytic).max()))
                completed_calls.add(ident)
                counts["calls"]+=1
    print(p["id"],flush=True)
if completed_calls != expected_calls or counts["calls"] != EXPECTED_CALL_COUNT:
    raise SystemExit(f"Completed {counts['calls']} audits for {len(completed_calls)} distinct calls. "
                     f"Expected exactly the {EXPECTED_CALL_COUNT} calls in the manifest.")
print(json.dumps(dict(counts=counts,min_cut_margin=min_cut_margin,min_dense_cap_slack=min_dense_slack,
                      min_reported_minus_analytic_pressure=min_analytic_slack,
                      max_reported_vs_nominal_error_difference=max_reported_error_difference,
                      min_analytic_gate_distance=min_gate_distance,max_refined_pressure_minus_analytic=max_analytic_margin),indent=2))
