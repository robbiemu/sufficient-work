"""Rebuild the SmolLM3 64K selected signed-key stream and the transferred cold-band row counts."""
import argparse
from hashlib import sha256
import gzip
import json
from math import sqrt
from pathlib import Path

from audit_native import digest, setup
import numpy as np


def gz(path):
    with gzip.open(path) as f:
        return json.load(f)


def cold_bands(anchor,q,keys,m,threshold,u):
    start = anchor@keys[:m].T/sqrt(128)
    now = q@keys.T/sqrt(128)
    pivot = now.max(axis=1)
    props = np.empty((len(q),m))
    for h in range(len(q)):
        labels = np.floor(start[h]/.5)
        delta = q[h]-anchor[h]
        for label in np.unique(labels):
            ids = np.flatnonzero(labels==label)
            k=keys[ids]
            lo,hi=k.min(axis=0),k.max(axis=0)
            live = np.sum(q[h]*np.where(q[h]>=0,hi,lo))/sqrt(128)
            drift = start[h,ids].max()+np.sum(delta*np.where(delta>=0,hi,lo))/sqrt(128)
            upper=min(live,drift)
            assert upper+1e-10 >= now[h,ids].max()
            cutoff = min(1.,float(np.exp(min(0.,upper-pivot[h])))/threshold[h])
            props[h,ids] = 1. if cutoff>=.5 else cutoff
    union=props.max(axis=0)
    return int((u<=union).sum()),int((union==1).sum()),float(union.sum())


def run(repo,work,raw,idx,independent_sample):
    setup(repo,work)
    from audit_paid_signed import Paid
    from live_clock import ClockForest
    from replay_stop import GRID
    from replay_signed_prefix import SignedPlan,SignedCache
    from replay_split_prefix import exact_widths
    from rolling_replay import decode
    name = 'smollm3-pg19-65536.json.gz'
    paid, margin, band = [gz(idx/c/name) for c in ('paid_signed','margin','bands')]
    ledger=idx/'rows/smollm3/pg19-65536/layer_17.json.gz'
    row=gz(ledger)['rows'][-1]
    second=json.loads(independent_sample.read_bytes())
    assert second['source_receipt_sha256']==digest(ledger)==paid['source_receipt_sha256']
    assert digest(raw)==row['input_sha256']==paid['input_sha256']==band['input_sha256']
    id=second['identity']; n,m=second['visible'],second['pool']
    assert id==['smollm3','pg19',65536,17,0,65471] and n==65472 and m==65408
    with np.load(raw) as f:
        pos=f['query_positions']
        assert len(pos)==384 and pos[-1]==65471 and (int(pos[-2])+1-64)//128 < (n-64)//128
        k=f['k'][:n,0]; q0,q=decode(f['q'][[0,-1],:4])
    stages=(0,1,2,3,7)
    thresholds=second['replicas'][0]['entry']['levels']
    assert thresholds==[32,36,32,43]
    tail=n-m
    p=SignedPlan.encode(k[:m])
    w=exact_widths(((k[:m]>>7)&255).astype('u1'),stages,'row')
    cache=SignedCache.encode(k[:m],w,p,stages,'row')
    ix=np.frombuffer(cache.metadata,dtype='<u8',count=m//128+1,offset=16)
    starts=(ix[:-1]>>16).astype('i8')
    headers=(ix[:-1]&65535).astype('i8')
    assert np.all(headers<65535) and np.all(starts%128==0)
    fixed=len(cache.metadata)+128*int(headers.sum())+256*tail
    full=len(cache.metadata)+len(cache.stream)+256*tail
    assert fixed==paid['constant_directory_prefix_raw_tail_B'] and full==paid['actual_full_packed_B']
    class LogRowRequests(Paid):
        def __init__(self):
            self.addresses = {s:set() for s in stages[1:]}
            super().__init__(cache,stages,q,decode(k[m:]))

        def open(self,ids,stage,next_stage):
            # Offset of the physical page, its sign/exponent header, previous bitplanes,
            # and the row within this packed band. Different stages have disjoint records.
            page,which=np.divmod(ids,128)
            offsets=starts[page]+128*headers[page]+int(stage)*(128*128//8)+which*(int(next_stage)-int(stage))*16
            self.addresses[next_stage].update(map(int,offsets//128))
            return super().open(ids,stage,next_stage)
    run=LogRowRequests()
    pivot=run.pivot()
    pivot_bytes=fixed+128*sum(len(a) for a in run.addresses.values())
    roots=[]; start=0
    for s in reversed(range(m.bit_length())):
        if m & (1<<s):roots.append((start,1<<s));start+=1<<s
    seed=[0x4B3307,*np.frombuffer(sha256(json.dumps([*id,0],separators=(',',':')).encode()).digest()[:16],dtype='<u4').tolist()]
    u=ClockForest(roots,seed).complete(m)
    events,heavy=run.entry_and_heavy(u,np.asarray(thresholds),pivot)
    mask=(events<len(GRID)).any(axis=0)
    direct=second['replicas'][0]['entry']['distinct_hits']
    assert int(mask.sum())==direct==317 and sha256(mask.tobytes()).hexdigest()==row['replicas'][0]['stops']['entry']['union_sha256']
    check=row['tree']['box_paid_pivot']['addressed_clock']
    assert sha256(events.astype('<u2').tobytes()).hexdigest()==check['first_entry_sha256']
    assert sha256(heavy.tobytes()).hexdigest()==check['exact_heavy_sha256']
    assert np.array_equal(run.prefix[run.level==7],k[:m][run.level==7])
    counts={str(s):len(v) for s,v in run.addresses.items()}
    all_addresses=set().union(*run.addresses.values())
    assert len(all_addresses)==sum(counts.values())
    observed=fixed+len(all_addresses)*128
    assert counts==paid['line_count_by_stage'] and observed==run.bytes==paid['paid_signed_K_B']
    assert pivot_bytes==paid['after_pivot_signed_K_B']
    reached=second['primary_tree_with_pivot_granted']['box']['reached_headers']
    assert reached==row['tree']['box_paid_pivot']['unique_headers']
    directory_B=512*reached
    extra=(observed-1-directory_B)//256-tail-direct
    assert extra==margin['cases']['paid/actual_chronological_headers']['extra_candidate_rows_available']
    ks=decode(k)
    scores=q@ks.T/sqrt(128)
    weights=np.exp(scores-scores.max(axis=1,keepdims=True))[:,:m]
    prob=np.minimum(1.,weights/GRID[thresholds,None]).max(axis=0)
    crossings=np.sort(np.log(u)-np.log(prob))
    limit=crossings[extra+direct]
    assert abs(limit-margin['cases']['paid/actual_chronological_headers']['first_unaffordable_additive_logit'])<1e-10
    realized,certain,mean=cold_bands(q0,q,ks,m,GRID[thresholds],u)
    assert (realized,certain)==(band['arms']['cold_box']['realized_raw_rows'],band['arms']['cold_box']['heavy_bucket_rows'])
    assert abs(mean-band['arms']['cold_box']['expected_raw_rows'])<1e-6
    return dict(identity=id,phase='third seal',pool=m,raw_suffix_rows=tail,threshold_levels=thresholds,
                true_hit_union_rows=direct,hit_union_sha256=sha256(mask.tobytes()).hexdigest(),
                distinct_physical_signed_lines_by_next_mantissa_stage=counts,
                paid_signed_fixed_B=fixed,signed_directory_B=len(cache.metadata),signed_exponent_sign_prefix_B=128*int(headers.sum()),
                signed_tail_B=256*tail,signed_all_mantissa_B=full-fixed,signed_paid_mantissa_B=observed-fixed,
                after_pivot_B=pivot_bytes,paid_signed_B=observed,complete_signed_B=full,
                chronological_candidates=second['primary_tree_with_pivot_granted']['box']['proposed_rows'],
                chronological_headers=reached,chronological_header_B=directory_B,extra_raw_rows_for_strict_win=extra,
                next_row_tie_B=directory_B+256*(tail+direct+extra+1),first_unaffordable_additive_logit=float(limit),
                cold_band_box_realized_rows=realized,cold_band_box_all_marks_rows=certain,
                cold_band_box_fixed_redraw_expected_rows=mean,raw_sha256=digest(raw),source_ledger_sha256=digest(ledger))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('repo','work','raw','index','sample','output'):ap.add_argument(k,type=Path)
    a=ap.parse_args(); dest=a.output.resolve()
    vals=[getattr(a,k).resolve() for k in ('repo','work','raw','index','sample')]
    dest.write_text(json.dumps(run(*vals),sort_keys=True,indent=2,allow_nan=False)+'\n')
