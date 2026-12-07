#!/usr/bin/env python3
"""Direct Decimal audits of logged temporal enclosures and causal boundary fixtures."""

import argparse
import json
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

import kv_cert_intervals as cert
from replay_leaf_width import read_operands, digest
from replay_kv_decoder_headroom import expand_bf16

from temporal_bound import (
    geometry,
    intersect,
    mass_snapshot,
    positive_scale,
    residual,
    residual_interval,
    transport,
    Snapshot,
)
from replay_temporal import boundary_cases, summarize_scores, partition

HERE = Path(__file__).resolve().parent


def d(x):
    return Decimal.from_float(float(x))


def direct_scores(q, keys):
    scale = Decimal(q.shape[1]).sqrt()
    heads = [[d(x) for x in row] for row in q]
    operands = [[d(x) for x in row] for row in keys]
    return [
        [sum(x*y for x, y in zip(h, k)) / scale for k in operands]
        for h in heads
    ]


def direct_normalizers(score):
    maximum = [max(s) for s in score]
    mean = [m + (sum((x-m).exp() for x in s) / len(s)).ln()
            for m, s in zip(maximum, score)]
    return maximum, mean


def validate_case(q, old, keys, alpha):
    with localcontext() as ctx:
        ctx.prec = 160
        p = direct_scores(old, keys)
        s = direct_scores(q, keys)
        old_max, old_norm = direct_normalizers(p)
        max_, lm = direct_normalizers(s)
        l, h = cert.scores(old, keys)
        p0 = h.max(axis=-1)
        wlo, whi = cert.exp_bounds(cert.down(l - p0[:, None]), cert.up(h - p0[:, None]))
        snapshot = mass_snapshot(l[:, None, :], h[:, None, :], wlo[:, None, :],
                                 whi[:, None, :], p0)
        delq = residual(q, old, alpha)
        direct_delta = [[x - d(a)*y for x, y in zip(sr, pr)] for a, sr, pr in zip(alpha, s, p)]
        for i in range(len(q)):
            for j in range(q.shape[1]):
                assert d(delq[0][i,j]) + d(delq[1][i,j]) == d(q[i,j]) - d(alpha[i])*d(old[i,j])
            assert d(snapshot.maximum[i,0]) >= old_max[i]
            assert d(snapshot.mean_lo[i,0]) <= old_norm[i] <= d(snapshot.mean_hi[i,0])
        region = geometry(keys[None,:,:], block_dim=min(q.shape[1], 32))
        separate = []
        for blocks in (False, True):
            rem = residual_interval(*delq, region, blocks=blocks)
            moved = transport(snapshot, rem, alpha)
            for i in range(len(q)):
                assert d(rem[0][i,0]) <= min(direct_delta[i])
                assert d(rem[1][i,0]) >= max(direct_delta[i])
                assert d(moved.maximum[i,0]) >= max_[i]
                assert d(moved.mean_lo[i,0]) <= lm[i] <= d(moved.mean_hi[i,0])
            separate.append(float(max(moved.mean_hi[:,0] - np.asarray(lm,dtype=float))))
        return dict(heads=len(q),width=len(keys),alphas=alpha.tolist(),
                    ball_and_block_max_mass_upper_slack=separate,
                    nonzero_error_components=int(np.count_nonzero(delq[1])))


def captured_cases(captures, manifest):
    p = json.loads(manifest.read_bytes())["prompts"]
    jobs = [(p[0], 0, 0, 18, 17, 128), (p[0], 27, 1, 36, 20, 1024),
            (p[4], 0, 1, 18, 2, 128), (p[5], 27, 0, 36, 28, 1024)]
    for prompt, layer, group, now, then, width in jobs:
        fn = f"layer_{layer:02d}.npz"
        q, k, _ = read_operands(captures, prompt, fn, prompt["layer_file_sha256"][fn])
        qp, ap = (expand_bf16(q[j, group*6:(group+1)*6]) for j in (now, then))
        n0, n1 = [prompt["query_positions"][j]+1 for j in (then, now)]
        m0, m1 = [(n-64)//128*128 for n in (n0,n1)]
        start = m0 - m0 % width - width
        assert 0 <= start and start + width <= m0 and m0 <= m1
        k0 = expand_bf16(k[start:start + width,group,:])
        yield dict(prompt=prompt["id"],layer=layer,group=group,then=then,now=now,start=start,
                   old_pool=m0,new_pool=m1,**validate_case(qp, ap, k0, positive_scale(qp,ap)))


def synthetic():
    keys = np.array([[-2., 1.], [0., 4.], [3., -1.], [5., 2.]])
    q = np.tile([1., .75], (4,1))
    old = np.tile([2.**-80, 3.], (4,1))
    synthetic = validate_case(q,old,keys,np.array([0.,.75,1.,1.75]))
    k1, k2 = -1., 1.
    a, b = 1., -1.
    stale_mix_max, current_max = max(a*k1,b*k2), max(a*k1,a*k2)
    assert stale_mix_max == -1. and current_max == 1.
    return dict(
        widened_new_region=boundary_cases(),
        artificial_F64_subtraction_roundoff=synthetic,
        inconsistent_version_counterexample=dict(keys=[k1,k2], old_versions=[a,b],
            mixed_score_max=stale_mix_max,current_score_max=current_max),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for var in ("captures","manifest","output"):
        ap.add_argument(var,type=Path)
    a = ap.parse_args()
    out = dict(sha256=dict(source=digest(Path(__file__)),manifest=digest(a.manifest),
                           bounds=digest(HERE/"temporal_bound.py"),replay=digest(HERE/"replay_temporal.py")),
               precision_significant_digits=160,boundaries=synthetic(),
               checked_capture_regions=list(captured_cases(a.captures,a.manifest)))
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
