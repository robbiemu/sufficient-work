#!/usr/bin/env python3
"""A native-only epoch PCA support screen and lower bounds for exact-center records."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import decode, digest, quantiles


def stats(cap, live, marks, pivot, stops, n, leaf):
    # Reference group and exact lower marker imply the most favorable terminal
    # raw purchases possible for this granularity at the original levels.
    peak = live.reshape(len(live), -1, leaf).max(axis=2)
    assert (cap >= peak - 1e-10).all()
    w = np.exp(np.minimum(0., cap - pivot[:, None]))
    threshold = np.exp2(-np.asarray(stops) / 4.)
    mask = (np.repeat(w, leaf, axis=1) >= (threshold[:, None] * marks)).any(axis=0)
    return dict(rows=int(mask.sum()), raw_B=(int(mask.sum()) + n - len(marks))*256,
                logits=quantiles(cap-peak, axis=1))


def precision(lo, full):
    """Cauchy with the certified covariance contraction provided for free."""
    return np.sqrt((lo ** 2).sum(axis=2) * (full-1) / full)


def make_covcaps(live, points, marks, shift, stops, n):
    caps = {}
    for leaf in (8, 16):
        scores = live.reshape(4, -1, leaf)
        mean = scores.mean(axis=2)
        cap = mean + precision(scores - mean[:, :, None], leaf)
        caps[f'chronological_{leaf}'] = stats(cap, live, marks, shift, stops, n, leaf)
    # Within each existing 16-row leaf, stable medians on the exact local
    # leading K principal direction. The score covariance remains a grant.
    blocks = points.reshape(-1, 16, points.shape[-1])
    x = blocks - blocks.mean(axis=1, keepdims=True)
    _, axes = np.linalg.eigh(x @ x.transpose(0, 2, 1))
    order = np.argsort(axes[:, :, -1], axis=1, kind='stable')
    local = np.take_along_axis(live.reshape(4, -1, 16), order[None, :, :], axis=2).reshape(4,-1)
    umark = np.take_along_axis(marks.reshape(-1,16),order,axis=1).reshape(-1)
    y = local.reshape(4, -1, 8)
    c = y.mean(axis=2)
    cap = c + precision(y-c[:, :, None], 8)
    caps['pca_local_8'] = stats(cap, local, umark, shift, stops, n, 8)
    return caps


def epoch_fit(k, q, width, leaf):
    bands = {}
    for r in (32, 48, 64):
        bands[r] = dict(simple=[], whiten=[], covariance=[], exact_split=[], projected_error=[])
    for start in range(0, len(k), width):
        x = k[start:start+width]
        centered = x - x.mean(axis=0)
        val, u = np.linalg.eigh(centered.T @ centered / len(x))
        val, u = val[::-1], u[:, ::-1].copy()
        # SVD is used only in this diagnostic. In a real writer the arbitrary
        # approximate frame would have to be quantized and stored with its
        # induced residual re-enclosed against raw BF16 input words.
        a = centered @ u
        query = q @ u
        offset = q @ x.mean(axis=0)
        for r, output in bands.items():
            left = a[:, :r].reshape(-1, leaf, r)
            right = a[:, r:].reshape(-1, leaf, a.shape[1]-r)
            rmean = right.mean(axis=1)
            loc = right - rmean[:, None]
            proj = np.einsum('hd,bld->hbl', query[:, :r], left)
            center = (query[:, r:] @ rmean.T) + offset[:, None]
            shifted = proj + center[:, :, None]
            projected = shifted.max(axis=2)
            output['projected_error'].append(shifted.reshape(4,-1))
            resid = np.einsum('hd,bld->hbl', query[:, r:], loc)
            output['exact_split'].append(projected + resid.max(axis=2))
            output['covariance'].append(projected + precision(resid, leaf))
            output['simple'].append(projected + np.linalg.norm(query[:, r:], axis=1)[:, None] * np.linalg.norm(loc, axis=2).max(axis=1))
            scale = np.sqrt(np.maximum(val[r:], 1e-4))
            output['whiten'].append(projected + np.linalg.norm(query[:, r:] * scale, axis=1)[:, None] * np.linalg.norm(loc / scale, axis=2).max(axis=1))
    return {r: {name: np.concatenate(pieces, axis=1) for name, pieces in output.items()} for r, output in bands.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('repo', 'raw', 'out'):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    pilot = a.repo / 'artifacts/kv-cache-reuse/rolling-pilots'
    ledger = json.loads((pilot / 'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry = next(x for x in ledger['cases'] if x['case'] == 'smollm3-pg19-65536')
    sys.path.insert(0, str(pilot / 'progressive-prefix'))
    import progressive_rows as p

    path = a.raw / 'pg19-65536/layer_17.npz'
    assert digest(path) == entry['archive_sha256']
    with np.load(path, allow_pickle=False) as z:
        k = decode(z['k'][:, 0])
        q = decode(z['q'][:, :4])
        positions = z['query_positions']
    result = dict(archive_sha256=entry['archive_sha256'], numpy=np.__version__, cases=[])
    for case in entry['rows']:
        off,m = case['offset'],case['pool']
        n = int(positions[off])+1
        query = q[off] / math.sqrt(k.shape[1])
        seed = p.ref.seed_for(('smollm3', 'pg19', entry['nominal'], 17, 0, n-1), 0)
        marks = p.ref.ClockForest(p.ref.dyadic_roots(m), seed).complete(m)
        assert p.prior.sha(marks.astype('<f8').tobytes()) == case['shared_mark_sha256']
        scores = query @ k[:n].T
        shift = scores.max(axis=1)
        live = scores[:, :m]
        results = dict(offset=off, caps={}, covariances=make_covcaps(live, k[:m], marks, shift, case['stops'], n))
        print(off, 'covariances', {n:x['raw_B'] for n,x in results['covariances'].items()}, flush=True)
        for width in (1024, len(live.T)):
            for leaf in (8, 16):
                caps = epoch_fit(k[:m], query, width, leaf)
                out = results['caps'][f'epoch{width}_leaf{leaf}'] = {}
                for r, components in caps.items():
                    choice = out[r] = {}
                    for name, cap in components.items():
                        if name == 'projected_error':
                            choice[name] = np.sqrt(((live-cap)**2).mean(axis=1)).tolist()
                        else:
                            choice[name] = stats(cap, live, marks, shift, case['stops'], n, leaf)
                    print(off,width,leaf,r,[(n,c['raw_B']) for n,c in choice.items() if n!='projected_error'],flush=True)
        result['cases'].append(results)
    with a.out.open('x') as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
