#!/usr/bin/env python3
"""Rank and favorable joint-support diagnostics on pinned development captures."""

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


LEAF = 16
K_ROW = 256
LINE = 128
RANKS = (4, 8, 16, 24, 31, 48, 64, 96)
CALIBRATION = ('pg19-16384', 'pg19-32768', 'ruler-16384', 'ruler-32768')


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def decode(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def quantiles(x, axis=None):
    return np.quantile(x, [0.5, 0.95, 0.99, 1.0], axis=axis).T.tolist()


def symmetric_root(cov, ridge):
    if ridge == 'euclidean':
        return np.eye(cov.shape[0]), np.eye(cov.shape[0])
    values, basis = np.linalg.eigh(cov)
    values += ridge * values.mean()
    assert values.min() > 0
    return (basis * np.sqrt(values)) @ basis.T, (basis / np.sqrt(values)) @ basis.T


def leaf_max(x):
    return x.reshape(x.shape[0], -1, LEAF).max(axis=2)


def covariance(x):
    """Exact contraction granted. Centered Cauchy enclosure for a finite support."""
    b = x.reshape(x.shape[0], -1, LEAF)
    mean = b.mean(axis=2)
    return mean + np.sqrt(((b - mean[:, :, None]) ** 2).sum(axis=2) * (LEAF - 1) / LEAF)


def proposed(cap, marks, pivot, levels, n):
    assert cap.shape[1] * LEAF == len(marks)
    # Deliberately grant original row marks and an exact known pivot, and charge
    # only the direct BF16 suffix and row reads. This nominal screen never serves.
    exp = np.exp(np.minimum(0., cap - pivot[:, None]))
    threshold = np.exp2(-np.asarray(levels) / 4.)
    raw = (np.repeat(exp, LEAF, axis=1) >= (threshold[:, None] * marks)).any(axis=0)
    return dict(rows=int(raw.sum()), raw_B=(int(raw.sum()) + n - len(marks)) * K_ROW)


def summarize_cap(cap, true_cap, marks, pivot, levels, n):
    assert (cap + 1e-11 >= true_cap).all()
    return dict(excess=quantiles(cap - true_cap, axis=1), **proposed(cap, marks, pivot, levels, n))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('repo', 'raw', 'out'):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    pilot = a.repo / 'artifacts/kv-cache-reuse/rolling-pilots'
    ledger = json.loads((pilot / 'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry = next(c for c in ledger['cases'] if c['case'] == 'smollm3-pg19-65536')
    sys.path.insert(0, str(pilot / 'progressive-prefix'))
    import progressive_rows as p

    train_k, train_q, inputs = [], [], {}
    for name in CALIBRATION:
        path = a.raw / name / 'layer_17.npz'
        inputs[name] = digest(path)
        with np.load(path, allow_pickle=False) as z:
            length = int(z['query_positions'][0]) // 128 * 128
            train_k.append(decode(z['k'][:length, 0]))
            train_q.append(decode(z['q'][:, :4]).reshape(-1, 128))
    train_k = np.concatenate(train_k)
    train_q = np.concatenate(train_q)
    c = train_k.mean(axis=0)
    train_k -= c
    k_cov = (train_k.T @ train_k) / len(train_k)
    q_cov = (train_q.T @ train_q) / len(train_q)
    path = a.raw / 'pg19-65536/layer_17.npz'
    inputs['pg19-65536'] = digest(path)
    assert inputs['pg19-65536'] == entry['archive_sha256']
    with np.load(path, allow_pickle=False) as z:
        k = decode(z['k'][:, 0])
        q = decode(z['q'][:, :4])
        positions = z['query_positions']
    test_center = k[:entry['rows'][0]['pool']].mean(axis=0)
    centered = k[:entry['rows'][0]['pool']] - test_center
    native_cov = centered.T @ centered / len(centered)
    kc = dict(frozen=k_cov, native=native_cov)
    results = dict(inputs=inputs, training_K_rows=len(train_k), training_Q_rows=len(train_q), ranks=RANKS,
                   numpy=np.__version__, schemes=[])

    for source, cov in kc.items():
        for flavor in ('euclidean', 0., 0.1):
            root, inverse = symmetric_root(q_cov, flavor)
            values, axes = np.linalg.eigh(root @ cov @ root)
            values = values[::-1]
            axes = axes[:, ::-1].copy()
            enc, dec = root @ axes, inverse @ axes
            results['schemes'].append(dict(source=source, flavor=flavor,
                                            variance=[float(values[:r].sum() / values.sum()) for r in RANKS], cases=[]))
            print(source, flavor, np.round(results['schemes'][-1]['variance'], 3), flush=True)
            x = k - (test_center if source == 'native' else c)
            coded = x @ enc
            for case in entry['rows']:
                off, m = case['offset'], case['pool']
                n = int(positions[off]) + 1
                query = q[off] / math.sqrt(k.shape[1])
                seed = p.ref.seed_for(('smollm3', 'pg19', entry['nominal'], 17, 0, n-1), 0)
                marks = p.ref.ClockForest(p.ref.dyadic_roots(m), seed).complete(m)
                assert p.prior.sha(marks.astype('<f8').tobytes()) == case['shared_mark_sha256']
                score = query @ k[:n].T
                score_center = query @ (test_center if source == 'native' else c)
                live = score[:, :m]
                true_cap = leaf_max(live)
                pivot = score.max(axis=1)
                weights = (marks, pivot, case['stops'], n)
                q_dual = query @ dec
                row = dict(offset=off, pool=m, pivot=pivot.tolist(),
                           raw_split_B=case['split']['query_K_B'], live_score=quantiles(live, axis=1),
                           ideal=summarize_cap(true_cap, true_cap, *weights),
                           full_cov=summarize_cap(covariance(live), true_cap, *weights), ranks=[])
                results['schemes'][-1]['cases'].append(row)
                for rank in RANKS:
                    approx = q_dual[:, :rank] @ coded[:m, :rank].T + score_center[:, None]
                    resid = live - approx
                    split_extrema = leaf_max(approx) + leaf_max(resid)
                    row['ranks'].append(dict(rank=rank,
                        dot_rmse=np.sqrt(np.mean(resid ** 2, axis=1)).tolist(),
                        dot_abs_error=quantiles(np.abs(resid), axis=1),
                        score_R2=(1. - np.var(resid, axis=1) / np.var(live, axis=1)).tolist(),
                        leaf_max_abs_error=quantiles(np.abs(leaf_max(approx) - true_cap), axis=1),
                        leaf_max_regret=quantiles(true_cap - leaf_max(approx), axis=1),
                        exact_split=summarize_cap(split_extrema, true_cap, *weights),
                        exact_cov_residual=summarize_cap(leaf_max(approx) + covariance(resid), true_cap, *weights)))
                print(off, 'cov', row['full_cov']['raw_B'], 'ranks', [d['exact_cov_residual']['raw_B'] for d in row['ranks']], flush=True)
    with a.out.open('x') as f:
        json.dump(results, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
