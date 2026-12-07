"""Independent K3 receipt audit. Usage: check_panel.py REPO CAPTURES PACKET."""
import gzip
import hashlib
import heapq
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np


def read(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as source:
        return json.load(source)


def indexed(path):
    rows = read(path)['rows']
    result = {(r['prompt'], r['layer'], r['group'], r['position']): r for r in rows}
    assert len(result) == len(rows) == 256
    return result


def digest(array):
    return hashlib.sha256(array.tobytes(order='C')).hexdigest()


def decode(bits):
    return (bits.astype('<u4') * 65536).view('<f4').astype(np.float64)


def live_tree(w, mark, cuts, mode):
    nhead, pool = w.shape
    active_widths = [2**k for k in range(3, pool.bit_length())]
    roots = []
    filled = 0
    profile = np.empty(pool)
    for width in reversed(active_widths):
        if width & pool:
            roots.append((width, filled // width))
            block = w[:, filled:filled + width]
            profile_star = np.max(block / block.sum(1)[:, None], axis=0)
            profile[filled:filled + width] = profile_star / profile_star.sum()
            filled += width
    assert filled == pool
    arrival = -np.log1p(-mark) / profile
    cap, sample_test, pivot = {}, {}, {}
    for width in active_widths:
        nr = pool // width
        r = profile[:nr*width].reshape(nr, width)
        wb = w[:, :nr*width].reshape(nhead, nr, width)
        ratio = (wb / r).max(axis=2)
        highest = r.sum(axis=1) if mode == 'sum' else r.max(axis=1)
        cap[width] = np.maximum(ratio * highest, wb.max(axis=2))
        g = np.max(ratio / cuts[:, None], axis=0)
        a = highest * g
        below = a < 1
        clock_cut = np.full(nr, np.inf)
        clock_cut[below] = -np.log1p(-a[below]) / highest[below]
        sample_test[width] = arrival[:nr*width].reshape(nr, width).min(1) <= clock_cut
        pivot[width] = np.zeros(nr, dtype=bool)
        if width == 8:
            proposal = (r * g[:, None] >= mark.reshape(nr, width)).ravel()
    return cap, roots, proposal, pivot, sample_test


def verify_live_keys(w, mark, cuts, tailbest, n, expected, mode):
    pool = len(mark)
    cap, roots, proposal, pivot, tests = live_tree(w, mark, cuts, mode)
    witness = tailbest.copy()
    for h in range(w.shape[0]):
        queue = [(-cap[m][h, j], m, j) for m, j in roots]
        heapq.heapify(queue)
        while queue:
            neg, m, j = heapq.heappop(queue)
            if -neg <= witness[h]:
                break
            pivot[m][j] = True
            if m == 8:
                witness = np.maximum(witness, w[:, j*m:(j+1)*m].max(1))
            else:
                sub = m // 2
                for k in [2*j, 2*j + 1]:
                    heapq.heappush(queue, (-cap[sub][h, k], sub, k))
    assert np.all(witness == 1)
    opened = np.repeat(tests[8] | pivot[8], 8)
    forced = np.repeat(pivot[8], 8)
    selected = proposal | forced
    observed = dict(proposed=int(proposal.sum()), pivot_rows=int(forced.sum()),
        charged_pool_keys=int(selected.sum()), opened_leaf_rows=int(opened.sum()),
        selective_key_bytes=256*(n-pool+int(selected.sum())),
        whole_key_bytes=256*(n-pool+int(opened.sum())),
        headers=len(roots)+2*sum(np.count_nonzero(tests[m]|pivot[m]) for m in tests if m > 8))
    assert all(expected[k] == v for k, v in observed.items()), (mode, observed, expected)


def main(repo, capture, packet):
    manifest = read(repo / 'artifacts/rekv-engineering/panel/pins/manifest.json')
    controls = indexed(repo / 'artifacts/kv-key-discovery/signed-panel.json.gz')
    frozen = indexed(repo / 'artifacts/kv-bridge/stops_first_entry.json.gz')
    exact = indexed(packet / 'full.json')
    sums = indexed(packet / 'sum-only.json')
    sparse = indexed(packet / 'sparse.json')
    expected_keys = {(p['id'], h, g, p['query_positions'][i]) for p in manifest['prompts']
        for h in manifest['layers'] for g in manifest['kv_groups'] for i in manifest['primary_offsets']}
    assert expected_keys == controls.keys() == frozen.keys() == exact.keys() == sums.keys() == sparse.keys()
    seen = set()
    counts = Counter()
    arm = 'row/signed/0-1-2-3-7'
    for pi, p in enumerate(manifest['prompts']):
        for filename, checksum in p['layer_file_sha256'].items():
            h = int(Path(filename).stem.split('_')[-1])
            path = capture / p['id'] / filename
            assert hashlib.sha256(path.read_bytes()).hexdigest() == checksum
            with np.load(path) as data:
                q, kk = decode(data['q']), decode(data['k'])
            for g in manifest['kv_groups']:
                for off in manifest['primary_offsets']:
                    pos = p['query_positions'][off]
                    row = p['id'], h, g, pos
                    assert row not in seen
                    seen.add(row)
                    sig, f = controls[row], frozen[row]['methods']['first_entry']
                    assert not f['fallback'] and f['levels'] == sig['levels']
                    n, pool = pos+1, (pos+1-64)//128*128
                    qh = q[off, 6*g:6*(g+1)]
                    k = kk[:n, g]
                    logits = qh @ k.T / math.sqrt(k.shape[1])
                    whole = np.exp(logits - logits.max(1, keepdims=True))
                    w = whole[:, :pool]
                    stages = np.asarray(f['levels'])
                    tau = np.exp2(-stages / 4)
                    marks = 1 - np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pi, h, g, pos]))).random(pool)
                    assert np.all((marks > 0) & (marks < 1))
                    # Algebraically invert the grid once per head/row. This
                    # check never imports the packet's scorer or replay code.
                    index = np.maximum(0, np.ceil(-4*np.log2(w/marks))).astype('<u2')
                    censored = np.where(index <= stages[:, None], index, 161).astype('<u2')
                    hit = (censored < 161).any(0)
                    heavy = w >= tau[:, None]
                    assert digest(censored) == sig['censored_first_entry_sha256']
                    assert digest(heavy) == sig['exact_heavy_sha256']
                    assert digest(hit) == sig['exact_sample_sha256']
                    assert hit.sum() == f['sampled_rows'] == sig['samples']
                    charge = sig['methods'][arm]
                    signed = sum(charge[name] for name in ['directory_bytes', 'exponent_bytes', 'initial_sign_mantissa_bytes', 'raw_bytes', 'exact_tail_bytes']) + sum(charge['refinement_bytes'].values())
                    assert charge['exact_tail_bytes'] == (n-pool)*256
                    assert int(hit.sum()+n-pool)*256 == charge['exact_value_bytes']
                    assert signed == charge['paid_key_bytes']
                    for receipt, mode in [(exact, 'max'), (sums, 'sum')]:
                        entry = receipt[row]
                        assert (entry['n'], entry['pool'], entry['samples'], entry['signed_bytes']) == (n, pool, hit.sum(), signed)
                        for item in entry['arms'].values():
                            for pref, field in [('selective', 'charged_pool_keys'), ('whole', 'opened_leaf_rows')]:
                                cost = (n-pool+item[field])*256
                                assert cost == item[pref+'_key_bytes'] and (signed-cost)/pool == item[pref+'_margin_per_pool']
                        verify_live_keys(w, marks, tau, whole[:, pool:].max(1), n, entry['arms']['current_root'], mode)
                    st = sparse[row]
                    assert st['samples'] == hit.sum() and st['signed_bytes'] == signed
                    bill = (st['exact_rows'] + n - pool)*256
                    state = st['state']
                    assert (signed-bill-sum(v for k,v in state.items() if k.endswith('write')))/pool == st['write_margin_per_pool']
                    assert (signed-bill-sum(state.values()))/pool == st['state_margin_per_pool']
                    counts[p['workload']] += 1
    assert seen == expected_keys
    print('Audited six-head first-entry, heavy and true-union hashes, both live-root traversal ledgers, and component prices on', dict(counts), 'distinct calls.')


if __name__ == '__main__':
    main(*(Path(x) for x in sys.argv[1:]))
