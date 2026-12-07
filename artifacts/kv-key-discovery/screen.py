"""Independent Float64 screen of pinned K3 row floors and their p95 cases."""
from collections import defaultdict
from fractions import Fraction
from hashlib import file_digest
from itertools import combinations
from pathlib import Path
from math import ceil, inf, sqrt
import json

import numpy as np

SCOPE = Path('/private/tmp/k3-key-discovery.jmMsgM')
HIERARCHY = Path('/private/tmp/k3-hierarchy.nWAE5t')
CAPTURE = Path('/private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw')
WIDTHS = ('1', '2', '128')
TARGET = {
    'five_percent': Fraction(1, 20),
    'k3_mass': Fraction(1, 40),
    'rms_without_value_metadata': Fraction(1, 401),
}
MIXTURES = [
    indices for size in (1, 2, 4, 6) for indices in combinations(range(6), size)
]


def sha256(file):
    with file.open('rb') as source:
        return file_digest(source, 'sha256').hexdigest()


def parse_captures(root, manifest_path, receipt_path):
    manifest = json.loads(manifest_path.read_text())
    receipt = json.loads(receipt_path.read_text())
    assert sha256(manifest_path) == receipt['manifest_sha256']
    assert manifest['q_heads_per_group'] == 6
    assert manifest['kv_groups'] == [0, 1]
    by_context_workload = defaultdict(list)
    by_case = {}
    for entry in manifest['prompts']:
        layer_data = {}
        nominal = entry.get('nominal_context', manifest.get('nominal_context'))
        for name, sha in entry['layer_file_sha256'].items():
            layer = int(Path(name).stem.rsplit('_', 1)[1])
            capture_file = root / entry['id'] / name
            assert sha256(capture_file) == sha
            layer_data[layer] = capture_file
        for layer, capture_file in layer_data.items():
            for group in manifest['kv_groups']:
                for offset in manifest['primary_offsets']:
                    pos = entry['query_positions'][offset]
                    key = entry['id'], layer, group, pos
                    assert key not in by_case
                    by_case[key] = (capture_file, offset, nominal, entry['workload'])
    for row in receipt['rows']:
        key = row['prompt'], row['layer'], row['group'], row['position']
        capture_file, offset, nominal, workload = by_case.pop(key)
        assert (row['context'], row['workload']) == (nominal, workload)
        assert row['n'] == row['position'] + 1
        assert 64 <= row['n'] - row['pool'] <= 191
        assert row['pool'] % 128 == 0
        row['file'] = capture_file
        row['offset'] = offset
        by_context_workload[f"{row['context']}_{row['workload']}"].append(row)
    assert not by_case
    return receipt['summary'], by_context_workload


def independent_softmax(row):
    with np.load(row['file'], allow_pickle=False) as z:
        assert z['query_positions'][row['offset']] == row['position']
        words_q = z['q'][row['offset'], 6 * row['group']: 6 * (row['group'] + 1)]
        words_k = z['k'][:row['n'], row['group']]
    assert words_k.dtype == words_q.dtype == np.uint16
    q = (words_q.astype(np.uint32) * 65536).view(np.float32).astype(np.float64)
    k = (words_k.astype(np.uint32) * 65536).view(np.float32).astype(np.float64)
    product = np.matmul(q, k.T)
    # Verify several stratified raw dot products against exact rational arithmetic.
    dots_checked = 0
    for head in (0, 2, 5):
        candidates = {0, len(k) // 3, len(k) - 1, int(product[head].argmax())}
        for index in candidates:
            terms = [Fraction(x) * Fraction(y) for x, y in zip(q[head], k[index])]
            exact = sum(terms)
            allowed_error = float(sum(map(abs, terms))) * len(terms) * (2 ** -52)
            assert abs(Fraction(product[head, index]) - exact) <= allowed_error
            dots_checked += 1
    score = product / sqrt(k.shape[1])
    w = np.exp(score - np.max(score, axis=1)[:, None])
    return w / np.sum(w, axis=1)[:, None], dots_checked


def independent_floors(probability, width, pool, n):
    units = probability[:, :pool].reshape((6, -1, width)).sum(axis=2)
    optimistic = []
    for indices in MIXTURES:
        masses = sum(units[index] for index in indices) / len(indices)
        optimistic.append(np.concatenate(([0.], np.cumsum(np.sort(masses)))))
    # A prefix from this independent greedy ordering supplies an actual omission.
    greedy = np.argsort(np.maximum.reduce(units, axis=0), kind='stable')
    pessimistic = np.concatenate(([0.], np.maximum.reduce(
        units[:, greedy].cumsum(axis=1), axis=0)))
    margins = []
    floors = {}
    for name, exact_cap in TARGET.items():
        cap = float(exact_cap)
        possible = [np.searchsorted(x, cap, side='right') - 1 for x in optimistic]
        feasible = np.searchsorted(pessimistic, cap, side='right') - 1
        assert 0 <= feasible <= min(possible)
        floors[name] = {
            'necessary_exact_rows': int(n - width * min(possible)),
            'sufficient_exact_rows': int(n - width * feasible),
            'best_single_head_rows': int(n - width * min(possible[:6])),
        }
        for count, profile in zip([*possible, feasible], [*optimistic, pessimistic]):
            margins.append(min(cap - profile[count],
                               profile[count+1] - cap if count + 1 < len(profile) else inf))
    return floors, min(margins)


def screen(root, manifest_path, receipt_path):
    submitted, cohorts = parse_captures(root, manifest_path, receipt_path)
    total_problems, report = [], {}
    for cohort, rows in sorted(cohorts.items()):
        assert submitted[cohort]['calls'] == len(rows)
        chosen = {0, len(rows) // 2, len(rows) - 1}
        n95 = ceil(.95 * len(rows)) - 1
        for width in WIDTHS:
            for cap in TARGET:
                named = submitted[cohort]['widths'][width][cap]
                for metric, label in [('necessary_exact_rows', 'p95_required'),
                                      ('sufficient_exact_rows', 'p95_sufficient')]:
                    rank = sorted(range(len(rows)),
                                  key=lambda i: rows[i]['cuts'][width][cap][metric] / rows[i]['n'])
                    chosen.add(rank[n95])
                    assert rows[rank[n95]]['cuts'][width][cap][metric] / rows[rank[n95]]['n'] == named[label]
                assert named['number_improved_over_single_head'] == sum(
                    row['cuts'][width][cap]['necessary_exact_rows'] >
                    row['cuts'][width][cap]['best_single_head_rows'] for row in rows
                )
                delta = [row['cuts'][width][cap]['necessary_exact_rows'] -
                         row['cuts'][width][cap]['best_single_head_rows'] for row in rows]
                chosen.add(max(range(len(rows)), key=delta.__getitem__))
        comparison_count, dot_count, threshold_margin = 0, 0, inf
        for index in sorted(chosen):
            row = rows[index]
            probability, dots = independent_softmax(row)
            dot_count += dots
            for width in WIDTHS:
                read, margin = independent_floors(probability, int(width), row['pool'], row['n'])
                threshold_margin = min(threshold_margin, margin)
                for cap, result in read.items():
                    for metric, sent in result.items():
                        expected = row['cuts'][width][cap][metric]
                        if sent != expected:
                            total_problems.append([cohort, row['prompt'], row['layer'], row['group'],
                                                   row['position'], width, cap, metric, sent, expected])
                        comparison_count += 1
        report[cohort] = {'calls': len(rows), 'screened_calls': len(chosen),
                          'exact_dot_checks': dot_count, 'metric_checks': comparison_count,
                          'min_abs_cap_distance': threshold_margin}
        print(cohort, report[cohort], flush=True)
    return {'receipt_sha256': sha256(receipt_path), 'cohorts': report,
            'disagreements': total_problems}


if __name__ == '__main__':
    results = [
        screen(CAPTURE / 'seventh-bf16', HIERARCHY / 'seventh-manifest.json',
               SCOPE / 'ordinary-floor-32k.json'),
        screen(CAPTURE / 'middle-bf16', SCOPE / 'middle-manifest.json',
               SCOPE / 'ordinary-floor-middle.json'),
    ]
    output = {'script_sha256': sha256(Path(__file__)), 'results': results}
    out = SCOPE / 'review-scope' / 'screen.json'
    out.write_text(json.dumps(output, indent=2) + '\n')
    print(out, sum(len(r['disagreements']) for r in results), flush=True)
