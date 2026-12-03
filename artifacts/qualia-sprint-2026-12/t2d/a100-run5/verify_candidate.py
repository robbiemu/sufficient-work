import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('output', type=Path)
p.add_argument('--fixture', action='store_true')
args = p.parse_args()
root = Path('gpu-sprint/t2d')
out = args.output
assert (out / 'batch-exit.txt').read_text().strip().startswith('exit_code=0 ')
assert 'T2D_STAGE checkpoint_complete' in (out / 'q90.log').read_text().splitlines()
for line in (out / 'q90.sha256').read_text().splitlines():
    expected, path = line.split()
    assert Path(path).parent == out and sha256(Path(path).read_bytes()).hexdigest() == expected
prefix = 'case-q90.offset-0.q-4.q90'
prior = root / 'run-4' / ('fixture/test-run-checked-v4' if args.fixture else 'results')
timing = json.loads((out / (prefix + '.timings.json')).read_text())
reference_timing = json.loads((prior / (prefix + '.timings.json')).read_text())
identity = timing['identity']
old_identity = reference_timing['identity']
baselines = set(reference_timing['samples_ms'])
candidate = 'candidate_staged_signed_fp16'
methods = timing['samples_ms']
assert identity['run_kind'] == 'candidate_paired' and set(methods) == baselines | {candidate}
assert all(identity[key] == old_identity[key] for key in ('manifest_sha256', 'capture_sha', 'offset', 'queries', 'cutoff', 'query_ids', 'thresholds', 'candidate_rows', 'device', 'torch', 'repeats', 'chunk', 'fp64_chunk'))
assert identity['cutoff'] == 'q90' and identity['repeats'] == 20
assert (identity['node_uuid'] == 'CPU-SYNTHETIC-TEST-ONLY') == args.fixture
if not args.fixture:
    assert identity['baseline_result_sha256'] == '215678b8f98f70af755b50c1f573f80df415c090f117b9128e50eab087186b10'
status = json.loads((out / 'q90.status.json').read_text())
assert status['exit_code'] == 0 and status['batch_id'] == identity['batch_id'] and status['node_uuid'] == identity['node_uuid']
shape = (len(identity['candidate_rows']), len(identity['query_ids']))
rows, audited = [], []
with np.load(out / (prefix + '.flags.npz'), allow_pickle=False) as flags, np.load(out / (prefix + '.scores.npz'), allow_pickle=False) as scores, np.load(prior / (prefix + '.flags.npz'), allow_pickle=False) as old:
    for file in (flags, scores):
        assert json.loads(str(file['snapshot_identity_json'])) == identity
    target = flags['reference_expected']
    tau = flags['represented_cutoff_fp32']
    assert target.shape == shape and target.dtype == np.bool_ and np.array_equal(target, old['reference_expected'])
    assert np.array_equal(tau.view(np.uint32), np.asarray(identity['thresholds'], dtype=np.float32).view(np.uint32))
    assert np.array_equal(tau.view(np.uint32), scores['represented_cutoff_fp32'].view(np.uint32))
    for method, samples in methods.items():
        values = np.asarray(samples, dtype=np.float64)
        assert values.shape == (20,) and np.isfinite(values).all() and (values > 0).all()
        decision, early, fallback = (flags[f'{method}__{key}'] for key in ('decision', 'early', 'fallback_pair'))
        assert all(value.shape == shape and value.dtype == np.bool_ for value in (decision, early, fallback))
        assert np.array_equal(early, ~fallback)
        if method in baselines:
            assert np.array_equal(decision, old[f'{method}__decision'])
            assert np.array_equal(fallback, old[f'{method}__fallback_pair'])
        if method in ('dense_fp32', 'dense_fp16', 'dense_bf16'):
            assert np.isfinite(scores[f'{method}_score']).all() and np.array_equal(scores[f'{method}_score'] > tau, decision)
        wrong = decision != target
        rows.append({'method': method, 'p50_ms': float(np.median(values)), 'p95_ms_linear': float(np.quantile(values, 0.95)),
                     'grouped_reference_disagreements': int(wrong.sum()), 'early_reference_disagreements': int((wrong & early).sum()),
                     'fallback_rows': None if method.startswith('dense_') else int(fallback.any(axis=1).sum()),
                     'fallback_pairs': None if method.startswith('dense_') else int(fallback.sum())})
    pending = flags[f'{candidate}__staged_pending']
    answer = flags[f'{candidate}__decision']
    repair = flags[f'{candidate}__fallback_pair']
    assert np.array_equal(pending, flags['staged_fp32_fallback__fallback_pair'])
    assert np.array_equal(flags[f'{candidate}__union_ids'], np.flatnonzero(pending.any(axis=1)))
    assert np.all(~repair | pending)
    assert np.array_equal(answer[~pending], flags['staged_fp32_fallback__decision'][~pending])
    if not args.fixture:
        records = [json.loads(line) for line in (prior / 'q90.directed.jsonl').read_text().splitlines()]
        for record in records:
            i = identity['candidate_rows'].index(record['candidate'])
            j = identity['query_ids'].index(record['query'])
            assert record['decision'] in ('accept', 'reject')
            audited.append({'candidate': record['candidate'], 'query': record['query'], 'directed_decision': record['decision'],
                            'candidate_agrees': bool(answer[i, j]) == (record['decision'] == 'accept')})
    result = {'status': 'validated', 'fixture': args.fixture, 'identity': identity, 'candidate_query_shape': shape,
              'baselines_match_run4': True, 'staged_union_rows': int(pending.any(axis=1).sum()),
              'staged_unresolved_pairs': int(pending.sum()), 'signed_guard_resolved_pairs': int((pending & ~repair).sum()),
              'methods': rows, 'prior_directed_witnesses': audited}
with (out / 'q90.validation.json').open('x') as report:
    print(json.dumps(result, indent=2, allow_nan=False), file=report)
print('Q90_CANDIDATE_VALIDATED')
