"""Re-price all frozen development records from page sizes, masks, and positions."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from math import ceil, isfinite
from pathlib import Path


POLICIES = {f'{family}-{scope}': stride for family, stride in
            [('plain', 768), ('centroid', 1024), ('spectral', 784)]
            for scope in ['local', 'rolling']}
FREEZE = 'c3ef534fc8033d6fe04f1911cf248d9dcb48d1437a748bc1c5c9f0b992fff162'


def aligned(n):
    return 128 * ((n + 127) // 128)


def reprice(wire, row, arm, old):
    pos, group, p = row['position'], row['group'], row['pages']
    assert wire['group'] == group and p == (pos + 1 - 64) // 128
    tail = pos + 1 - p * 128
    keys = wire['keys'][:p]
    values = wire['values'][:p]
    record = row['arms'][arm]
    if arm == 'complete':
        cost = [min(old_size, pre + ref, joined) for old_size, pre, ref, joined in values]
        stride, width, omit = 0, 8, 0
        assert record['mask_hex'] is None
    else:
        mask = int.from_bytes(bytes.fromhex(record['mask_hex']), 'little')
        assert mask >> p == 0 and record['omitted_refinements'] == mask.bit_count()
        assert all(not (mask & (1 << t)) or rec[2] > 0 for t, rec in enumerate(values))
        omit = sum(rec[2] for t, rec in enumerate(values) if mask & (1 << t))
        cost = [pre + ref for _, pre, ref, _ in values]
        stride, width = POLICIES[arm], 16
    assert len(keys) == len(cost) == p and 64 <= tail <= 191
    assert sum(x[2] > 0 for x in values) == record['eligible_refinements']
    assert omit == record['omitted_B']
    kdir = aligned(32 + 8 * (p + 1))
    vdir = aligned(32 + width * (p + 1))
    meta = aligned(stride * p)
    cap = 512 * tail + sum(keys) + sum(cost) + kdir + vdir + meta
    assert record['capacity_B'] == cap
    bill = dict(key_read=256*tail + sum(keys) + kdir,
                value_read=256*tail + sum(cost) + vdir - omit, fallback_read=0)
    if arm != 'complete':
        bill['certificate_read'] = meta
    if row['offset']:
        bill['append_raw_pair_write'] = 512
    growth_read = 0
    if p != old:
        bill.update(seal_raw_pair_read=(p-old)*128*512, seal_key_data_write=sum(keys[old:p]),
                    seal_value_data_write=sum(cost[old:p]), seal_key_directory_write=kdir,
                    seal_value_directory_write=vdir, seal_static_write=meta - (old*stride//128)*128)
        if old:
            bill['seal_directory_read'] = kdir+vdir
            growth_read = kdir + vdir - aligned(32+(old+1)*8) - aligned(32+(old+1)*width)
        else:
            bill['cold_raw_tail_write'] = 512*tail
        if (old*stride) % 128:
            bill['seal_certificate_boundary_read'] = 128
    assert bill == record['bill'] and sum(bill.values()) == record['bytes']
    return sum(bill.values()), growth_read


def audit(packet):
    frozen_bytes = (packet/'freeze.json').read_bytes()
    assert sha256(frozen_bytes).hexdigest() == FREEZE
    freeze = json.loads(frozen_bytes)
    summary_bytes = (packet/'development-summary.json').read_bytes()
    assert sha256(summary_bytes).hexdigest() == freeze['development_summary_sha256']
    summary = json.loads(summary_bytes)
    totals, omitted, refs, calls, heads, directory_growth = (Counter() for _ in range(6))
    deltas = defaultdict(Counter)
    eligible = {'complete', *POLICIES}
    files = sorted((packet/'development').glob('*.json.gz'))
    digests = ''.join(f'{sha256(path.read_bytes()).hexdigest()}  {path.name}\n' for path in files)
    assert sha256(digests.encode()).hexdigest() == freeze['development_ledger_set_sha256']
    expected = {(case, layer) for case, desc in freeze['development'].items() for layer in desc['layers']}
    seen = set()
    for path in files:
        with gzip.open(path) as stream:
            x = json.load(stream)
        case, layer = x['case'], x['layer']
        assert (case, layer) not in seen and path.name == f'{case}-L{layer:02d}.json.gz'
        seen.add((case, layer))
        desc = freeze['development'][case]
        assert x['source_sha256'] == freeze['reader_sha256'] and x['manifest_sha256'] == desc['manifest_sha256']
        assert (x['groups'], x['sharing_heads']) == (2, 6) and set(x['arms']) == POLICIES.keys()
        assert desc['offsets'] == x['offsets'] and x['query_positions'] == list(range(x['query_positions'][0], x['query_positions'][0] + 64))
        pending = {(g, i) for g in range(2) for i in desc['offsets']}
        previous = Counter()
        for row in x['rows']:
            g, i = row['group'], row['offset']
            pending.remove((g, i))
            assert row['position'] == x['query_positions'][i]
            assert row['phase'] == ('cold' if i == 0 else 'seal' if row['pages'] != previous[g] else 'warm')
            for arm, record in row['arms'].items():
                if record['terminal_uncertified'] is not None:
                    eligible.discard(arm)
                assert not record['exact_score_retry'] and not record['fallback'] and record['terminal_uncertified'] is None
                assert len(record['bound']) == len(record['observed']) == 6 and len(bytes.fromhex(record['output_sha256'])) == 32
                assert all(isfinite(u) and 0 <= e <= u <= .05 for e, u in zip(record['observed'], record['bound']))
                price, growth = reprice(x['wire'][g], row, arm, previous[g])
                totals[arm] += price
                calls[arm] += 1
                heads[arm] += len(record['bound'])
                omitted[arm] += record['omitted_B']
                refs[arm] += record['omitted_refinements']
                directory_growth[arm] += growth
                deltas[arm][(case,i)] += price - row['arms']['complete']['bytes']
            previous[g] = row['pages']
        assert not pending
        unmeasured = 512*2*(64-len(desc['offsets']))
        assert unmeasured == x['unmeasured_append_B']
        for arm in {'complete', *POLICIES}:
            totals[arm] += unmeasured
    assert seen == expected
    def p95(vals):
        return sorted(vals)[ceil(0.95*len(vals)) - 1]
    def select(arm):
        return totals[arm], max(p95([d for (c, _), d in deltas[arm].items() if c == case]) for case in freeze['development']), arm
    winner = min(eligible - {'complete'}, key=select)
    assert winner == freeze['policy'] == summary['lowest_cost_certified_policy']
    result = {}
    for arm in totals:
        delta = totals[arm] - totals['complete']
        a = summary['arms'][arm]
        assert (totals[arm], delta, calls[arm], heads[arm], omitted[arm], refs[arm]) == (
            a['total_B'], a['delta_vs_complete_B'], a['counts']['group_calls'], a['emitted_heads'],
            a['counts']['omitted_bytes'], a['counts']['omitted_tiles'])
        assert sum(deltas[arm].values()) == delta and p95(list(deltas[arm].values())) == a['stack']['all']['paired_p95_B']
        result[arm] = dict(total_B=totals[arm], delta_B=delta, calls=calls[arm], heads=heads[arm], omitted_B=omitted[arm],
                           omitted_tiles=refs[arm], paired_stack_p95_B=a['stack']['all']['paired_p95_B'],
                           new_minus_old_directory_read_B=directory_growth[arm])
    return dict(freeze_sha256=FREEZE, development_ledger_set_sha256=freeze['development_ledger_set_sha256'],
                unique_layer_files=len(seen), unique_winner=winner, policies=result)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('packet', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(audit(args.packet), sort_keys=True, indent=2) + '\n')
