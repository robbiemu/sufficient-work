from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json


SCHEMA = 'fixed-stream-receipt admission screen'
LINE = 128


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def aligned(n):
    return (n + LINE - 1) // LINE * LINE


def rank_refresh(pages):
    # Six f64 masses per tile, one sort tape, one u16 rank publication.
    # Exact scores are already computed in static. No extra K/V reads modeled.
    return 2 * aligned(48 * pages) + 2 * aligned(8 * pages) + aligned(2 * pages)


def load(panel):
    cases = []
    inputs = {}
    for path in sorted(panel.glob('*.json')):
        if path.name == 'run.json':
            continue
        inputs[path.name] = digest(path)
        original = json.loads(path.read_bytes())
        by_offset = defaultdict(dict)
        for item in original['rows']:
            by_offset[item['offset']][item['group']] = item
        rows = []
        for offset, groups in sorted(by_offset.items()):
            a, b = groups[0], groups[1]
            paid = b['paid']
            n, sealed, phase = (b[k] for k in ('rows', 'sealed', 'phase'))
            assert (a['rows'], a['sealed'], a['phase']) == (n, sealed, phase)
            assert offset == len(rows) and (not rows or n == rows[-1]['n'] + 1)
            assert a['paid']['bytes'] == a['static_bytes'] == sum(a['paid']['bill'].values())
            assert paid['bytes'] == sum(paid['bill'].values())
            assert not paid['fallback'] and paid.get('mass_reopened_pages', 0) == 0
            assert paid['bound_max'] <= 0.05 and max(paid['missed_mass_upper']) <= 0.025
            assert paid['bill'].get('append_raw_pair_write', 0) == a['paid']['bill'].get('append_raw_pair_write', 0)
            if phase != 'warm':
                last_publish = offset
                assert paid['bytes'] - b['static_bytes'] == paid['synopsis_write'] + paid['bill']['router_order']
            rows.append(dict(id=original['id'], offset=offset, phase=phase, n=n, raw=1024*n,
                             since_publish=offset-last_publish, tail=n-sealed, pages=sealed//128,
                             static=a['static_bytes']+b['static_bytes'],
                             delta=paid['bytes']-b['static_bytes'],
                             publication=paid.get('synopsis_write', 0),
                             append=a['paid']['bill'].get('append_raw_pair_write', 0)+paid['bill'].get('append_raw_pair_write', 0),
                             static_v=b['static_v_bytes'], regional_v=paid['bill']['value_read'],
                             static_k=b['static_key_bytes'], regional_k=paid['bill']['key_read'],
                             closed=paid['closed_pages'], candidates=paid.get('candidates', 0),
                             fallback=paid['fallback'], synopsis=paid['bill'].get('synopsis_read', 0),
                             static_cold_or_seal={k:a['paid']['bill'].get(k,0)+paid['bill'].get(k,0)
                                                  for k in paid['bill'] if k.startswith(('seal_', 'cold_'))}))
        cases.append((f"{original['workload']}/{original['context']}", rows))
    assert len(cases) == 12
    return cases, inputs


def gate_policy(pages=0, age=1, tail=0, state='none', limit=0, period=2):
    return dict(min_pages=pages, min_age_since_publication=age, min_raw_tail=tail,
                state=state, limit=limit, retry_period=period)


def decide(policy, pages, since_publish, tail, offset, prior):
    if pages < policy['min_pages'] or since_publish < policy['min_age_since_publication'] or tail < policy['min_raw_tail']:
        return False
    if prior is None or offset % policy['retry_period'] == 0:
        return True
    _, closed, candidates, prior_v, prior_n = prior
    match policy['state']:
        case 'regional_closed':
            return not candidates or 1000*closed >= policy['limit']*candidates
        case 'observed_v':
            return 1000*prior_v <= policy['limit']*256*prior_n
        case 'none':
            return True
    raise ValueError(policy['state'])


def dispatch(cases, policy=None, oracle_charge=None):
    stateful = policy is not None and policy['state'] != 'none'
    for cell, rows in cases:
        prior = None
        for r in rows:
            state_bytes = 0
            rank_bytes = 0
            route = False
            if r['phase'] != 'warm':
                prior = None
                delta = r['delta']
                state_bytes = LINE if stateful else 0
            elif oracle_charge is not None:
                # Infeasible paired oracle reads the current receipt for diagnosis only.
                assumed_skip = rank_refresh(r['pages']) if oracle_charge else 0
                route = r['delta'] < assumed_skip
                delta = r['delta'] if route else 0
                rank_bytes = 0 if route else assumed_skip
            else:
                route = decide(policy, r['pages'], r['since_publish'], r['tail'], r['offset'], prior)
                delta = r['delta'] if route else 0
                rank_bytes = 0 if route else rank_refresh(r['pages'])
                state_bytes = 2*LINE if stateful else 0
                # A receipt contributes observations only from the arm selected for the current query.
                if stateful:
                    prior = (r['offset'], r['closed'] if route else 0,
                             r['candidates'] if route else 0,
                             r['regional_v'] if route else r['static_v'], r['n'])
            yield cell, r, delta+rank_bytes+state_bytes, route, rank_bytes, state_bytes


def p95(values):
    values = sorted(values)
    return values[(95*len(values)+99)//100-1]


def source_score(cases, p):
    samples = defaultdict(list)
    deltas = defaultdict(int)
    route_warm = 0
    for cell, r, delta, route, _, _ in dispatch(cases, p):
        samples[cell].append(delta / r['raw'])
        deltas[cell] += delta
        route_warm += route
    tails = [p95(v) for v in samples.values()]
    failures = sum(t > 0 for t in tails)
    sum_cost_failures = sum(v >= 0 for v in deltas.values())
    return (failures, sum_cost_failures, max(tails), sum(deltas.values()), -route_warm)


def candidates():
    for pages, age, tail in product((0, 160, 224), (1, 3, 5, 9), (0, 112, 144)):
        yield 'stateless', gate_policy(pages, age, tail)
    for pages, age, state, limit, period in product((0, 160), (1, 5), ('regional_closed', 'observed_v'),
                                                    range(4), (2, 4, 8)):
        threshold = {'regional_closed': (500, 625, 750, 875), 'observed_v': (200, 300, 400, 500)}[state][limit]
        yield 'past_observation', gate_policy(pages, age, state=state, limit=threshold, period=period)


def describe_panel(cases, **kwargs):
    by = defaultdict(list)
    for cell, r, delta, route, rank, gate in dispatch(cases, **kwargs):
        for region in ('all', cell):
            by[region].append((r, delta, route, rank, gate))
    data = {}
    for cell, items in by.items():
        data[cell] = {}
        for phase in ('all', 'warm'):
            use = [(r,d,a,k,g) for r,d,a,k,g in items if phase == 'all' or r['phase'] == 'warm']
            history = defaultdict(int)
            for r,d,*_ in use:
                history[r['id']] += d
            d95 = p95(Fraction(d, r['raw']) for r,d,*_ in use)
            data[cell][phase] = dict(n=len(use), regional=sum(a for _,_,a,_,_ in use),
                                    warm=sum(r['phase']=='warm' for r,*_ in use),
                                    paired_p95_pp=float(100*d95),
                                    marginal_p95_pp=float(100*(p95(Fraction(r['static']+d,r['raw']) for r,d,*_ in use)
                                                               -p95(Fraction(r['static'],r['raw']) for r,*_ in use))),
                                    total_delta_B=sum(d for _,d,*_ in use),
                                    wins=sum(d<0 for _,d,*_ in use), losses=sum(d>0 for _,d,*_ in use),
                                    rank_refresh_B=sum(k for _,_,_,k,_ in use),
                                    gate_state_B=sum(g for _,_,_,_,g in use),
                                    cold_seal_publication_B=sum(r['publication'] for r,*_ in use),
                                    exact_cold_seal_rank_B=sum(r['delta']-r['publication'] for r,*_ in use if r['phase']!='warm'),
                                    raw_append_B=sum(r['append'] for r,*_ in use),
                                    static_cold_and_seal_B=sum(sum(r['static_cold_or_seal'].values()) for r,*_ in use),
                                    histories_with_lifetime_win=sum(v<0 for v in history.values()),
                                    measured_regional_output_retries=sum(a and r['fallback'] for r,_,a,_,_ in use))
    return data


def examples(cases):
    by = defaultdict(list)
    for cell, rows in cases:
        by[cell].extend(r for r in rows if r['phase'] == 'warm')
    output = {}
    for cell, rows in sorted(by.items()):
        ratio = lambda r: Fraction(r['delta'], r['raw'])
        sample = sorted(rows,key=ratio)[(95*len(rows)+99)//100-1]
        ks = sample['regional_k']-sample['static_k']
        vs = sample['regional_v']-sample['static_v']
        rest = sample['delta']-ks-vs-sample['synopsis']
        output[cell] = dict(warm_losses=sum(r['delta']>0 for r in rows),
                            warm_savings_B=sum(min(0,r['delta']) for r in rows),
                            warm_losses_B=sum(max(0,r['delta']) for r in rows),
                            fixed_warm_p95_call={k:sample[k] for k in ('id','offset','closed','candidates','delta')},
                            fixed_warm_p95_delta_pp=float(100*ratio(sample)),
                            fixed_warm_p95_components_B=dict(exact_keys=ks,synopsis=sample['synopsis'],
                                                               selected_value=vs,other=rest))
    return output


def main():
    p = argparse.ArgumentParser()
    p.add_argument('stage', choices=('freeze','evaluate'))
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--frozen', type=Path)
    args = p.parse_args()
    cases, inputs = load(args.input)
    if args.stage == 'freeze':
        ranked = defaultdict(list)
        for mode, policy in candidates():
            ranked[mode].append((source_score(cases,policy),policy))
        selected = {mode:min(pairs,key=lambda x:x[0])[1] for mode,pairs in ranked.items()}
        policies = dict(fixed=gate_policy(), skip_16K=gate_policy(160), **selected)
        # Require no positive cell tail, prefer six negative lifetime bills, then worst cell and total.
        score_order = ('num_cells_with_positive_p95','num_cells_without_lifetime_saving','worst_cell_p95',
                       'joint_delta_B','negative_warm_route_count')
        packet = dict(schema=SCHEMA, source_receipts=inputs, policy_source_sha256=digest(Path(__file__)),
                      guide={'source_selection_score_order':score_order, 'per_cell_target':'p95 <= 0 and lifetime < 0',
                             'rank_on_skipped_warm':'two passes over 6×f64 mass and f64 sort tapes plus u16 rank publish',
                             'fixed_receipt_grant':'after a static predecessor, the next regional receipt retains the observed always-regional rank, closure/values, and bytes',
                             'state_charge_B':'one write per cold/seal and one read and write per warm for past observation policies'},
                      source_search={mode:{'policies':len(pairs),
                                          'succeed_both_targets':sum(s[:2]==(0,0) for s,_ in pairs),
                                          'selected_score':list(min(pairs,key=lambda x:x[0])[0])}
                                     for mode,pairs in ranked.items()}, policies=policies)
    else:
        assert args.frozen is not None
        packet = json.loads(args.frozen.read_bytes())
        assert digest(Path(__file__)) == packet['policy_source_sha256']
        assert set(inputs).isdisjoint(packet['source_receipts'])
        packet = {**packet,'freeze_receipt_sha256':digest(args.frozen),'transfer_receipts':inputs}
    panel = {name:describe_panel(cases,policy=policy) for name,policy in packet['policies'].items()}
    panel['oracle_fixed_publication_free_skip'] = describe_panel(cases,oracle_charge=False)
    panel['oracle_fixed_publication_charged_skip'] = describe_panel(cases,oracle_charge=True)
    packet['results'] = panel
    packet['examples'] = examples(cases)
    args.output.write_text(json.dumps(packet,indent=2)+'\n')
    for name, cells in panel.items():
        print(name, 'all', cells['all']['all']['total_delta_B'],
              {cell:(round(r['all']['paired_p95_pp'],5),r['all']['total_delta_B'],r['warm']['regional'])
               for cell,r in cells.items() if cell != 'all'})


if __name__ == '__main__':
    main()
