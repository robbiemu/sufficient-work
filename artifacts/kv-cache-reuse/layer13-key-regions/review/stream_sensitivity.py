"""Compare streamed and reference receipts and reprice an extra routed tape traversal."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import sys

from independent import line, rank95


def summarize(entries):
    paid = sum(v[0] for v in entries)
    baseline = sum(v[1] for v in entries)
    return dict(count=len(entries), paid_B=paid, static_B=baseline, delta_B=paid-baseline,
                paired_p95_pp=float(100*rank95(F(a-b, 1024*n) for a,b,n,k in entries)),
                paid_marginal_p95_pct=float(100*rank95(F(a, 1024*n) for a,b,n,k in entries)),
                static_marginal_p95_pct=float(100*rank95(F(b, 1024*n) for a,b,n,k in entries)),
                key_side_p95_pct=float(100*rank95(F(k, 512*n) for a,b,n,k in entries)),
                wins=sum(a<b for a,b,n,k in entries))


def check(root, suffix):
    warm_count = 0
    extra_total = 0
    costs = [defaultdict(list) for _ in range(2)]
    tails = [defaultdict(list) for _ in range(2)]
    counts = Counter()
    maxima = Counter()
    for f in sorted((root / ('stream-'+suffix)).glob('*.json')):
        if f.name == 'run.json':
            continue
        doc = json.loads(f.read_bytes())
        ref = json.loads((root / ('mass-'+suffix) / f.name).read_bytes())
        rows = {(r['offset'],r['group']):r for r in doc['rows']}
        prior = {(r['offset'],r['group']):r for r in ref['rows']}
        assert set(rows)==set(prior) and doc['source']==ref['source']
        for off in sorted({i for i,g in rows}):
            g0,g1 = rows[off,0],rows[off,1]
            a,b = g1['paid'],prior[off,1]['paid']
            assert g0['paid'] == prior[off,0]['paid']
            assert a['bytes'] == sum(a['bill'].values()) and a['bound_max']<=.05
            assert max(a['missed_mass_upper']) <= .025 and not a['fallback']
            maxima['output'] = max(maxima['output'],a['bound_max'],g0['paid']['bound_max'])
            maxima['ordinary'] = max(maxima['ordinary'],*a['missed_mass_upper'])
            maxima['observed_output'] = max(maxima['observed_output'],a['observed_max'],g0['paid']['observed_max'])
            maxima['observed_ordinary'] = max(maxima['observed_ordinary'],*a['ignored_mass'])
            bill = a['bill']
            extra = 0
            keys = g0['static_key_bytes'] + bill['key_read'] + bill['router_order']
            if g1['phase'] == 'warm':
                tiles = g1['sealed']//128
                nominations = (tiles+7)//8
                assert a['closed_pages'] <= nominations and a['mass_reopened_pages']==0
                assert a['closed_mask_hex']==b['closed_mask_hex'] and a['mask_sha256']==b['mask_sha256']
                for field in ('key_read','value_read','synopsis_read','spool_write','spool_read'):
                    assert bill[field] == b['bill'][field]
                for upper,l,u in zip(a['missed_mass_upper'],a['open_shifted_mass_lower'],a['closed_shifted_mass_upper']):
                    assert F(upper) >= F(u)/(F(l)+F(u)) and F(upper) <= F(1,40)
                check = a['stream_reference_check']
                assert all(check[k] for k in ('same_closures','same_values','same_cut','same_route','bit_identical_output'))
                expected = {'regional_aggregates':3*line(nominations*6*5*8),
                            'nominal_mass_tape':2*line(tiles*6*8),
                            'regional_priority_and_mask':2*line(8*nominations)+2*line((tiles+7)//8),
                            'streaming_accumulators':2*line(6*5*8), 'route_sort_tape':2*line(8*tiles)}
                assert all(bill[k]==v for k,v in expected.items())
                keys += sum(expected.values()) + bill['static_read'] + bill['synopsis_read']
                extra = line(tiles*6*8)
                extra_total += extra
                warm_count += 1
                counts['closed_tiles'] += a['closed_pages']
            else:
                assert a['bill'] == b['bill']
            total,baseline = g0['paid']['bytes']+a['bytes'], g0['static_bytes']+g1['static_bytes']
            for count,group in enumerate(costs):
                entry = (total+count*extra,baseline,g1['rows'],keys+count*extra)
                for label in ('all',doc['id'],f"{doc['workload']}/{doc['context']}"):
                    group[label].append(entry)
                if doc['context'] == 24576:
                    den = 1024*g1['rows']
                    delta = entry[0] - baseline
                    work = doc['workload']
                    tails[count][work,'free_synopsis_publication'].append(F(delta-a.get('synopsis_write',0),den))
                    tails[count][work,'zero_cold_and_seal_delta'].append(F(delta if g1['phase']=='warm' else 0,den))
                    if g1['phase']=='warm':
                        tails[count][work,'warm_only'].append(F(delta,den))
    result = {'routed_calls':warm_count,'one_extra_traversal_B':extra_total,**counts,'maxima':dict(maxima)}
    for label,group,deltas in zip(('modeled','one_extra_traversal'),costs,tails):
        metrics={cell:summarize(rows) for cell,rows in group.items()}
        result[label]={'cells':{cell:stats for cell,stats in metrics.items() if cell=='all' or '/' in cell},
                       'paired_24k_p95_pp':{work:{scope:float(100*rank95(values))
                                                 for (cohort,scope),values in deltas.items() if cohort==work}
                                            for work in ('pg19','ruler')},
                       'histories_with_lifetime_savings':sum(stats['delta_B']<0 for cell,stats in metrics.items()
                                                           if cell!='all' and '/' not in cell)}
    return result


if __name__=='__main__':
    root,output=map(Path,sys.argv[1:])
    result={name:check(root,name) for name in ('full','transfer')}
    output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    for name,report in result.items():
        print(name,report['routed_calls'],report['one_extra_traversal_B'])
        for mode in ('modeled','one_extra_traversal'):
            item=report[mode]
            print(mode,item['cells']['all'],item['histories_with_lifetime_savings'],
                  {k:v['paired_p95_pp'] for k,v in item['cells'].items() if k.endswith('/24576')})
