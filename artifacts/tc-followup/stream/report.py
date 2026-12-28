"""Summaries including irreversible single passes and fixed batch sizes."""
import csv
from fractions import Fraction
from pathlib import Path


def summarize(bank, tag):
    def total(k):
        return sum(r[k] for r in bank)
    print(tag, len(bank), 'queries', total('layers'), 'direct', total('direct'),
          'best', total('optimum'), 'uniform mean visits and full',
          *(round(float(total(j)), 3) for j in ['mean', 'mean_full']))
    print('policy visits full save best adverse-overhead max-ratio')
    for label in ['id', 'reverse', 'chunk4', 'chunk8', 'chunk16', 'ordered',
                  'waves', 'head', 'p90', 'p15']:
        key = label+'_visits'
        bad = max(bank, key=lambda r: Fraction(r[key], r['optimum']))
        print(label, total(key), total(label+'_full'),
              sum(r[key]<r['direct'] for r in bank),
              sum(r[key]==r['optimum'] for r in bank),
              bad['task'], bad['query'], bad[key], bad['optimum'],
              round(bad[key]/bad['optimum'], 4))
    print('prefix checks id reverse 4 8 16 ordered',
          *(total(a+'_checks') for a in ('id','reverse','chunk4','chunk8','chunk16','ordered')))
    print('dense 4 8 16', *(total('chunk%d_dense' % a) for a in (4,8,16)),
          'head ordered forwards', total('ordered_forwards'))
    print('rounds groups peak', total('waves_rounds'), total('waves_groups'),
          max(r['waves_peak'] for r in bank))
    for policy in ('head', 'p90', 'p15'):
        k = policy+'_restart'
        print('restart', policy, total(k), 'wins', sum(r[k]<r['direct'] for r in bank),
              'losses', sum(r[k]>r['direct'] for r in bank),
              'forwards', total(policy+'_forwards'))


def main():
    with Path(__file__).with_name('prices.csv').open() as f:
        rows = [{k: (v if k in ('task','group') else
                    Fraction(v) if k in ('mean','mean_full') else int(v))
                 for k, v in r.items()} for r in csv.DictReader(f)]
    assert len(rows) == len({(r['task'],r['query']) for r in rows}) == 1560
    first = [r for r in rows if not r['query']]
    summarize(first, 'first')
    for group in ('primary','extra','paired'):
        summarize([r for r in first if r['group']==group], group)
    summarize([r for r in rows if r['query']==14], 'mean')
    summarize(rows, 'all')


if __name__ == '__main__':
    assert __debug__
    main()
