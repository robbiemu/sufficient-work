"""Compare the Markdown costs to the individually checked CSV records."""
import csv
from fractions import Fraction
from pathlib import Path

X = Path(__file__).resolve().parents[2]


def load(folder):
    root = X / folder
    with (root / 'prices.csv').open() as f:
        rows = [{k: Fraction(v) for k, v in row.items() if k not in ('task', 'group')
                 and not k.endswith('_path')} | {'group': row['group']} for row in csv.DictReader(f)]
    table = {}
    for line in (root / 'README.md').read_text().splitlines():
        if line.startswith('| '):
            name, *cells = (c.strip() for c in line[1:-1].split('|'))
            if name not in ('Queries', 'Method', 'Screen'):
                assert name not in table
                table[name] = [s.replace(',', '') for s in cells]
    return rows, table


def check():
    rows, printed = load('exact-set')
    bands = {'Primary first': 'primary', 'Extra first': 'extra', 'Paired first': 'paired',
             'All first': None, 'Mean': None, 'All subsets': None}
    for label, group in bands.items():
        batch = [r for r in rows if (group is None or r['group'] == group)
                 and (label == 'All subsets' or r['query'] == (14 if label == 'Mean' else 0))]
        saved = sum(r['up'] < r['direct'] for r in batch)
        costs = [sum(r[z] for r in batch) for z in ('queries', 'direct', 'up', 'up_full', 'up_restart')]
        assert printed.pop(label) == list(map(str, [len(batch), saved, *costs]))
    assert not printed

    rows, printed = load('stream')
    first = [r for r in rows if r['query'] == 0]
    def total(key):
        return sum(r[key] for r in first)
    direct = str(total('direct'))
    assert printed.pop('Direct') == [direct, str(len(first)*64), '0', direct]
    mean, full = (f'{float(total(k)):.3f}' for k in ('mean', 'mean_full'))
    assert printed.pop('Uniform mean') == [mean, full, '—', mean]
    methods = {'ID stream': 'id', 'Reverse stream': 'reverse', 'By head upper key': 'ordered',
               'Top 16 by upper key each round': 'waves',
               **{f'ID chunks of {b}': f'chunk{b}' for b in (4, 8, 16)}}
    for label, tag in methods.items():
        saved = sum(r[tag+'_visits'] < r['direct'] for r in first)
        dense = '—' if tag == 'waves' else str(total(tag+'_dense'))
        assert printed.pop(label) == [str(total(tag+'_visits')), str(total(tag+'_full')), str(saved), dense]
    for name, tag in [('Head only', 'head'), ('First 90% query energy', 'p90'),
                      ('First 15/16 query energy', 'p15')]:
        delta = [r[tag+'_restart'] - r['direct'] for r in first]
        outcome = f'{sum(x < 0 for x in delta)} / {sum(x > 0 for x in delta)}'
        assert printed.pop(name) == [str(total(tag+'_visits')), str(total(tag+'_restart')),
                                     outcome, str(total(tag+'_forwards'))]
    assert not printed
    assert total('id_visits') - total('optimum') == 6573
    assert total('id_checks') == 33079 and total('ordered_forwards') == 13312
    assert (total('waves_rounds'), total('waves_groups'), max(r['waves_peak'] for r in first)) == (3663,5869,6)
    print('All 18 cost rows and the streaming overhead counts agree')


if __name__ == '__main__':
    assert __debug__
    check()
