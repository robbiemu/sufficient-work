"""First queries, cohort breakdowns, and overlapping subsets."""
import csv
from pathlib import Path
from replay import WIDTHS, LABELS


def report(rows, label):
    print(label, 'width n direct ideal adaptive mixed id cos head p90 p15')
    for b in WIDTHS:
        bank = [r for r in rows if r['width']==b]
        def total(name):
            return sum(r[name] for r in bank)
        def count(test):
            return sum(test(r) for r in bank)
        print(label, b, len(bank), *(total(z) for z in ('direct','ideal','adaptive','mixed')+LABELS))
        for field in ['wins','best','full','restart','calls']:
            methods = LABELS if field in ('restart','calls') else ('adaptive',)+LABELS
            if field == 'wins':
                print(field, *(count(lambda r:r[m]<r['direct']) for m in methods))
            elif field == 'best':
                print(field, *(count(lambda r:r[m]==r['ideal']) for m in methods))
            else:
                print(field, *(total(m+'_'+field) for m in methods))
        gap = max(bank, key=lambda r:r['adaptive']-r['ideal'])
        print('max excess', gap['task'], gap['query'], gap['adaptive'], gap['ideal'],
              'peak mixed', max(r['mixed'] for r in bank))


def main():
    with Path(__file__).with_name('prices.csv').open() as f:
        rows = [{k: v if k in ('group','task') else int(v) for k,v in r.items()}
                for r in csv.DictReader(f)]
    assert len(rows) == len({(r['task'],r['query'],r['width']) for r in rows}) == 9360
    first = [r for r in rows if not r['query']]
    report(first, 'first')
    for label in ('primary','extra','paired'):
        report([r for r in first if r['group']==label], label)
    report([r for r in rows if r['query']==14], 'mean')
    report(rows, 'all')


if __name__ == '__main__':
    assert __debug__
    main()
