"""Count actual payments and the lower bounds issued by the grouped policy."""
import csv
from pathlib import Path


def main():
    with Path(__file__).with_name('certificate.csv').open() as f:
        rows = [{k:v if k in ('group','task') else int(v) for k,v in r.items()}
                for r in csv.DictReader(f)]
    assert len(rows) == 624 == len({(r['task'],r['width']) for r in rows})
    print('width lower prefix grouping paid self serial matches serial_restart extra_forwards')
    for b in sorted({r['width'] for r in rows}):
        bank = [r for r in rows if r['width']==b]
        assert len(bank) == 104 and all(r['other'] >= r['paid'] for r in bank)
        fields = ['lower','prefix','grouping','paid','self_ok','serial','matches',
                  'serial_restart','extra_forwards']
        for r in bank:
            r['matches'] = int(r['serial']==r['paid'])
            assert r['prefix']+r['grouping']+r['lower']==r['paid']
        print(b, *(sum(r[k] for r in bank) for k in fields))
    for r in rows:
        if r['width']==16 and not r['self_ok']:
            print(r['task'], *(r[k] for k in ['lower','prefix','grouping','paid']))


if __name__ == '__main__':
    assert __debug__
    main()
