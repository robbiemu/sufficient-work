"""Reference-only replay of lower bounds on already priced requests."""
import csv
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'entry-direction'))
from report import rows
from replay import banks, query, SUBSETS, aggregates
from bounds import check
from conflict import Pair
from rank import Fourth


def main(requests):
    receipts = {(x['task'], x['request'], x['proxy'], x['mode']): x for x in rows()}
    with (X/'entry-local'/'prices.csv').open() as f:
        refined = {(r['task'], int(r['request']), r['proxy']): int(r['cost'])
                   for r in csv.DictReader(f)}
    writer = None
    for group, task, name, l, prefixes, full in banks():
        if name != 'suffix':
            continue
        parts = prefixes+[full]
        moments = aggregates(parts)
        for j in requests:
            subset = SUBSETS[j]
            en = tuple(query(g, subset) for g in parts)
            for proxy in ('head', 'suffix'):
                a, b = (receipts[task, j, proxy, policy] for policy in ('priority', 'breadth'))
                local = refined[task, j, proxy]
                cost = min(local, b['cost'])
                cnt, best, good, probes, book = check(parts, subset, a['start'], en, moments,
                                                       a['forced'], cost)
                assert good == a['good']
                extra = Pair()
                cnt2, better, good2, _, record = check(parts, subset, a['start'], en, moments,
                                                       a['forced'], cost, add=extra)
                assert cnt2 == cnt and good2 == good and better >= best
                lift = Fourth()
                _, ranked, _, _, log = check(parts, subset, a['start'], en, moments,
                                              a['forced'], cost, add=lift)
                row = dict(group=group, task=task, proxy=proxy, query=j, passed=good,
                           single=a['forced'], ready=cnt, lower=best, priority=a['cost'],
                           breadth=b['cost'], local=local, best_seen=cost, paired=better,
                           raised=ranked, combined=max(better, ranked),
                           **probes, **vars(extra),
                           **{'lift_'+k: v for k, v in vars(lift).items()},
                           book=book, pairs=record, fourth=log)
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main([int(j) for j in sys.argv[1:]] or range(15))
