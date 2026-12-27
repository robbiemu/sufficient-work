"""Change the ellipsoid subroutine only, preserving the paid priority path."""
import csv
import sys
from pathlib import Path

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'entry-direction'))
from report import rows
from replay import banks, SUBSETS, run, aggregates
import reader
from ellipsoid import difference
from extremes import certificate


class Refine:
    def __init__(self, moments):
        self.moments = moments
        self.calls = self.gains = self.uniform = 0

    def __call__(self, s, f, h, depths, gram, dot, energy, t):
        old = difference(s, f, h, depths, gram, dot, energy, t)
        if t is None:
            return old
        j = min(depths[i] for i in f)
        assert h <= j < len(energy)-1
        if j == h:
            return old
        a, b, c = self.moments(s, f, h)
        if certificate(a, b, c, old, True):
            return old
        self.calls += 1
        self.uniform += int(all(depths[i] in (j, len(energy)-1) for i in f))
        coeff = {i: 4 for i in set(s)-set(f)}
        coeff.update({i: -4 for i in set(f)-set(s)})
        fixed = sum(u*v*(gram(i, k, j)-gram(i, k, h))
                    for i, u in coeff.items() for k, v in coeff.items())
        assert fixed >= 0
        new = fixed+difference(s, f, j, depths, gram, dot, energy, t)
        self.gains += int(certificate(a, b, c, new, True))
        return min(old, new)


def main(requests):
    with (X/'ordered-direction'/'prices.csv').open() as f:
        joint = {(r['task'], int(r['request']), r['proxy']): r for r in csv.DictReader(f)}
    old = {(r['task'], r['request'], r['proxy']): r for r in rows() if r['mode'] == 'priority'}
    writer = None
    for group, task, name, l, prefixes, full in banks():
        if name != 'suffix':
            continue
        parts = prefixes+[full]
        moments = aggregates(parts)
        for j in requests:
            for proxy in ('head', 'suffix'):
                original = old[task, j, proxy]
                tool = Refine(moments)
                # The same reader with a local replacement, in this process only.
                assert reader.difference is difference
                try:
                    reader.difference = tool
                    row = run(parts, SUBSETS[j], proxy, 'priority', moments, joint[task, j, proxy])
                finally:
                    reader.difference = difference
                assert row['cost'] <= original['cost'] and row['good'] == original['good']
                assert all(int(i, 16) <= int(k, 16)
                           for i, k in zip(row['depths'], original['depths']))
                assert row['cost'] == original['cost'] or tool.gains
                t = dict(group=group, task=task, request=j, proxy=proxy,
                         prior=original['cost'], retries=tool.calls,
                         uniform=tool.uniform, successes=tool.gains, **row)
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(t), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(t)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main([int(j) for j in sys.argv[1:]] or range(15))
