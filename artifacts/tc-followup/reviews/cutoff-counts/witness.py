"""Extend the original exact tests to all stage Grams and reached local gates."""
import sys
from paths import IDS, VIEWS, X, read

sys.path.insert(0, str(X/'cutoff'))
from bank import banks, query, dots
from intervals import decisions, encode
from positive import positive


def main():
    groups = reached = ambiguous = 0
    paths = {(p['group'], p['task']): p for p in read('progressive/paths.json.gz')}
    for group, task, kind, layers, parts, full in banks():
        if kind != 'suffix':
            continue
        positive(parts[0])
        for a, b in zip(parts, parts[1:] + [full]):
            positive([[y-x for x, y in zip(r, s)] for r, s in zip(a, b)])
        groups += layers+1
        calls = paths[group, task]['batch']
        for j, gram in enumerate(parts):
            codes = [encode(gram[i][i], full[i][i]-gram[i][i], 3) for i in IDS]
            for row, view in zip(calls, VIEWS, strict=True):
                q = query(full, view)
                v = q-query(gram, view)
                for i, a in enumerate(dots(gram, view)):
                    if j and not row['local'][j-1] & (1 << i):
                        continue
                    verdict = next(decisions(a, gram[i][i], v, q, 3, codes[i]))
                    assert (verdict == 0) == bool(row['local'][j] & (1 << i))
                    reached += 1
                    ambiguous += verdict == 0
    print(groups, 'strictly positive stage Grams including head and last group')
    print(reached, 'local tests with', ambiguous, 'strict two-sided continuations')


if __name__ == '__main__':
    assert __debug__
    main()
