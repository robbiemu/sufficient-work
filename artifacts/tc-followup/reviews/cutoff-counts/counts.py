"""Price individual rows and their visited depths. Compare all reported totals."""
from collections import Counter, defaultdict
import re
from paths import IDS, T, VIEWS, WIDTH, X, components, read

V = {'first': [0], 'mean': [14], '2': [0, 14], '15': range(15)}
BANKS = read('cutoff/masks.json.gz')['banks']
SUFFIX = {b['task']: b for b in BANKS if b['name'] == 'suffix'}


def fixed(banks, views, width, policy, t=0):
    bill = Counter()
    for bank in banks:
        l = bank['layers']
        installed = [policy == 'warm']*64
        for view in views:
            row = bank['rows'][view]
            bill['query'] += l*len(VIEWS[view])
            full = 0
            for i in IDS:
                direct = policy == 'cold' and view == 0
                depth = 0 if direct else row['d']
                b = width if installed[i] else 0
                yes = bool(row['truth'][t] & (1 << i))
                bill['rows'] += 1
                bill['positive'] += yes
                bill['direct'] += l
                bill['partial'] += not direct
                bill['projected'] += depth
                bill['restart'] += depth
                if direct or row['amb'][b][t] & (1 << i):
                    bill['acquired'] += not installed[i]
                    installed[i] = True
                    full += 1
                    bill['full'] += 1
                    bill['paid'] += l
                    bill['restart'] += l
                    bill['resume'] += l
                else:
                    bill['yes' if yes else 'no'] += 1
                    bill['resume'] += depth
            bill['early'] += full < 64
            bill['done'] += full == 0
    return bill


def values(bill, keys):
    return [bill[k] for k in keys.split()]


def check_fixed():
    n = 0
    for line in (X/'cutoff/counts.txt').read_text().splitlines():
        items = line.split()
        if items[-1] == 'panels':
            banks = [b for b in BANKS if (b['group'], b['name']) == tuple(items[:2])]
            assert len(banks) == int(items[2])
        elif items[0] == 'query':
            view = int(items[1])
        elif items[0] == 'quarter.':
            continue
        elif '|' in items:
            k, w, policy = items[:3]
            ids = [0] if k == '1' else V[k]
            bill = fixed(banks, ids, list(map(str, WIDTH)).index(w), policy)
            keys = 'rows positive yes no full acquired partial direct projected paid restart resume query'
            assert values(bill, keys) == [int(s) for s in items[3:] if s != '|']
            n += 1
            if (k, w) == ('15', '3'):
                print(banks[0]['group'], banks[0]['name'], policy,
                      *values(bill, 'full acquired resume restart'))
        else:
            for b, s in enumerate(items[2:]):
                w, *counts = s.split('/')
                assert w == str(WIDTH[b])
                bill = fixed(banks, [view], b, 'warm', T.index(int(items[0])))
                assert values(bill, 'positive early done yes no full') == list(map(int, [items[1], *counts]))
                n += 1
    print(n, 'fixed report rows or width groups matched')


def schedule(row, label, t, l):
    eligible = row['eligible'][t]
    masks = row['plain'][t]
    if label == 'full':
        return [], []
    if label in ('local', 'menu'):
        return range(l), row[label]
    if label == '90%':
        return [row['d90']], masks
    if label == 'best':
        # Cheapest single restart bill, ties by shallower depth.
        costs = [sum(j + (l if m & (1 << i) else 0) for i in IDS) for j, m in enumerate(masks)]
        depth = (costs + [64*l]).index(min(*costs, 64*l))
        return ([depth] if depth < l else []), masks
    last = {'first': eligible+1, 'scan': l, 'half': l//2+1}[label]
    return range(eligible, min(l, last)), masks


def price(panel, k, t, method):
    row, l = panel['batch'][k], panel['layers']
    ref = SUFFIX[panel['task']]['rows'][k]['truth'][t]
    checks, active = schedule(row, method, t, l)
    out = Counter(rows=64, direct=64*l, requests=1, positive=ref.bit_count(), query=l*len(VIEWS[k]))
    for i in IDS:
        visits = []
        for j in checks:
            visits.append(j)
            if not active[j] & (1 << i):
                out['yes' if ref & (1 << i) else 'no'] += 1
                break
        else:
            visits.append(l)
            out['full'] += 1
        out['zero'] += visits[-1] == 0
        out['naive'] += min(l, visits[-1]+1)
        out['checks'] += len(visits) - (visits[-1] == l)
        out['resume'] += visits[-1]
        out['restart'] += sum(visits)
    out['early'] = int(out['full'] < 64)
    out['done'] = int(out['full'] == 0)
    assert out['yes'] + out['no'] + out['full'] == 64
    return out


def totals():
    bill, saved = defaultdict(Counter), []
    for panel in read('progressive/paths.json.gz'):
        for k in range(15):
            for t, h in enumerate(T):
                labels = ['full', '90%', 'first', 'best', 'half', 'scan']
                if h == 1:
                    labels += ['local', 'menu']
                charges = {label: price(panel, k, t, label) for label in labels}
                if h == 1:
                    if k == 0:
                        saved.append(charges['scan']['no'])
                    for label in ('local', 'menu'):
                        charges[label+'-cold'] = charges[label if k else 'full']
                for name, b in charges.items():
                    for view, indexes in V.items():
                        if k in indexes:
                            for group in ('total', panel['group']):
                                bill[group, view, h, name].update(b)
    print('first query negative exits per panel', min(saved), 'to', max(saved))
    return bill


def check_progressive(bill):
    n = 0
    for line in (X/'progressive/counts.txt').read_text().splitlines():
        a = line.split()
        if a[1] == 'view':
            g, view = a[0], dict(zip(('0', '14', 'first+mean', 'all15'), V))[a[2]]
            actual = values(bill[g, view, 1, 'full'], 'requests rows direct query')
            assert actual == [int(s) for s in a[3:] if s.isdigit()]
        elif a[0] != 't*4,':
            v = bill[g, view, int(a[0]), a[1]]
            assert values(v, 'early done zero full resume restart checks') == list(map(int, a[2:]))
            n += 1
    for line in (X/'progressive/tables.txt').read_text().splitlines()[1:]:
        a = line.split()
        if 'positive' in a:
            g, view = a[:2]
            assert values(bill[g, view, 1, 'full'], 'requests positive') == [int(a[2]), int(a[4])]
        else:
            v = bill[g, view, 1, a[0]]
            assert values(v, 'early done checks full resume restart yes no query') == list(map(int, a[1:]))
            n += 1
    print(n, 'progressive report and combined rows matched')
    print('view quarter-units policy rows positive early-yes early-no full resume restart checks query')
    for (g, view, h, label), v in bill.items():
        if g == 'total' and (label == 'scan' or (h == 1 and
                (view in ('first', '15') or label in ('full', 'menu-cold')))):
            if view in ('first', 'mean') and label.endswith('-cold'):
                continue
            print(view, h, label, *values(v, 'rows positive yes no full resume restart checks query'))
    v = bill['total', 'first', 1, 'scan']
    print('first quarter scan early panels, all settled, visits without skipping', *values(v, 'early done naive'))
    print('all proper three-bit fields, total bits', 3*v['direct'])


def table_rows(source):
    for line in (X/source/'README.md').read_text().splitlines():
        if line.startswith('| '):
            cells = line.split('|')
            if cells[2].strip()[0].isdigit():
                yield cells[1].strip(), [int(s.replace(',', '')) for s in re.findall(
                    r'[0-9][0-9,]*', '|'.join(cells[2:]))]


def check_readmes(bill):
    expected, repeated, mismatches = [], [], []
    for group, kind in [('primary', 'suffix'), ('extra', 'suffix'),
                        ('paired', 'suffix'), ('paired', 'all')]:
        banks = [b for b in BANKS if (b['group'], b['name']) == (group, kind)]
        for k in (0, 14):
            base, code, exact = [fixed(banks, [k], i, 'warm') for i in (0, 3, 6)]
            expected.append([base['rows'], base['positive'], base['rows']-base['full'],
                             code['yes'], code['no'], code['full'], exact['rows']-exact['full']])
        warm, cold, lazy = [fixed(banks, V['15'], 3, p) for p in ('warm', 'cold', 'lazy')]
        repeated.append([warm['rows'], warm['full'], cold['full'], lazy['full'],
                         warm['direct'], cold['restart'], lazy['restart']])
    for name, target in [('cutoff', expected + repeated), ('progressive', [])]:
        if name == 'progressive':
            for group in ('primary', 'extra', 'paired', 'total'):
                b = bill[group, 'first', 1, 'scan']
                target.append(values(b, 'early requests full rows positive resume direct'))
            for label in ('full', '90%', 'first', 'best', 'half', 'scan', 'local', 'menu'):
                target.append(values(bill['total', 'first', 1, label], 'early full resume restart checks'))
            for label in ('full', 'first', 'scan', 'local', 'menu', 'menu-cold'):
                target.append(values(bill['total', '15', 1, label], 'full resume restart yes no'))
        for (label, numbers), wanted in zip(table_rows(name), target, strict=True):
            if numbers != wanted:
                mismatches.append((name, label, numbers, wanted))
        print(name, len(target), 'README rows checked')
    assert not mismatches, mismatches


def regressions():
    paid = [fixed([b for b in BANKS if b['name'] == 'all' and b['layers'] == l],
                  V['15'], 3, 'lazy')['full'] for l in (6, 12)]
    assert paid == [3397, 6332] and 276480 + 6*paid[0] + 12*paid[1] == 372846
    ties = []
    for panel in read('progressive/paths.json.gz'):
        l, row = panel['layers'], panel['batch'][0]
        charges = [64*d + l*m.bit_count() for d, m in enumerate(row['plain'][0])] + [64*l]
        if min(charges) == 64*l:
            assert charges[0] == 64*l < min(charges[1:-1])
            assert schedule(row, 'best', 0, l)[0] == [0]
            ties.append(panel['task'])
        if panel['task'] == 'openbook5-letter':
            assert charges == [384, 448, 386, 426, 484, 542, 384]
    assert len(ties) == 10
    print('deferred key lines at 6 and 12 blocks', *paid)
    print('depth zero tied direct on', *ties)
    g = components('openbook5-letter', 6, 'grams/openbook5-letter.json.gz', False)
    q = g[-1][64, 64]
    for j in (1, 2):
        a, d, v = g[j][2, 64], g[j][2, 2], q-g[j][64, 64]
        score = 16*(max(a, 0)**2 + v*d)
        assert (score <= q*d) == (j == 2)
        print('openbook5-letter ID 2 depth', j, 'test ratio', round(score/(q*d), 6))


if __name__ == '__main__':
    assert __debug__
    print('fifteen quarter requests, three bits, full acquired resume restart')
    check_fixed()
    charges = totals()
    check_progressive(charges)
    regressions()
    check_readmes(charges)
