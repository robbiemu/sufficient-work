"""Reconcile first-request receipts and check the two illustrated decisions."""
import csv
import gzip
import json
import re
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path

X = Path(__file__).resolve().parents[2]
N = range(64)
ALL = (1 << 64) - 1


def evidence():
    root = X.parents[1]
    pins = Path(__file__).with_name('inputs.sha256')
    expected = {root / name: digest for digest, name in
                (line.split(None, 1) for line in pins.read_text().splitlines())}
    overlaps = 0
    for path, digest in expected.items():
        assert sha256(path.read_bytes()).hexdigest() == digest
        if path.name in ('inputs.sha256', 'SHA256SUMS'):
            base = root if path.name == 'inputs.sha256' else path.parent
            for line in path.read_text().splitlines():
                value, name = line.split(None, 1)
                target = (base/name).resolve()
                if target in expected:
                    assert value == expected[target]
                    overlaps += 1
    report = X/'reports/selection-cost.md'
    local = 0
    for link in re.findall(r'\]\(([^)]+)\)', report.read_text()):
        if link.startswith('https://'):
            continue
        name, _, fragment = link.partition('#')
        target = (report.parent/name).resolve()
        assert target in expected
        if fragment:
            assert fragment in [h.lstrip('# ').lower().replace(' ', '-')
                                for h in target.read_text().splitlines() if h.startswith('#')]
        local += 1
    print('pinned inputs', len(expected), 'overlapping digests', overlaps, 'local links', local)


def constants():
    # Substitute the one-exchange miss probabilities into the finite lower bound.
    pairs = [(F(16-s, 16), F(s-13, 48)) for s in range(13, 17)]
    a = min(x+y for x, y in pairs)
    penalty = max(m*max(a-m, 0) for m in map(max, pairs))
    assert F(5, 6)*a-penalty == F(5, 96) > F(1, 20) > F(48-46, 48)
    assert F(64, 48) == F(4, 3)
    assert 1 + 1/(48/F(17, 2) + F(16, 32)) == F(243, 209)
    for length, selected, whole in [(6, 10, 11), (12, 14, 16)]:
        line = (X/'angle-menu/counts.txt').read_text().splitlines()[length].split('|')
        labels = sum(map(int, line[1].split()))
        assert (labels-1).bit_length() == selected
        assert (comb(length+7, 7)-1).bit_length() == whole
    print('risk bounds 5/96 at 61 and 1/24 at 62, factors 4/3 and 243/209, fields 10/14 and 11/16')


def packed(name):
    with gzip.open(X / name) as f:
        return json.load(f)


def index(rows, **where):
    table = {}
    for row in rows:
        if all(row[k] == v for k, v in where.items()):
            key = row['group'], row['task']
            assert key not in table
            table[key] = row
    assert Counter(g for g, _ in table) == dict(primary=64, extra=8, paired=32)
    return table


def receipts(name, **where):
    with (X / name).open() as f:
        rows = index(csv.DictReader(f), **where)
    assert rows.keys() == paths.keys()
    for row in rows.values():
        for k, v in row.items():
            if not k.endswith(('depth', 'depths')) and v.isdecimal():
                row[k] = int(v)
    return rows


def restart(depths, start):
    return sum(sum(range(start, h+1)) for h in depths)


def levels(text):
    assert len(text) == 64
    return [int(x, 16) for x in text]


def illustration(source, joint, approval):
    # Only these two six-layer panels need any component entries.
    data = packed('selection/' + source + '.json.gz')
    assert data['ids'] == list(range(68))
    groups = dict(zip(data['groups'], data['grams'], strict=True))
    def gram(h, i, j):
        i, j = sorted((i, j))
        k = 68*i - i*(i+1)//2 + j
        names = ['head'] + ['final'] * bool(h) + ['embedding'] * (h == 6)
        names += [f'{label}{t}' for t in range(6-h, 6) for label in ('attn', 'mlp')]
        return sum(F(groups[n][k]) for n in names)
    def key(i, h):
        a, d = gram(h, i, 64), gram(h, i, i)
        return F(a * abs(a), d), -i
    Q = gram(6, 64, 64)
    start = next(h for h in range(7) if 10*gram(h, 64, 64) >= 9*Q)
    assert start == joint['start']
    orders = [sorted(N, key=lambda i: key(i, h), reverse=True) for h in (start, 6)]
    s, f = [set(o[:16]) for o in orders]
    assert [sum(1 << i for i in team) for team in (s, f)] == [joint['proxy_set'], joint['actual']]
    if source.startswith('fresh'):
        ranks = [orders[1].index(i) for i in orders[0]]
        assert sum(ranks[i] > ranks[j] for j in N for i in range(j)) == 201
        assert len(s & f) == 14 and approval['cost'] == 384 and not approval['good']
        # Contract both centered vectors directly with the full component sum.
        a, b = [[4*(i in team)-1 for i in N] for team in (s, f)]
        g = [[gram(6, i, j) for j in N] for i in N]
        def dot(x, y):
            return sum(x[i]*y[j]*g[i][j] for i in N for j in N)
        z = dot(a, b)
        assert z > 0
        assert F(7659065, 10**7)**2 < z*z/(dot(a, a)*dot(b, b)) < F(7659075, 10**7)**2
    else:
        depths = levels(approval['depths'])
        paid = sorted((key(i, 6) for i in N if depths[i] == 6), reverse=True)
        assert len(paid) == 16 and len(s & f) == 15 and sum(depths) == 244
        assert paid[-1][0] > Q - gram(min(depths), 64, 64)
        # The strict cut exceeds every tail norm. Only positive dots can enter.
        upper = [(Q-gram(h, 64, 64) + score, tie) for i, h in enumerate(depths)
                 if h < 6 for score, tie in [key(i, h)] if score > 0]
        assert 1 + sum(comb(sum(u > paid[-m] for u in upper), m)
                       for m in range(1, 17)) == approval['cases'] == 77


def audit():
    masks = packed('cutoff/masks.json.gz')
    assert masks['subsets'][0] == [64] and masks['thresholds'][0:3] == [1, -1, 0]
    truth = index(masks['banks'], name='suffix')
    words = index(json.loads((X/'angle-bits/outcomes.json').read_text()), name='suffix', tag='single')
    direct = receipts('exact-set/prices.csv', query='0')
    stream = receipts('stream/prices.csv', query='0')
    bulk = receipts('batches/prices.csv', query='0', width='16')
    cert = receipts('batches/certificate.csv', width='16')
    first = Counter()
    t = Counter()
    for k, row in paths.items():
        group, task = k
        l, p = row['layers'], row['batch'][0]
        b, h = p['d90'], p['eligible'][0]
        y = truth[k]['rows'][0]
        assert b == y['d'] == words[k]['depth'] and b <= h < l
        active = p['plain'][0]
        assert p['plain'][2] == [ALL]*l and active[:h] == [ALL]*h
        assert all(a & z == z for a, z in zip(active, active[1:]))
        assert y['truth'][0] & ~active[-1] == 0 and active[-1] != ALL
        stop = [sum((mask >> i) & 1 for mask in active) for i in N]
        once = h*64 + l*active[h].bit_count()
        first[group] += once - 64*l
        t.update(query=l, prefix=64*b, full=stop.count(l), hits=y['truth'][0].bit_count(),
                 scan=sum(stop), repeat=restart(stop, h), once=once)
        d, s, g, c = direct[k], stream[k], bulk[k], cert[k]
        assert d['direct'] == s['direct'] == g['direct'] == c['direct'] == 64*l
        assert d['both_positive'] and d['up_self'] and d['up'] <= d['up_lo']
        assert d['up'] == d['optimal'] == s['optimum']
        assert c['start'] == h and c['lower'] == g['ideal'] <= c['paid'] == c['serial'] == g['p15']
        assert c['other'] >= c['paid'] and c['self_ok'] == (c['lower'] == c['paid'])
        assert c['serial_restart'] == c['serial'] + h*c['extra_forwards']
        assert g['p15_restart'] == 64*h + l*c['extra_forwards']
        t.update(up=d['up'], saved=d['up'] < 64*l, queue_restart=d['up_restart'],
                 live=s['id_visits'], serial=s['chunk16_dense'], grouped=g['id'],
                 ideal=c['lower'], sorted=c['paid'], tight=c['self_ok'], again=c['serial_restart'],
                 forwards=c['extra_forwards'], finish=g['p15_restart'])
        cost = words[k]['trials']['3']['costs']['tight']
        assert words[k]['passed'] == (cost < 64)
        t.update(zero=group == 'primary' and cost == 0, primary=group == 'primary' and cost < 64,
                 failed=group == 'paired' and cost == 64)
    assert [g for g in first if first[g] > 0] == ['extra'] and first['extra'] == 82
    assert t == dict(query=744, prefix=20608, full=1080, hits=912, scan=28196, repeat=50464,
                     once=37158, up=36929, saved=77, queue_restart=156868, live=43502,
                     serial=47616, grouped=47600, ideal=39072, sorted=39184, tight=100,
                     again=58736, forwards=5168, finish=61824, zero=17, primary=64, failed=4)
    print('first requests', len(paths), 'rows', len(paths)*64, 'direct', 64*t['query'])
    print(' '.join(f'{k} {v}' for k, v in t.items()))
    for tag in ('head', 'suffix'):
        joint = receipts('ordered-direction/prices.csv', request='0', proxy=tag)
        priority = receipts('entry-direction/prices.csv', request='0', proxy=tag, mode='priority')
        refined = receipts('entry-local/prices.csv', request='0', proxy=tag)
        lower = receipts('entry-lower/prices.csv', query='0', proxy=tag)
        a = Counter()
        for k, j in joint.items():
            p, r, u = priority[k], refined[k], lower[k]
            l, b = j['layers'], j['start']
            assert b == (words[k]['depth'] if tag == 'suffix' else 0)
            assert j['actual'] == direct[k]['winner_mask']
            assert (j['actual'] & j['proxy_set']).bit_count() == j['hits'] == p['hits'] == r['hits']
            assert j['good'] == p['good'] == r['good'] == u['passed']
            assert u['combined'] == max(u['paired'], u['raised']) <= r['cost'] == u['local']
            assert r['cost'] <= p['cost'] == u['priority']
            for run in (p, r):
                seq = levels(run['depths'])
                assert run['start'] == b <= min(seq) <= max(seq) <= l
                assert sum(seq) == run['cost'] and restart(seq, b) == run['restart']
                assert bool(run['cases']) == (run['cost'] < 64*l) and run['cases'] <= 256
                assert run['good'] or run['cost'] == u['combined'] == 64*l
            z = levels(j['membership_depth'])
            assert sum(z) == j['membership']
            if tag == 'head':
                assert sum(z) == direct[k]['up'] and restart(z, 0) == direct[k]['up_restart']
            else:
                assert j['good'] == words[k]['passed'] and j['hits'] == words[k]['hits']
                assert z == [max(b, d) for d in levels(joint_head[k]['membership_depth'])]
                q = levels(j['joint_depth'])
                assert j['self_pos'] and sum(q) == j['optimal'] == j['positive']
                assert restart(q, b) == j['restart'] and p['depths'] == r['depths']
                a.update(member=sum(z), member_restart=restart(z, b), joint=sum(q),
                         joint_restart=j['restart'], restart=p['restart'], same=j['hits'] == 16,
                         early=p['cases'] > 0, several=p['cases'] > 1,
                         changed=p['cases'] > 0 and p['hits'] < 16,
                         tight=j['good'] and r['cost'] == u['combined'])
            a.update(good=j['good'], original=p['cost'], refined=r['cost'],
                     paired=u['paired'], combined=u['combined'])
        if tag == 'head':
            joint_head = joint
            assert a == dict(good=8, original=46473, refined=46472, paired=46454, combined=46454)
        else:
            assert a == dict(member=36939, member_restart=121368, joint=37027, joint_restart=121844,
                             restart=120220, same=65, early=76, several=73, changed=23, tight=52,
                             good=100, original=36677, refined=36677, paired=36247, combined=36351)
            for k, name in [(('primary', 'hellaswag4-text'), 'grams/hellaswag4-text'),
                            (('paired', '70-math'), 'fresh/70-math-reference-reference')]:
                illustration(name, joint[k], priority[k])
        print(tag, ' '.join(f'{k} {v}' for k, v in a.items()))
    print('illustrations verified for 77 possible sets and centered cosine rounding to .765907')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    evidence()
    constants()
    paths = index(packed('progressive/paths.json.gz'))
    audit()
