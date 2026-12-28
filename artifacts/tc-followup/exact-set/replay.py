"""Check all cut prices, online paths and planned cohorts on the retained Grams."""
import csv
from hashlib import sha256
import sys
from pathlib import Path
from scan import front, high, reverse, exact

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'cutoff'))
from bank import IDS, SUBSETS, banks, query, dots


def audit(parts, full, subset):
    q = query(full, subset)
    layers = len(parts)
    energy = [query(p, subset) for p in parts] + [q]
    assert all(a < b for a, b in zip(energy, energy[1:]))
    reports = [list(zip(dots(p, subset), [p[i][i] for i in IDS])) for p in parts+[full]]
    out = {}
    for sign in (1, -1):
        prior = [-1]*64
        def read(i, h):
            assert h == prior[i]+1
            prior[i] = h
            return reports[h][i]
        out[sign] = front(64, 16, energy, read, sign)
        assert out[sign]['depths'] == prior

    # Truth and pointwise prices can be read only after both policies finish.
    s = [exact(*reports[-1][i], i, 1) for i in IDS]
    order = sorted(IDS, key=s.__getitem__, reverse=True)
    f = set(order[:16])
    w, o = s[order[15]], s[order[16]]
    costs = {}
    for sign in (1, -1):
        t = out[sign]
        assert set(t['winners']) == f
        assert t['ordered'] == (order[:16] if sign == 1 else order[16:][::-1])
        prices = []
        for i in IDS:
            chosen = (i in f) == (sign == 1)
            boundary = w if sign == 1 else reverse(o)
            depth = layers
            if not chosen:
                for h in range(layers):
                    if high(*reports[h][i], q-energy[h], i, sign) < boundary:
                        depth = h
                        break
            prices.append(depth)
        assert t['depths'] == prices
        assert sum(prices) == len(t['path'])
        costs[sign] = sum(prices)
    for sign in (1, -1):
        l, u = out[sign]['opposite']
        assert l <= costs[-sign] <= u
    opt = min(costs.values())
    direct = layers*64
    assert 3*costs[1] <= 4*opt and costs[-1] <= 4*opt
    if o[0] >= 0:
        assert opt == costs[1]
    if w[0] <= 0:
        assert opt == costs[-1]
    row = dict(direct=direct, queries=layers, optimal=opt,
               wins_positive=int(w[0]>0), both_positive=int(o[0]>0),
               gap_zero=int(o[0]<=0<=w[0]), equal=int(w[0]==o[0]))
    for sign, label in [(1, 'up'), (-1, 'down')]:
        t = out[sign]
        l, u = t['opposite']
        row.update({label: costs[sign], label+'_full': t['depths'].count(layers),
                    label+'_restart': sum(h*(h+1)//2 for h in t['depths']),
                    label+'_lo': l, label+'_hi': u,
                    label+'_self': int(costs[sign] <= l),
                    label+'_path': sha256(bytes(t['path'])).hexdigest()[:16]})
    row['winner_mask'] = sum(1<<i for i in f)
    return row


def run():
    writer = None
    for group, task, name, layers, parts, full in banks():
        if name != 'suffix':
            continue
        for j, subset in enumerate(SUBSETS):
            fields = dict(group=group, task=task, query=j, layers=layers)
            fields.update(audit(parts, full, subset))
            if not writer:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(fields), lineterminator='\n')
                writer.writeheader()
            writer.writerow(fields)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    run()
