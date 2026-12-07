"""Exact 4-row test with two heads, a pool pivot, and rejection effects."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

M = 8
root, left, right = (0, 1, 2, 3), (0, 1), (2, 3)
tree = {root: (left, right), left: ((0,), (1,)), right: ((2,), (3,))}
leaf = [left, left, right, right]
# Scores are the logarithms of given integers, with common actual pivot log 8.
window = [8, 4]
w = [(2, 1), (1, 2), (1, 1), (3, 8)]
cap = {root: (4, 9), left: (3, 3), right: (3, 9)}
kappa = F(3, 2)
K = sum(any(kappa*y >= M for y in wi) for wi in w)


def pivots():
    probes, expanded = set(), set()
    for h in range(2):
        c = window[h]
        queue = [root]
        while queue:
            r = max(queue, key=lambda r: (cap[r][h], -len(r)))
            queue.remove(r)
            if cap[r][h] <= c:
                break
            expanded.add(r)
            if r == root:
                queue.extend(tree[r])
            else:
                probes.update(r)
                c = max(c, max(w[i][h] for i in r))
        assert c == M
    assert len(probes) <= 2*K
    assert all(sum(len(r) == m for r in expanded) <= K for m in (2, 4))
    return probes, expanded


def cutoff(bounds, history):
    return min(M, max(bounds[h] * 2**j for h, j, _ in history))


def schedule(fetch):
    history = []
    done = [False, False]
    for j in range(3):
        for h in range(2):
            if done[h]:
                continue
            rows = fetch(h, j)
            history.append((h, j, tuple(sorted(rows))))
            # A sample-only schedule with cross-head dependence.
            done[h] = 0 in rows or len(rows) >= h + 2 or (len(rows) > 0 and done[1-h])
    return tuple(history)


def dense(z, excluded=()):
    return schedule(lambda h, j: {i for i in root if i not in excluded and z[i] <= w[i][h]*2**j})


def tape_mass(z):
    # Complete all conditional draws, even those the lazy traversal can defer.
    def q(r):
        u = min(z[i] for i in r)
        return (M-u+1)**len(r) - (M-u)**len(r)

    return F(q(root), M**len(root))*prod(F(q(a)*q(b), q(r)) for r, (a,b) in tree.items())


def lazy(z):
    minima = {root: min(z)}
    cand, trigger = set(), set()

    def fetch(h, j):
        rows = set()
        todo = [root]
        while todo:
            r = todo.pop()
            envelope = cap[r] if len(r) > 1 else cap[leaf[r[0]]]
            if minima[r] > envelope[h]*2**j:
                continue
            if len(r) > 1:
                trigger.add(r)
                for c in tree[r]:
                    minima.setdefault(c, min(z[i] for i in c))
                    todo.append(c)
            else:
                i, = r
                cand.add(i)
                if minima[r] <= w[i][h]*2**j:
                    rows.add(i)
        return rows
    hist = schedule(fetch)
    return hist, cand, trigger


def run():
    probes, expanded = pivots()
    observed, expected, totals = Counter(), Counter(), Counter()
    for z in product(range(1, M+1), repeat=4):
        assert tape_mass(z) == F(1, M**4)
        hist, cand, trigger = lazy(z)
        assert hist == dense(z)
        S = {i for h, j, hits in hist for i in hits}
        assert S <= cand
        totals.update({'union':len(S), 'false':len(cand-S), 'probe':len(cand|probes)})
        for r in cap:
            minus = dense(z,r)
            p = [F(cutoff(w[i], minus),M) for i in r]
            e = F(cutoff(cap[r],minus),M)
            expected[r,'hit'] += 1-prod(1-a for a in p)
            expected[r,'trigger'] += 1-(1-e)**len(r)
            observed[r,'hit'] += bool(S.intersection(r))
            observed[r,'trigger'] += r in trigger
        for i in root:
            minus = dense(z,(i,))
            expected[i,'false'] += F(cutoff(cap[leaf[i]],minus)-cutoff(w[i],minus),M)
            observed[i,'false'] += i in cand-S
    assert observed == expected
    s = F(totals['union'], M**4)
    assert K <= kappa*s
    assert s+F(totals['false'],M**4) <= kappa*3*s
    for m in [2,4]:
        split = sum(F(observed[r,'trigger'],M**4) for r in cap if len(r)==m)
        assert split <= min(4//m,kappa*m*s)
    print(f"{M**4} tapes, K={K}, pivot probes={sorted(probes)}, {len(observed)} identities")
    for label, n in totals.items():
        print(label, F(n, M**4))

    # Invalid use of the shadow law. Request level one only on a
    # rejected candidate at zero, with first cutoffs w=1/4, b=1/2.
    hit = shadow = 0
    for z in range(1, 5):
        hit += z <= 1 or (1 < z <= 2 and z <= 2)
        shadow += F(2 if z <= 2 else 1, 4)
    assert F(hit,4) == F(1,2) and shadow/4 == F(3,8)
    print('with rejection-dependent decisions, true and shadow', F(hit,4), shadow/4)


if __name__ == '__main__':
    run()
