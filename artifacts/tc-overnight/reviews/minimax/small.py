"""Tiny games by exhaustive labeled queues, retaining every insertion history."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial

from check import positions, words


def queues(w):
    return product(permutations(positions(w, 'I')), permutations(positions(w, 'O')))


def order(q, s, t):
    entries = q[0][:s]+q[1][:t]
    return ''.join('I' if value in q[0] else 'O' for value in sorted(entries))


def passes(w, g):
    return w[:w.count('I')].count('O') <= g


def adaptive(prior, cap, g=None):
    # For a signed payoff maximize weighted passing probability. With g fixed,
    # passing is forced on any extendible sample. Minimize that probability.
    scenarios = [(weight, q, ()) for w, weight in prior.items() for q in queues(w)]
    k, n = map(len, scenarios[0][1])

    def solve(pool, seen):
        if len(seen) == cap:
            net = sum(weight for weight, _, _ in pool)
            return max(0, net) if g is None else net*passes(seen, g)
        alternatives = []
        for c, letter in enumerate('IO'):
            index = seen.count(letter)
            if index == (k, n)[c]:
                continue
            children = defaultdict(list)
            for weight, q, ranks in pool:
                rank = q[c][index]
                index_in_order = sum(r < rank for r in ranks)
                children[index_in_order].append((weight, q, ranks+(rank,)))
            alternatives.append(sum(solve(child, seen[:j]+letter+seen[j:])
                                    for j, child in children.items()))
        return max(alternatives) if g is None else min(alternatives)

    return F(solve(scenarios, ''), factorial(k)*factorial(n))


def deletion(prior, cap, g=None):
    """General word recursion via reverse edges, retaining deletion multiplicity."""
    coefficients = Counter()
    for w, weight in prior.items():
        k, n = w.count('I'), w.count('O')
        for idx in combinations(range(k+n), cap):
            v = ''.join(w[i] for i in idx)
            coefficients[v] += F(weight, comb(k, v.count('I'))*comb(n, v.count('O')))
    level = {v: max(0, x) if g is None else x*passes(v, g)
             for v, x in coefficients.items()}
    for _ in range(cap):
        parent = defaultdict(Counter)
        for v, value in level.items():
            for j, c in enumerate(v):
                parent[v[:j]+v[j+1:]][c] += F(value, v.count(c))
        level = {}
        for v, payments in parent.items():
            feasible = [payments[c] for c, limit in zip('IO', (k, n)) if v.count(c) < limit]
            level[v] = max(feasible) if g is None else min(feasible)
    return level['']


def monotonicity():
    # Three of four I versus the only O. Let z count sampled I ahead of O.
    sample = [F(0), F(3, 5), F(2, 5), F(1)]
    full = [sum(sample[a-(omit < a)] for omit in range(4))/4 for a in range(5)]
    assert sample[1] > sample[2] and full == sorted(full)
    print('increasing panel averages despite sample decrease', *full)


def seven():
    good1, good2, bad = 'OOIOIIO', 'OOIOOII', 'OOOIIOI'
    rates, tables = {}, {}
    for w in words(3, 4):
        table = [Counter() for _ in range(4)]
        total = [0, 0, 0]
        for q in queues(w):
            win = q[0][0] < q[1][0]
            outcomes = [order(q, s, 3-s) for s in range(4)]
            for histogram, sample in zip(table, outcomes):
                histogram[sample] += 1
            a = outcomes[1] == 'IOO'
            b, c = outcomes[2] != 'OII', outcomes[2] == 'IOI'
            d, e = (a if win else c), (win or c)
            total[0] += 4*a+b
            total[1] += 31*a+6*b+3*c
            total[2] += 14*a+3*d+3*e
        rates[w] = [F(count, 144*scale) for count, scale in zip(total, (5, 40, 20))]
        tables[w] = table
    opt = [min(p[i] for w, p in rates.items() if passes(w, 2)) for i in range(3)]
    assert all(max(p[i] for w, p in rates.items() if not passes(w, 2)) <= F(1, 20)
               for i in range(3))
    # Check every deterministic acceptance table for each split padded to three.
    for s in range(4):
        outcomes = list(words(s, 3-s))
        for mask in product([0, 1], repeat=len(outcomes)):
            yes = {v for v, bit in zip(outcomes, mask) if bit}
            rate = {w: F(sum(tab[s][v] for v in yes), 144) for w, tab in tables.items()}
            assert 5*rate[good1]+7*rate[good2]-15*rate[bad] <= F(12, 18)
            if all(v.replace('OI', 'IO') in yes for v in yes):  # at most one OI
                assert rate[good2] <= F(1, 18)+F(10, 9)*rate['OOOIIIO']
    prior = {good1: 2, good2: 1, bad: -4}
    cap = adaptive(prior, 3)
    assert cap == deletion(prior, 3) == F(3, 18)
    assert opt == [F(1, 9), F(17, 144), (cap+F(4, 20))/3]
    print('N=7, 35 words, all 144 queues per word', *opt)


def eight():
    fixed, chosen = Counter(), Counter()
    for w in words(4, 4):
        if passes(w, 2):
            continue
        for q in queues(w):
            sample = order(q, 2, 2)
            loss = {s: int(passes(order(q, s, 5-s), 1)) for s in range(1, 5)}
            for s in loss:
                fixed[w, s] += loss[s]
            if sample in ('IOOI', 'OIIO'):
                chosen[w] += 2*loss[3 if sample == 'IOOI' else 2]
            else:
                chosen[w] += loss[2]+loss[3]
    nonadaptive = min(max(F(fixed[w, s], 576) for w in chosen) for s in range(1, 5))
    candidate = F(max(chosen.values()), 2*576)
    prior = {'OIOOIIOI': 1}
    lower = adaptive(prior, 5, 1)
    assert lower == deletion(prior, 5, 1)
    assert len(chosen) == 17 and nonadaptive == F(1, 2) and lower == candidate == F(5, 12)
    print('N=8, 17 bad words, all 576 queues per word', nonadaptive, lower)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    seven()
    eight()
    monotonicity()
