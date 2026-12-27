"""Integer count and small all-mask controls for the choice-only lower bound."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X/'reviews'/'price'))
from counts import alphabet, neutral_interval


def coefficients(m, h):
    return sum(comb(h, a)*comb(m-h, b)*min(a, b) for a in range(h+1)
               for b in range(m-h+1) if (a+b) % 2 == 0)


def lower(m, n=76):
    M, A = alphabet(F(1, 16)), neutral_interval()
    assert M == 12353460320426604198960924983296 and M % 4 == 0
    assert A == 13430784483056822902472568733696
    k, L, unit = n-m, 1 << (m-1), 4
    b = unit*(2*m+2)
    c, largest = b+unit, 1+k*(m//2)
    N = M-2-(k-1)*c-(m-1)*largest
    loss = F(comb(L, 2)*(2*b+1)*n*largest, N)
    prices = prod(1+min(h, m-h)+F((k-1)*coefficients(m, h), L) for h in range(1, m))
    answer = A*N**n * L**(k-1) * (1-loss)/prices
    return answer, loss


def patterns(m):
    out = []
    for size in range(0, m+1, 2):
        for items in combinations(range(m), size):
            a, b = items[:size//2], items[size//2:]
            line = tuple(min(sum(i < h for i in items), sum(i >= h for i in items))
                         for h in range(1, m))
            out.append((a, b, line))
    assert len(set(x[2] for x in out)) == len(out) == 1 << (m-1)
    for h in range(1, m):
        assert coefficients(m, h) == sum(x[2][h-1] for x in out)
    return out


def masks(prices, gains):
    n = len(prices)
    return [(sum(prices[i] for i in a), sum(gains[i] for i in a), a)
            for j in range(n+1) for a in combinations(range(n), j)]


def win(table, budget):
    best = max(a for p, a, _ in table if p <= budget)
    return [m for p, a, m in table if p <= budget and a == best]


def small():
    m, k, unit = 4, 3, 4
    x = (100001, 100382, 101703, 106784)
    v = tuple(90001+a//unit for a in x)
    items = patterns(m)
    def delta(values, u):
        return sum(values[j]-values[i] for i, j in zip(*u[:2]))
    D = [delta(x, u) for u in items]
    d = [delta(v, u) for u in items]
    S = sum(x[-i-1]-x[i] for i in range(m//2))
    b = unit*(2*m+2)
    c = b+unit
    assert min(abs(j-i) for i, j in combinations(D, 2)) > b
    assert min(abs(j-i) for i, j in combinations(d, 2)) > 1
    ref = [tuple(i for i in range(m) if mask >> i & 1) for mask in range(1 << m)]
    rep = {}
    for a in ref:
        q = len(a)
        deficit = sum(x[m-q:])-sum(x[j] for j in a)
        assert deficit in D
        rep[deficit] = a
    assert len(rep) == len(D)
    checks = 0
    log = set()
    padding = 1 << 24
    for word in product(range(len(D)), repeat=k-1):
        for fixed in (0, 1):
            p, g = [11], [0]
            for j in word:
                p.append(p[-1]+(max(D) if fixed else D[j])+c)
                g.append(g[-1]+d[j]+1)
            assert x[0]-p[-1] >= 1+S and 2*g[-1] < v[0]
            table = masks([t+padding for t in p+list(x)], [t+padding for t in g+list(v)])
            answers = []
            for i, j in enumerate(word, 1):
                for test, gap in enumerate(D):
                    if gap > p[i]-p[i-1]-c:
                        continue
                    a = rep[gap]
                    budget = p[i]+sum(x[h] for h in a)+(1+len(a))*padding
                    winning = win(table, budget)
                    current = d[j]+1 > d[test]
                    expected = (i if current else i-1,)+tuple(
                        k+h for h in (a if current else range(m-len(a), m)))
                    assert winning == [expected]
                    answers.append(current)
                    checks += 1
            if fixed:
                log.add(tuple(answers))
    assert len(log) == len(D)**(k-1)
    print('four references, three cheap tiles, distinct common-price responses',
          len(log), 'unique optimal masks checked', checks)


def main():
    bound, lost = lower(34)
    assert 0 < lost < F(1, 10000)
    assert 2**9067 < bound < 2**9068
    print('loss fraction in billionths, rounded up', -(-lost*10**9//1))
    print('bound / 2^9067 in millionths, rounded down', bound*10**6//2**9067)
    print('necessary bits', 9068)
    for m in range(2, 13):
        patterns(m)
    print('distinct gap vectors and coefficient sums through 12 references')
    small()
    for g, expected in [(1, [(0, 3)]), (11, [(1, 2)]), (10, [(0, 3), (1, 2)])]:
        a = win(masks([10000, 10100, 10300, 10340],
                      [10000, 10000+g, 10200, 10210]), 20400)
        assert a == expected
        print('cheap increment', g, 'zero-based optimal sets', a)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main()
