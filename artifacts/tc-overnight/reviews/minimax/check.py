"""Independent checks for minimax.md. Python 3.11, standard library only."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

NI, NO, R, A = 16, 48, 5, F(1, 20)


@cache
def probabilities(m, r, s):
    # Place r marks at random positions in the queue and count hits in the prefix.
    return {x: F(comb(s, x)*comb(m-s, r-x), comb(m, r))
            for x in range(max(0, r+s-m), min(s, r)+1)}


@cache
def above(m, r, s, i):
    return sum((p for x, p in probabilities(m, r, s).items() if x > i), F(0))


def splits(b):
    return [(s, b-s) for s in range(NI+1) if 0 <= b-s <= NO]


def miss(s, t, r, g):
    return 1-above(NI, r, s, g)*above(NO, r, t, g)


def perfect():
    for r in range(1, 7):
        curve = [min((miss(s, t, r, 0), s, t) for s, t in splits(b)) for b in range(65)]
        first = next(b for b, (q, _, _) in enumerate(curve) if q <= A)
        print('perfect', r, first, *curve[first][1:], min(1, A/curve[32][0]))
        assert next(b for b in range(65) if curve[b][0] == 0) == 66-2*r
        if r == R:
            risks = [q for q, _, _ in curve]
    assert risks[30:33] == [F(6697, 131976), F(1683, 39104), F(2791, 78208)]
    # Enumerate two-budget mixtures straddling the target and pure feasible choices.
    points = [(F(64-b), b, b) for b, q in enumerate(risks) if q <= A]
    for i, p in enumerate(risks):
        for j, q in enumerate(risks):
            if p > A > q:
                points.append((64-j+(j-i)*(A-q)/(p-q), i, j))
    assert max(points) == (F(1379022, 40675), 30, 31)
    print('budget 30 coverage', A/risks[30], 'mix savings and budgets', *max(points))
    frozen = [sum(p*q for x, p in probabilities(NI, R, 10).items()
                  for y, q in probabilities(NO, R, 22).items() if x*y <= a)
              for a in range(3)]
    assert frozen == [F(48947, 1231776), F(1189, 25662), F(231263, 2360904)]
    print('frozen risk at areas 0, 1, 2', *frozen)


def visible(x, y):
    return (x, y) if x*y else (0, 0)


def forward(g, u, v, penalty):
    # Work with an absolute-weight prior. At each observation average over its
    # hidden counts, then maximize. No reverse deletion probabilities are used.
    worlds = [(g, R, u), (R, g, v), (R, R, -penalty)]
    future = {}
    for b in range(32, -1, -1):
        layer = {}
        for s, t in splits(b):
            mass, payoff = Counter(), Counter()
            choices = [c for c, possible in enumerate((s < NI, t < NO)) if possible]
            for a, d, coefficient in worlds:
                if coefficient == 0:
                    continue
                for x, p in probabilities(NI, a, s).items():
                    for y, q in probabilities(NO, d, t).items():
                        state = visible(x, y)
                        w = coefficient*p*q
                        mass[state] += abs(w)
                        if b == 32:
                            payoff[state, 0] += w
                            continue
                        for c in choices:
                            remaining, draws = ((a-x, NI-s), (d-y, NO-t))[c]
                            hit = visible(x+1-c, y+c)
                            table = future[s+1-c, t+c]
                            value = remaining*table[hit] if remaining else 0
                            if draws > remaining:
                                value += (draws-remaining)*table[state]
                            payoff[state, c] += abs(w)*value/draws
            layer[s, t] = {z: max(0, *(payoff[z, c] for c in choices))/den
                           for z, den in mass.items()}
        future = layer
    value = future[0, 0][0, 0]*(u+v+penalty)
    return (value+penalty*A)/(u+v)


def thresholds(g):
    # Distribution of first arrival of g+1 marks by consecutive differences.
    def arrival(m):
        return [(s, above(m, R, s, g)-above(m, R, s-1, g)) for s in range(1, m+1)]

    totals = Counter()
    for (s, p), (t, q) in product(arrival(NI), arrival(NO)):
        totals[s+t] += p*q
    necessary = next(b for b in range(65) if sum(totals[i] for i in range(b+1)) >= 1-A)
    sufficient = next(b for b in range(65)
                      if min(miss(s, t, R, g) for s, t in splits(b)) <= A)
    return necessary, sufficient


def imperfect():
    for g, weights, target in [
        (1, (13, 987, 11484), F(320788234133, 445199040000)),
        (2, (19, 981, 7127), F(2642008466533, 6232786560000)),
        (3, (16, 984, 3602), F(2226556649, 9678240000)),
        (4, (0, 1000, 1879), F(16634052811, 148399680000)),
    ]:
        best = (F(1), (), F(1))
        for b in range(33):
            for s, t in splits(b):
                # i or j >= R forces risk 1, so its slope cannot exceed 1.
                for i, j in product(range(min(s, R)), range(min(t, R))):
                    q = 1-above(NI, R, s, i)*above(NO, R, t, j)
                    c = (1-above(NI, g, s, i))*(1-above(NO, g, t, j))
                    best = max(best, (c/q, (s, t, i, j), q))
        ratio, pivot, q = best
        assert q >= A
        bound = forward(g, *weights)
        assert bound == target
        print('misses', g, ratio*A, pivot, bound, 'queue and split caps', *thresholds(g))


def words(k, n):
    for inside in combinations(range(k+n), k):
        yield ''.join('I' if i in inside else 'O' for i in range(k+n))


def positions(w, c):
    return [i for i, x in enumerate(w) if x == c]


def delete(w, *idx):
    return ''.join(c for i, c in enumerate(w) if i not in idx)


def stationary(k, n, head):
    if not k or not n:
        return {'I'*k+'O'*n: F(1)}

    def extend(w):
        return w+'IO' if head else 'IO'+w

    states = list(map(extend, words(k-1, n-1)))
    trans = [Counter(extend(delete(w, i, j))
                     for i in positions(w, 'I') for j in positions(w, 'O')) for w in states]
    # Solve stationarity plus normalization, then check every equation separately.
    rows = [[F(row[w], k*n)-(v == w) for row, v in zip(trans, states)]+[F(0)]
            for w in states[:-1]] + [[F(1)]*(1+len(states))]
    for col in range(len(states)):
        pivot = next(i for i in range(col, len(rows)) if rows[i][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [x/rows[col][col] for x in rows[col]]
        for i, row in enumerate(rows):
            if i != col:
                rows[i] = [x-y*row[col] for x, y in zip(row, rows[col])]
    p = [row[-1] for row in rows]
    assert min(p) >= 0 and sum(p) == 1
    assert all(sum(z*row[w] for z, row in zip(p, trans)) == k*n*prob
               for w, prob in zip(states, p))
    return dict(zip(states, p))


def omissions():
    cases = 0
    for k, n in product(range(1, 7), repeat=2):
        for r in range(1, min(k, n)+1):
            h, t = stationary(k-r, r, True), stationary(r, n-r, False)
            loss_i, loss_o = Counter(), Counter()
            for (prefix, p), (tail, q) in product(h.items(), t.items()):
                w = prefix+tail
                for i, j in product(positions(w, 'I'), positions(w, 'O')):
                    seen = delete(w, i, j)
                    if delete(w, i)[:k-1].count('O') < r:
                        loss_i[seen] += p*q
                    if delete(w, j)[:k].count('O') < r:
                        loss_o[seen] += p*q
            # With one draw left, choose which stratum to omit on each observed word.
            optimum = sum((loss_i & loss_o).values(), F(0))/(k*n)
            assert optimum == F(r, max(k, n))
            cases += 1
    print('stationary one-omission games', cases)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    perfect()
    imperfect()
    omissions()
