"""Run python3 -B artifacts/hs-transcripts/average_check.py.

Check the uncapped algebra of average.md at zero tolerance with one flat
unit input, all weight on row zero and peak bound 4. The truncated list
violates (1). This tests neither the asymptotic parameters nor search cost.
"""

from fractions import Fraction as Q
from itertools import product


def walsh(k):
    return [tuple((-1)**((i & j).bit_count() % 2) for j in range(k))
            for i in range(k)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def signs(x, y):
    return tuple(a*b for a, b in zip(x, y))


def mean(values):
    return Q(sum(values), len(values))


def check(table, changes, z):
    # G = rr^T/k, M = (7I + rr^T)/8, P = (8/7)(I - rr^T/(7+k)).
    k, r = len(z), table[0]
    diagonal = [Q(a*a, k) for a in r]
    assert all(x == Q(1, k) <= Q(2, k) for x in diagonal)
    pjj = Q(8, 7)*(1 - Q(1, 7+k))
    assert 1 <= pjj <= Q(4, 3)
    responses, undone, excess = [], [], []
    for e in changes:
        y = signs(e, z)
        t = Q(dot(r, y), 7+k)
        v = tuple(Q(8, 7)*(a - b*t) for a, b in zip(y, r))
        projection = dot(r, v)
        assert all(7*x + b*projection == 8*a for x, b, a in zip(v, r, y))
        assert max(map(abs, v)) <= 4
        assert all(dot(row, x)**2 <= 16*k for row in table for x in (z, v))
        responses.append(v)
        undone.append(signs(e, v))
        excess.append(projection**2/k - dot(diagonal, [x*x for x in v]))

    b = signs(z, map(mean, zip(*undone)))
    squares = [mean([x*x for x in column]) for column in zip(*responses)]
    energy = mean(excess)
    assert all(s >= a*a for a, s in zip(b, squares))
    assert Q(k, 8)*energy == sum(b) - sum(squares) <= sum(a-a*a for a in b)
    if max(abs(2-a) for a in b) <= 1:
        assert min(squares) >= 1 and energy <= 0
    return b, energy, responses


def two_coordinates():
    W = walsh(2)
    z = (1, 1)
    _, first, _ = check(W, W[:1], z)
    b, energy, (u, v) = check(W, W, z)
    assert u == (Q(8, 9),)*2 and v == (Q(8, 7), -Q(8, 7))
    assert first == Q(64, 81) and 2*energy-first == -Q(64, 49)
    assert (u[1]+v[1])/2 < 1  # averaging without undoing fails
    assert b == (Q(64, 63),)*2 and energy < 0
    print(f"k=2 identity excess={first} both mean excess={energy} b={b[0]}")


def truncated_list():
    W = walsh(8)
    changes, h = W[:-1], W[-1]
    columns = list(zip(*changes))
    assert all(dot(x, y) == 8*(i == j) - h[i]*h[j]
               for i, x in enumerate(columns) for j, y in enumerate(columns))
    failures = set()
    for z in product((-1, 1), repeat=8):
        b, energy, _ = check(W, changes, z)
        assert energy < 0
        if max(abs(2-a) for a in b) > 1:
            failures.add(z)
            assert min(b) == Q(104, 105)
        assert (z in failures) == (abs(dot(z, h)) == 6)
        full, _, _ = check(W, W, z)
        assert full == (Q(16, 15),)*8
    assert len(failures) == 16

    # Column flips c conjugate M by diag(c), replacing z by c*z in b.
    # For the same all-positive word, exhibit a passing and a failing table.
    z = W[0]
    c = (-h[0],) + h[1:]
    flipped = [signs(row, c) for row in W]
    assert z not in failures and c in failures
    assert check(flipped, changes, z)[:2] == check(W, changes, c)[:2]
    print(f"k=8 changes=7 correlation=1/7 box failures={len(failures)}/256 "
          "negative mean excess=256/256")
    print(f"k=8 changes=8 box failures=0/256 b={full[0]}")


if __name__ == "__main__":
    two_coordinates()
    truncated_list()
