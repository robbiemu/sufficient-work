"""Integer coordinate controls for the entry reader and its hypotheses."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X/'entry-direction'))
from reader import decision, menu
from ellipsoid import limit
from extremes import certificate


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def trial(q, rows, b=0, head=1, wait=False):
    n = len(q)-head
    ids = range(64)
    energies = [dot(q[:h], q[:h]) for h in range(head, len(q)+1)]
    paid = [None]*64

    def read(i, h):
        assert h == (b if paid[i] is None else paid[i]+1)
        paid[i] = h
        v = rows[i][:head+h]
        return dot(v, q[:head+h]), dot(v, v)

    def gram(i, j, h):
        assert min(paid[i], paid[j]) >= h
        return dot(rows[i][:head+h], rows[j][:head+h])

    def sums(s, f, h):
        assert min(paid) >= h
        return moments(s, f, h)

    def moments(s, f, h):
        def center(w):
            return [sum((3 if i in w else -1)*rows[i][k] for i in ids)
                    for k in range(head+h)]
        x, y = center(s), center(f)
        return dot(x, x), dot(y, y), dot(x, y)

    out = decision(b, energies, read, gram, sums, wait=wait)
    assert paid == [int(c, 16) for c in out['depths']]
    assert sum(paid) == out['cost']

    def winners(h):
        def key(i):
            g = rows[i][:head+h]
            a = dot(g, q[:head+h])
            return F(a*abs(a), dot(g, g))
        return sorted(ids, key=key, reverse=True)[:16]

    a, d, c = moments(winners(b), winners(n), n)
    good = c > 0 and 25*c*c >= 16*a*d
    assert not out['cases'] or good
    return out['cost'], out['cases'], good, F(c, a) if a == d and a else None


def guards():
    old = run_path(str(X/'entry-direction-first'/'reader.py'))['decision']

    def rejected(reader, b, en):
        def forbidden(*args):
            raise RuntimeError('read occurred before the guard rejected the input')
        try:
            reader(b, en, forbidden, forbidden, forbidden)
        except AssertionError:
            return
        raise RuntimeError('input was not rejected')

    rows = [(1, 1, 0)]*16+[(-1, -1, 0)]*48
    for b, q, en, price in [(0, (2, 0, 1), (4, 4, 5), 32),
                             (1, (0, 2, 1), (0, 4, 5), 80)]:
        rejected(old, b, en)
        assert trial(q, rows, b) == (price, 1, True, 1)
        print('earlier guard rejected', en, 'revised cost', price)
    for en in [(0, 4, 5), (4, 5, 5), (4, 3, 5)]:
        rejected(decision, 0, en)
    print('undefined proxy, empty tail and energy decrease rejected')


def ties():
    # A single hidden value attains the challenger's best score, sqrt(2).
    for first in (False, True):
        for u in (0, 1, 2):
            rows = [(1, 1, 0)]*16+[(-1, -1, 0)]*47
            rows.insert(0 if first else 16, (1, 0, u))
            assert trial((1, 1, 1), rows, head=2)[:3] == (16, 1+first, True)
            assert trial((1, 1, 1), rows, head=2, wait=True)[:3] == (16+first, 1, True)
    # At the open endpoint a smaller ID cannot help. The sign of a matters.
    winners = [(1, 0, 0)]*16
    losers = [(-1, 0, 0)]*47
    for out in ((0, 1, 0), (-1, 0, 0)):
        assert trial((1, 0, 1), [out]+winners+losers, head=2) == (16, 1, True, 1)
    for u in (0, 1000000):
        cost, cases, passed, _ = trial((1, 0, 1), winners+[(1, 0, u)]+losers, head=2)
        assert (cost, cases, passed) == ((17, 1, True) if not u else (64, 0, False))
        cost, cases, passed, _ = trial((1, 0, 2), winners+[(-1, 0, u)]+losers, head=2)
        assert (cost, cases, passed) == (64, 0, not u)
    print('attained priority ties, open endpoints, threshold equality and strict failure passed')
    keys = [(4, 0, -i) for i in range(16)]+[(5, 0, -i) for i in range(16, 25)]
    assert menu(tuple(range(16)), range(16, 24), keys)[0] == 256
    assert menu(tuple(range(16)), range(16, 25), keys) is None
    print('256 possible sets allowed, 512 deferred')


def mixed():
    # In units of 1/4700 the visible sums are both 8.
    k = 4700
    q = (2, 1, 1)
    rows = [(94, 47, 47)]*15+[(k, 0, 0)]*2+[(-510, 0, 0)]*47
    assert trial(q, rows) == (34, 1, True, 1)
    rows[16:18] = [(k, k, k), (-510, 6815, 6815)]
    assert trial(q, rows) == (128, 0, False, F(7, 9))
    # The enlarged ellipsoid includes an adverse point outside the section.
    d0 = (0, -F(8, 3))
    z = (-F(2, 3), -F(8, 3))
    assert dot(z, z)-sum(z)**2/4 == F(43, 9) < F(16, 3)
    d = tuple(a+b for a, b in zip(d0, z))
    assert dot(d, d) == F(260, 9) > F(4*8**2, 9) == (4*F(4, 3))**2
    print('mixed depth, cosine 7/9 possible at 32, guaranteed pass at 33, reader pays 34')


def one_loser():
    # Only the two challengers are unfinished. The top 15 attain sqrt(5).
    a = 4*(15*F(1, 50)+1)-(15*F(1, 50)+3-46*F(609, 4600))
    offset = 3*15*F(1, 100)-F(67, 60)
    assert a == F(799, 100) and offset == -F(2, 3)
    keys = [(5 if i != 15 else 4, 0, -i) for i in range(18)]
    assert menu(tuple(range(16)), (16, 17), keys)[0] == 3

    def necessary_square(u):
        return 4*u*u+16*a*u/3-a*a

    def score2(u):
        return (2+u)**2/(1+u*u)

    end = F(4, 3)
    assert necessary_square(a/6) == 0 < necessary_square(end) < F(1, 9)
    assert a/6+offset-F(1, 3) > F(1, 4)
    assert end+offset+F(1, 3) == 1
    assert score2(F(1, 4)) > score2(F(1)) > score2(a/6)
    u = F(1333, 1000)
    assert necessary_square(u) > 0 and score2(u+offset) > score2(u) > score2(F(0))
    # Even the exact relaxed gap fails. No rounding error is needed.
    p = int(300*a)**2
    d = limit(800**2, -800, 1, [F(30000)], F(4))
    assert d == 1600**2 and not certificate(p, p, p, d, True)
    print('one free loser per entering set, guaranteed pass, exact free-shift test fails')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    guards()
    ties()
    mixed()
    one_loser()
