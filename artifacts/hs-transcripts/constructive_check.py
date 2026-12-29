"""Run python3 -B artifacts/hs-transcripts/constructive_check.py (Python 3.10+).

Exact finite identities from indicator.md, retry.md and inertia.md. The last
fixture uses synthetic scores. No selector, full walk or cost claim is tested.
"""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def chi(p, j):
    return (-1)**((p & j).bit_count() % 2)


def walsh(i, n, block=1):
    """Pack a Walsh row, one bit per minus sign, repeating each sign block times."""
    row, width = 0, block
    for k in range(n.bit_length()-1):
        right = row ^ ((1 << width)-1) if i & (1 << k) else row
        row |= right << width
        width *= 2
    return row


bank = ((1, -2, 3, 0), (-256, 5, -13, 7))
selected = ({0}, {1, 3})
d = 4


def terms(pairs):
    for i, x in enumerate(bank):
        bits = [{j for j, t in enumerate(x) if abs(t) & (1 << k)}
                for k in range((d**4).bit_length())]
        for (k, a), (l, b) in product(enumerate(bits), repeat=2):
            u, v, c = a-b, b-a, a & b
            w = 1 << (k+l)
            for left, right in ((u, v), (u, c), (c, v), (c, c)):
                if not pairs:
                    yield i, (left, right), w, False
                elif left == right:
                    yield i, (left,), 2*w, False
                else:
                    yield i, (left | right,), w, False
                    yield i, (left,), w, True
                    yield i, (right,), w, True


def quarter(pairs):
    groups = list(terms(pairs))
    size = 2 if pairs else 4
    R = 1 << (size*len(groups)-1).bit_length()
    D = R*d
    groups += [(0, (set(),)*(size//2), 0, False)]*(R//size-len(groups))
    # In each row put the r=0 block first, then all even and odd Walsh
    # columns respectively, then the remaining r blocks. Use the first D/2.
    active = (1 << (D//2))-1
    tile = ((1 << D)-1)//((1 << d)-1)
    # Different deterministic filler patterns. The support check below
    # also guarantees cancellation for every other choice of filler.
    masks = [s | ((active//(5+s) >> d) << d) for s in range(1 << d)]
    signs = [[-1 if s & (1 << j) else 1 for j in range(d)] for s in masks]
    excess = [0]*len(signs)
    diagonal = 0
    reference = None
    for p, e in product(range(d), range(2)):
        for g, (i, sets, w, complement) in enumerate(groups):
            weight = w if not e and ((p in selected[i]) != complement) else 0
            x = bank[i]
            values, supports = [], []
            for t, subset in enumerate(sets):
                rows = []
                for b in range(2):
                    a = size*g+2*t+b
                    label = p*R+a
                    base = sum(1 << j for j in range(d)
                               if chi(p, j)*((-1)**(b+(x[j] < 0)) if j in subset else 1) < 0)
                    left = base*tile ^ walsh(a, R, d)
                    even = walsh(label >> 1, D//2)
                    odd = even ^ (active if label % 2 else 0)
                    right = (even | (odd << (D//2))) ^ (((1 << D)-1)*e)
                    row = (left % (1 << d)) | (right << d) | ((left >> d) << (D+d))
                    # Spot-check full row orthogonality against row zero.
                    if reference is None:
                        reference = row
                    if label or e:
                        assert (reference ^ row).bit_count() == D
                    rows.append(row & active)
                first, second = rows
                support = first ^ second
                assert support == sum(1 << j for j in subset)  # includes filler cancellation
                supports.append(support)
                # Half the difference of the two actual quarter outputs.
                y = [(second ^ s).bit_count() - (first ^ s).bit_count() for s in masks]
                assert y == [sum(chi(p, j)*(-1 if x[j] < 0 else 1)*s[j]
                                 for j in subset) for s in signs]
                values.append(y)
            overlap = supports[0] & supports[-1]
            assert not overlap or supports[0] == supports[-1] == overlap
            h = overlap.bit_count()
            diagonal += weight*h
            for k, (a, b) in enumerate(zip(values[0], values[-1])):
                excess[k] += weight*(a*b-h)
    direct = [sum(sum(chi(p, j)*x[j]*s[j] for j in range(d))**2 - sum(t*t for t in x)
                  for i, x in enumerate(bank) for p in selected[i]) for s in signs]
    if not pairs:
        assert diagonal == sum(len(P)*sum(t*t for t in x) for x, P in zip(bank, selected))
    assert (min(direct), max(direct)) == (-5498, 5486)
    assert excess == [(2 if pairs else 1)*v for v in direct]
    print(f"order={2*D} quarter={D//2} group={size} masks={len(signs)} "
          f"centered subtotal factor={2 if pairs else 1}")


def planes():
    # d=32, five disjoint cosets. Clear the common (1-4h²)² t²/C²
    # in W*a_j*a_l and cancel the two factors. Both the numerator and
    # normalizer have degree <=4 in 2ht, so five rational points suffice.
    for start in range(0, 20, 4):
        S = range(start, start+4)
        rows = [[sigma*chi(p, j) for j in S] for p, sigma in product(range(32), (-1, 1))]
        for z, n in product(product((-1, 1), repeat=4), range(-2, 3)):
            mass, gram = 0, dict.fromkeys(combinations(range(4), 2), 0)
            for row in rows:
                factors = [4+n*r*s for r, s in zip(row, z)]  # 2ht = n/4
                W = prod(factors)
                mass += W
                for j, k in gram:
                    gram[j, k] += row[j]*row[k]*(W//(factors[j]*factors[k]))
            assert mass == len(rows)*(4**4+n**4*prod(z))
            for (j, k), value in gram.items():
                assert value == len(rows)*n**2*prod(z)*z[j]*z[k]
    print("d=32 disjoint planes=5 local masks=16 interpolation points=5")


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def retries():
    # Q is two parity blocks of (11'-I)/32. Taking L=(11'-I)/32
    # globally gives shifted index one and E_JJ=0 on either parity.
    eps = Fraction(1, 4)
    theta = eps/32
    Q = [[Fraction(j != k and j%2 == k%2, 32) for k in range(8)] for j in range(8)]

    def trial(J, second):
        reports = []
        for v in ([1]*len(J), second):
            if reports:
                scale = dot(v, learned)/dot(learned, learned)
                v = [a-scale*b for a, b in zip(v, learned)]
                assert dot(v, learned) == 0
            learned = [sum(Q[j][k]*a for k, a in zip(J, v))-theta*b for j, b in zip(J, v)]
            reports.append((dot(v, learned), v))
            if reports[-1][0] <= 0:
                break
        return min(reports)

    full, _ = trial(range(8), [1, -1]*4)
    assert full == Fraction(11, 16) > eps/8
    directions, total = [], 0
    for parity in (0, 1):
        J = range(parity, 8, 2)
        score, v = trial(J, [1, 1, 1, -1 if parity else 1])
        assert score == (-Fraction(15, 128) if parity else 0)
        total += score
        direction = [0]*8
        for j, a in zip(J, v):
            direction[j] = 2*a
            if abs(a) < Fraction(1, 2):
                directions.append([int(j == k) for k in range(8)])
        directions.append(direction)
    assert len(directions) == 6 and total <= eps/8
    # Rescaling by sqrt(list length) cancels averaging.
    assert all(dot(col, col) >= 1 for col in zip(*directions))
    assert sum(dot(v, [dot(row, v) for row in Q]) for v in directions) < 2*eps
    print(f"synthetic R=1 full failed, partition passed, directions={len(directions)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    quarter(False)
    quarter(True)
    planes()
    retries()
