"""Exact controls for the vector simulator and the single-row alternatives."""

from fractions import Fraction as F
from itertools import product
from math import comb, isqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def apply(w, rows):
    return [dot(w, column) for column in zip(*rows, strict=True)]


def simulate():
    # One public coordinate p, four hidden coordinates, all full norms one.
    p = [F(4, 5), F(3, 5), F(12, 13), F(5, 13)]
    d = [p[1], p[0], p[3], p[2]]
    rotation = [[F(a, 2) for a in row] for row in
                [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]]
    hidden = [[a * x for x in row] for a, row in zip(d, rotation, strict=True)]
    full = [[a] + row for a, row in zip(p, hidden, strict=True)]
    gram = [[dot(x, y) for x in full] for y in full]
    assert all(gram[i][i] == 1 for i in range(4))

    def policy(reply):
        first = reply([1, 0, 0, 0])
        second = [1, 1, 0, 0] if first[0] > F(1, 2) else [-1, 1, 0, 0]
        return [first] + [reply(w) for w in
                          [second, [0] * 4, second, [1, -1, 0, 0], [1, 0, 1, 0], [0, -1, 0, 1]]]

    weights, answers, pivots = [], [], []

    def scalar(w):
        # Only the first terms are paid scalar replies. The policy gets
        # hidden coordinates. Public coordinates follow from the weights.
        b = [dot(apply(u, gram), w) - dot(u, p) * dot(w, p) for u in weights + [w]]
        x = []
        for i in pivots:
            j = len(x)
            x.append((b[i] - dot(answers[i][:j], x)) / answers[i][j])
        rem = b[-1] - dot(x, x)
        if rem:
            root = F(isqrt(rem.numerator), isqrt(rem.denominator))
            assert root > 0 and root**2 == rem
            pivots.append(len(answers))
            x.append(root)
        x.extend([0] * (4 - len(x)))
        assert [dot(y, x) for y in answers + [x]] == b
        weights.append(w)
        answers.append(x)
        return x

    transcript = policy(scalar)
    rotated = [apply(row, rotation) for row in hidden]
    assert [[dot(x, y) for x in rotated] for y in rotated] == [
        [dot(x, y) for x in hidden] for y in hidden]
    assert policy(lambda w: apply(w, hidden))[0][0] <= F(1, 2) < transcript[0][0]
    assert policy(lambda w: apply(w, rotated)) == transcript
    assert pivots == [0, 1, 5, 6]
    print("adaptive trajectory reproduced after one rotation, pivot steps 1 2 6 7")


def winners(t):
    scores = [0]
    for j in range(1, 16):
        scores.extend([2 * (t - (2 * j - 1)), 2 * j - t])
    scores.append(t - 31)
    for s in range(1, 32):
        scores.append(scores[-1] + (t - (32 + s)) / 32)
    scores.append(-1024)
    order = sorted(range(64), key=scores.__getitem__, reverse=True)
    assert len(scores) == 64 and scores[order[15]] > scores[order[16]]
    return sorted(order[:16])


def library():
    rho, gap, step = F(4, 5), F(1, 65536), F(1, 512)
    left, right = F(1, 2), F(64)
    a, b = winners(left), winners(right)
    assert left + right < 260 and not set(a).intersection(b)
    alternating = [v for pair in zip(a, b, strict=True) for v in pair]
    outside = sorted(set(range(64)).difference(alternating))
    partner = {}
    for cycle in [alternating, outside]:
        partner.update(zip(cycle, cycle[1:] + cycle[:1], strict=True))
    assert len(partner) == len({frozenset(e) for e in partner.items()}) == 64

    # In T/gamma any two distinct masks use one of 16 local patterns.
    values = (F(-1, 4), F(3, 4))
    high = set()
    for au, av, bu, bv in product(values, repeat=4):
        x, y = 1 + 2 * step * au * av, 1 + 2 * step * bu * bv
        z = rho - gap + step * (au * bv + av * bu)
        assert min(x, y, z) > 0 and max(abs(x - 1), abs(y - 1), abs(z - rho)) < F(1, 320)
        if z**2 >= (rho + gap)**2 * x * y:
            high.add((au, av, bu, bv))
        else:
            assert z**2 <= (rho - gap)**2 * x * y
    for u, v in partner.items():
        assert tuple(values[i in mask] for mask in (a, b) for i in (u, v)) in high
    primes = [x for x in range(2, 312) if all(x % j for j in range(2, isqrt(x) + 1))]
    assert len(primes) == 64
    assert len({0} | {primes[u] * primes[v] for u, v in partner.items()}) == 65
    print("16 local patterns checked, gap", gap, "target flips 64, distinct weighted norms 65")

    errors = [F(64 - q, 128 - q) for q in range(65)]
    for q, err in enumerate(errors):
        assert 64 * err == (64 - q) * (1 - err)
        assert F(comb(63, q), comb(64, q)) * (1 - err) == err
    assert errors[63] == F(1, 65) and errors[60] > F(1, 20) >= errors[61]
    print("65 row caps, error at 63 rows", errors[63], "minimum cap at 5 percent 61")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    simulate()
    library()
