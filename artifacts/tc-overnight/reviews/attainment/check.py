"""Independent rational tests for the scalar product-decoder argument."""
from fractions import Fraction as R
from itertools import product
from math import isqrt


def measure(states, decoded, sizes, local=(True, True, True), cap=None):
    """Check actual word cardinalities and locality on the finite support."""
    assert len(states) == len(decoded)
    for k in range(3):
        field = {row[k] for row in decoded}
        assert len(field) <= sizes[k]
        marginal = {(s[k], row[k]) for s, row in zip(states, decoded)}
        assert (len(marginal) == len({s[k] for s in states})) == local[k]
        if cap is not None:
            assert max(map(abs, field)) <= cap
    return tuple(R(sum((s[0] * s[k] - r[0] * r[k])**2
                       for s, r in zip(states, decoded)), len(states)) for k in (1, 2))


def family(p, h, q):
    base = 2 * q + 1
    X = [4 * base**i for i in range(p - 1)]
    Y = [q * base**i for i in range(h - 1)]
    c = 2 * max(Y)
    states = [(0, q, 0), (1, c, 0), *product(X, Y, range(1, q + 1))]
    n = len(states)
    eta = R(1, 8 * n)
    extra_second = [(4 if x == 1 else x, R(c, 4) if y == c else y, z)
                    for x, y, z in states]
    assert measure(states, extra_second, (p, h, q + 1)) == (0, 0)
    for k in (4, 13):
        delta = R(1, k)
        budget = 2 * delta**2 / n
        assert 0 < budget <= eta and ((budget == eta) == (k == 4))
        extra_weight = [(delta if x == 1 else x, c / delta if y == c else y, max(1, z))
                        for x, y, z in states]
        assert measure(states, extra_weight, (p + 1, h, q)) == (0, budget / 2)
        extra_first = [(delta, 0, 1), *extra_weight[1:]]
        assert measure(states, extra_first, (p, h + 1, q),
                       (True, False, True)) == (0, budget)

        # Smallest integer A satisfying A^2 >= k c max(X) for this budget.
        A0 = 1 + isqrt(k * c * max(X) - 1)
        for A in (A0, 2 * A0):
            scale = R(A, max(X))
            rows = [(R(c, A) if x < 2 else scale*x,
                     A if y == c else y / scale, max(1, z) / scale)
                    for x, y, z in states]
            losses = measure(states, rows, (p, h, q), cap=A)
            assert losses[0] >= min(eta, R(1, n*A**4))
            assert losses[1] <= budget
            assert losses[0] == R(q**2, 2) * losses[1] > 0
            if A == A0:
                small = losses
            else:
                assert tuple(16 * L for L in losses) == small
            d = R(1, max(max(row) for row in states))
            norm = lambda table: [tuple(d*e for e in r) for r in table]
            assert measure(norm(states), norm(rows), (p, h, q), cap=d*A) == tuple(
                d**4 * L for L in losses)
    return n


def two_words(targets, multipliers):
    """Minimize mean (target_i - multiplier_i * center[label_i])^2."""
    n = len(targets)
    scores = []
    for labels in product((0, 1), repeat=n):
        total = R(0)
        for label in (0, 1):
            terms = [(t, m) for t, m, j in zip(targets, multipliers, labels) if j == label]
            num = sum(t*m for t, m in terms)
            den = sum(m*m for _, m in terms)
            center = R(num, den) if den else 0
            total += sum((t - m*center)**2 for t, m in terms)
        scores.append(total / n)
    return min(scores)


def one_bit():
    states = [(0, 2, 0), (1, 4, 0), (4, 2, 1), (4, 2, 2)]
    first = [x*y for x, y, _ in states]
    second = [x*z for x, _, z in states]
    sizes = (2, 2, 2)
    # L1 = 0. Split on a zero weight or a zero first private word.
    local_b = two_words(second, (0, 1, 1, 1))
    joint_b = min(local_b, *(two_words(second, (s, 1, 2, 2)) for s in (1, 2)))
    assert (local_b, joint_b) == (2, R(4, 3))
    local = [(0, 8, 2), (1, 4, 2), (1, 8, 2), (1, 8, 8)]
    joint = [(1, 0, joint_b), (1, 4, joint_b), (2, 4, joint_b), (2, 4, 4)]
    assert measure(states, local, sizes) == (0, local_b)
    assert measure(states, joint, sizes, (True, False, True)) == (0, joint_b)
    print("one bit | minimum L2 at L1 = 0 | local", local_b, "| joint", joint_b)

    # L2 = 0. Split on two nonzero second words or just one.
    local_a = two_words(first, (0, 0, 1, 1))
    joint_a = min(local_a, *(two_words(first, (s, t, 1, 2))
                             for s, t in product((1, 2), repeat=2)))
    assert (local_a, joint_a) == (4, R(10, 3))
    local = [(0, 8, 4), (0, 4, 4), (1, 8, 4), (1, 8, 8)]
    joint = [(1, joint_a, 0), (1, joint_a, 0), (1, 8, 4), (2, joint_a, 4)]
    assert measure(states, local, sizes) == (local_a, 0)
    assert measure(states, joint, sizes, (False, False, True)) == (joint_a, 0)
    print("one bit | minimum L1 at L2 = 0 | local", local_a, "| joint", joint_a)


def positive_edges():
    # One strictly positive target pair (1,1). The last tuple vanishes
    # in probability and its first product diverges as n^2.
    retained = [(0, 0, 0), (1, 1, 0), (2, 0, 1), (0, 1, 1)]
    limits = [(1, 0), (1, 1), (0, 0), (0, 0)]
    for n in (2, 5, 20, 100):
        t = R(1, n)
        eps = t**4
        r = 1 + t
        e = t / (1+n*r)
        before = ([t, n, 0], [n*r, t*r], [t, 0])
        after = ([t, n, e], [n, t], [t, e])
        def predictions(books, indices):
            u, v, w = (book[j] for book, j in zip(books, indices))
            return u*v, u*w
        for ijk, lim in zip(retained, limits):
            orig = predictions(before, ijk)
            new = predictions(after, ijk)
            for a, b, c in zip(orig, new, lim):
                assert abs(a - c) <= t
                assert (b == c if c else 0 < b < 1)
                assert (b-1)**2 <= (c-1)**2
        rare = predictions(before, (1, 0, 0))[0]
        assert eps * (rare-1)**2 == (1 + t - t**2)**2
    print("positive-edge normalization | 4 scales | isolated words and dropped mass")


if __name__ == "__main__":
    cases = [(2, 2, 1), (2, 2, 2), (2, 5, 1), (5, 2, 7),
             (3, 4, 5), (8, 4, 8), (4, 8, 3), (2, 2, 19)]
    print("extra words, cap and scaling |", len(cases), "sizes |",
          sum(family(*case) for case in cases), "states | 2 budgets")
    one_bit()
    positive_edges()
