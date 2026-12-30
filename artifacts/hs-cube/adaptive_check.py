"""One adaptive direction. Run python3 -B artifacts/hs-cube/adaptive_check.py with NumPy 2.

Only fixture construction and display use floating point. Each tested order
n = h² is at most 2^18. All peak tests and length comparisons use integers.
"""

from fractions import Fraction
from math import isqrt, log, sqrt

import numpy as np

from triple_checks import Products, pairs, parity, peak, planted, twisted, walsh


def signed_walsh(q, sigma):
    # q[j] is the Walsh column placed at physical position j.
    inverse = q.argsort()

    def apply(x, tr):
        return sigma * walsh(x)[q] if tr else walsh((sigma*x)[inverse])
    return apply


def adversary(n, length):
    rng = np.random.default_rng(49251)
    q = rng.permutation(n)
    rows = rng.permutation(n)[:length]
    eps = rng.choice([-1, 1], length)
    idx = np.arange(n)
    total = sum(e * parity(i & idx) * parity(p & q)
                for i, (p, e) in enumerate(zip(rows, eps)))
    C = sqrt(2*length*log(8*n*n))
    assert peak(total) <= C
    sigma = np.where(rng.random(n) < (1 + total/C)/2, 1, -1)
    print("list", n, length, "within sufficient range", length <= n/(128*log(8*n*n)**2))
    return signed_walsh(q, sigma), rows


def template(idx):
    return parity(idx & 1) * pairs(idx >> 1)


def clipped(A, y, verify=False):
    """For y = Az return length² after one output clip and one input clip."""
    n, h = A.n, isqrt(A.n)
    small = y.clip(-h, h)
    u = A(small, tr=True)  # residual u/n has normalized image small/h
    v = ((u + h//2) // h).clip(-h, h)  # nearest integer, ties upwards
    image = A(v)
    D = max(h * peak(v), peak(image))
    assert D > 0
    # Return x = h*v/D. The normalized output is image/D.
    length = Fraction(n * int(v @ v), D*D)
    if verify:
        assert n * peak(u)**2 < 2**63
        assert np.array_equal(A(u, check=True), n*small)
        assert int(u @ u) == n * int(small @ small)
        print("residual peaks", Fraction(peak(u), n), Fraction(peak(small), h),
              "boxed peaks", Fraction(h*peak(v), D), Fraction(peak(image), D),
              "length²", length, "fraction", round(float(length/n), 6),
              "check input peak", peak(u))
    return length


def compare(n, apply, rows):
    A = Products("fixed", n, apply)
    peaks, lengths = [], []
    for i, p in enumerate(rows):
        y = A(parity(i & np.arange(n)))
        assert int(abs(y).argmax()) == p and peak(y)**2 > n
        peaks.append(peak(y))
        lengths.append(clipped(A, y))
    print("fixed target indices", *rows)
    print("fixed peaks", *peaks)
    print("best length² by scaling", Fraction(n*n, min(peaks)**2),
          "best after clipping", max(lengths))
    A.report([2*len(rows), len(rows), 0, 0])


def adaptive(A):
    n, h = A.n, isqrt(A.n)
    assert h*h == n <= 2**18
    y = A(np.ones(n, dtype=np.int64))
    p = int(abs(y).argmax())
    a = A.line(p)
    assert np.all(abs(a) == 1)
    b = A(y.clip(-h, h), tr=True)
    scores = a*b
    order = scores.argsort(kind="stable")
    z = np.empty_like(a)
    z[order] = a[order] * template(np.arange(n))
    response = A(z)
    # Consecutive pairs cancel at p. Their score gaps are disjoint.
    assert response[p] == 0 and abs(z @ b) <= np.ptp(scores)
    q = int(abs(response).argmax())
    print(A.name, n, "ordinary input cap", h, "initial index/value", p, y[p],
          "paired index/value", q, response[q])
    length = clipped(A, response, verify=True)
    # Ordinary inputs in call order: 1, e_p, clipped y, z, clipped Az, v.
    # All have peak <= h. The check-only forward input has peak <= n*h.
    A.report([3, 3, 1, 0])
    return length


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for n, length in [(2**18, 2), (2**16, 16)]:
        apply, rows = adversary(n, length)
        compare(n, apply, rows)
        assert adaptive(Products("signed", n, apply)) > n//4

    n = 2**16
    rng = np.random.default_rng(49251)
    mask = pairs(np.arange(256)) < 0
    for name, apply in [
        ("Walsh", lambda x, tr: walsh(x)),
        ("planted", planted(n, rng)),
        ("bent", twisted(1 - 2*np.outer(mask, mask))),
        ("twisted", twisted(rng.choice([-1, 1], (256, 256)))),
    ]:
        assert adaptive(Products(name, n, apply)) >= n//4

    # A constant first row forces equal scores. Put the balanced template
    # itself on row 1 so that the paired response concentrates again.
    for n in (16, 2**16):
        idx = np.arange(n)
        q = 2*(idx//2) + (template(idx) < 0)
        assert np.array_equal(np.sort(q), idx)
        trap = signed_walsh(q, np.ones_like(idx))
        assert adaptive(Products("trap", n, trap)) == 1
