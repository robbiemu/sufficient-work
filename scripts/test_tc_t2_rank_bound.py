"""Small, independent checks for the adaptive row-distance rank certificate."""

from fractions import Fraction
import json
from math import isqrt
import unittest
from unittest.mock import patch

import numpy as np

import tc_t2_rank_bound as rank


def exact_two(x, r):
    """Exact Frobenius necessary rank for min(m, d) = 2, independent of Q."""
    rows = x if len(x) == 2 else x.T
    a, b = [[Fraction(float(t)) for t in row] for row in rows]
    aa = sum(t*t for t in a)
    bb = sum(t*t for t in b)
    ab = sum(s*t for s, t in zip(a, b, strict=True))
    limit = sum(int(t)**2 for t in r)
    if aa + bb < limit:
        return 0
    # Both eigenvalues >= limit iff the 2x2 Gram minus limit*I is PSD.
    return 1 + int(aa >= limit and bb >= limit and (aa-limit)*(bb-limit) >= ab**2)


def scalar_replay(data):
    """Recompute the integer tail test from stored Gram summaries."""
    m, d = data['rows'], data['cols']
    p = min(m, d)
    if p == 0:
        return 0
    g, h = data['projection_norm2_upper'], data['divisor']
    terms = [4*g*data['scale']**2*data['radius2'],
             g*data['round_input_count'], h*h*data['round_product_count']]
    budget = sum(terms)
    for i, term in enumerate(terms):
        for other in terms[:i]:
            prod = term*other
            root = isqrt(prod)
            budget += 2*(root + int(root*root != prod))
    diag = data['diagonal']
    if (budget != data['error4_upper'] or len(diag) != p or
            sum(diag) != data['energy'] or diag != sorted(diag, reverse=True)):
        raise ValueError('inconsistent rank summary')
    for k in range(p):
        excess = sum(diag[k:]) - Fraction(budget, 4*h*h)
        loss2 = Fraction(data['offdiag2']*k*(p-k), p)
        if excess < 0 or excess**2 < loss2:
            return k
    return p


class RankChecks(unittest.TestCase):
    def checked(self, x, r):
        data = json.loads(json.dumps(rank.rank_bound(x, r)))
        self.assertEqual(data['lower'], scalar_replay(data))
        return data['lower']

    def test_strict_boundary(self):
        # Distances to the hyperplane orthogonal to (1,1,1,1) all equal 1.
        x = np.eye(4, dtype=np.float32)*2
        r = np.ones(4, dtype=np.int64)
        self.assertEqual(self.checked(x, r), 4)
        self.assertEqual(self.checked(x, r*2), 1)
        self.assertEqual(self.checked(x, r*3), 0)
        # The plane orthogonal to (1,1,1) actually works here, sqrt(3) < 2.
        self.assertEqual(self.checked(np.eye(3, dtype=np.float32)*3, r[:3]*2), 2)
        self.assertEqual(self.checked(x[:0], r[:0]), 0)

    def test_exact_controls(self):
        rng = np.random.default_rng(428)
        for n in range(2, 9):
            for i in range(24):
                x = rng.integers(-32, 33, (2, n)).astype(np.float32)
                x = np.ldexp(x, rng.integers(-6, 4, x.shape))
                if i % 6 == 0:
                    x[0] = -2*x[1]
                if i % 2:
                    x = x.T
                r = rng.integers(1, 17, len(x), dtype=np.int64)
                expected = exact_two(x, r)
                self.assertLessEqual(self.checked(x, r), expected)
                # Same proof must work for a singular, badly scaled proposal.
                with patch.object(np.linalg, 'eigh', return_value=(None, np.ones((2, 2)))):
                    self.assertLessEqual(self.checked(x, r), expected)

    def test_binary32(self):
        bits = [(e << 23) + f for e in range(139) for f in (0, 1, 0x3fffff, 0x7fffff)]
        bits.append(0x45800000)
        x = np.array(bits, np.uint32).view(np.float32)
        x = np.stack([x, -x], axis=1)
        for end in (1, 100, 503, 550, len(x)):
            a, scale, count = rank._quantize(x[:end])
            errors = [abs(Fraction(float(t))*scale-int(z))
                      for t, z in zip(x[:end].flat, a.flat, strict=True)]
            self.assertLessEqual(max(errors), Fraction(1, 2))
            self.assertEqual(count, sum(t != 0 for t in errors))

    def test_reject_malformed(self):
        for value in (4097, -4097, np.inf, np.nan):
            with self.assertRaises(ValueError):
                rank.rank_bound(np.array([[value]], np.float32), np.ones(1, np.int64))
        for radius in (-1, 0, 4097):
            with self.assertRaises(ValueError):
                rank.rank_bound(np.eye(1, dtype=np.float32), np.array([radius], np.int64))


if __name__ == '__main__':
    unittest.main()
