"""Independent synthetic tests for the strict cosine and progressive allocation."""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, combinations_with_replacement, product
from math import isqrt
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'progressive'))
import ledger
import strict
from encoder import encode

G = 1 << 112
assert __debug__ and ledger.G == G


def free(a, d, v, q, n, k):
    """Eliminate the tail by a quadratic test on a positive signed numerator."""
    if not n:
        return None if v else a > 0
    A = a if n > 0 else -a
    t = n*n*q
    if not v:
        diff = k*k*A*A - t*d
        possible = A > 0 and (diff > 0 if n > 0 else diff >= 0)
    else:
        b, c, f = k*k*v - t, 2*t*A, -t*(A*A + d*v)
        disc = c*c - 4*b*f
        possible = (b > 0 or (not b and c > 0) or
                    (b < 0 and c > 0 and (disc > 0 if n > 0 else disc >= 0)))
    return None if possible else n < 0


def no_words():
    count = Counter()
    for q in range(1, 25):
        for d, v in product(range(1, 6), range(q+1)):
            m = isqrt((q-v)*d)
            for a, n in product(range(-m, m+1), range(-3, 4)):
                expected = free(a, d, v, q, n, 4)
                assert strict.decide(a, d, v, q, n, 4) is expected
                count[expected] += 1
    assert strict.decide(1, 1, 1, 16, -1) is True    # limit only
    assert strict.decide(-1, 1, 1, 32, -1) is None  # attained at tail -1
    assert not strict.full(-2, 2, 32, -1) and strict.full(-1, 1, 32, -1)
    assert strict.decide(1, 1, 1, 32) is False
    print('no words', count.total(), 'accept', count[True], 'reject', count[False],
          'continue', count[None])


def one_word():
    rays = [(100, u) for u in range(101)] + [(h, 100) for h in range(1, 100)]
    count = Counter()
    for width in range(1, 7):
        samples = {encode(h*h, u*u, width): (h, u) for h, u in rays}
        assert len(samples) == 1 << width
        for code, (h, u) in samples.items():
            for p, b, n in product((-3, 0, 1, 5), (0, 1, 3), (-3, 0, 3)):
                q = p*p+b*b
                if not q:
                    continue
                value = strict.decide(p*h, h*h, b*b, q, n, 7, width, code)
                count[value] += 1
                for w in (-u, u):
                    z = 7*(p*h+b*w)
                    r = n*n*q*(h*h+w*w)
                    actual = z > isqrt(r) if n >= 0 else -z <= isqrt(r-1)
                    assert strict.full(p*h+b*w, h*h+w*w, q, n, 7) == actual
                    assert value is None or value == actual
    print('126 cells', count.total(), 'signed single-word tests on both orientations',
          count[True]+count[False], 'decided')


def contacts(weights, bounds, start):
    """Enumerate all contact sets with unconstrained interpolation in between."""
    prefix = [0, *accumulate(weights)]
    options = [[None, *dict.fromkeys(pair)] for pair in bounds[:-1]]
    for chosen in product(*options):
        at, y, value, profile = 0, start, 0, []
        for end, mass in enumerate((*chosen, G), 1):
            if mass is None:
                continue
            if mass <= y:
                break
            w = prefix[end] - prefix[at]
            for i in range(at+1, end+1):
                p = F(y*w + (mass-y)*(prefix[i]-prefix[at]), w)
                lo, hi = bounds[i-1]
                if not lo <= p <= hi:
                    break
                profile.append(p)
            else:
                # At a stationary point one tick can change the objective by O(G^-1.5).
                value += isqrt((w*(mass-y)) << 512)
                at, y = end, mass
                continue
            break
        else:
            yield tuple(profile), value


def check_path(weights, bounds, start):
    path = ledger.optimum(weights, bounds, start)
    profile, i, y = [], 0, start
    for w, m in path:
        z = 0
        while z < w:
            z += weights[i]
            i += 1
            profile.append(y + F(m*z, w))
        assert z == w
        y += m
    candidates = dict(contacts(weights, bounds, start))
    value = candidates.pop(tuple(profile))
    # Each scaled root was rounded down by less than one.
    assert all(value > other + len(weights) for other in candidates.values())
    return path


def slopes():
    intervals = list(combinations_with_replacement(range(0, G+1, G//4), 2))
    cases = mixed = 0
    for start, first, weights in product((0, G//4), product(intervals, repeat=3),
                                          ((1, 1, 1, 1), (1, 7, 2, 2), (7, 1, 3, 1))):
        bounds = [*first, (G, G)]
        # A strictly increasing path exists iff each upper beats all earlier lowers.
        if any(hi <= max([start] + [l for l, _ in bounds[:i]])
               for i, (_, hi) in enumerate(bounds)):
            continue
        path = check_path(weights, bounds, start)
        slope = [F(m, w) for w, m in path]
        changes = {a < b for a, b in zip(slope, slope[1:]) if a != b}
        mixed += len(changes) == 2
        cases += 1
    gen = Random(613)
    for _ in range(60):
        centers = sorted(gen.sample(range(1, 256), 5))
        bounds = [(gen.randint(0, c)*G//256, gen.randint(c, 256)*G//256)
                  for c in centers] + [(G, G)]
        check_path([gen.randint(1, 2**30) for _ in bounds], bounds, 0)
    print('four-weight paths', cases, 'with both slope changes', mixed,
          'additional six-weight paths', 60)


def relative(x, j):
    """Exact sign of x minus cos^2(j*pi/16), using radicals for the double angle."""
    if j > 4:
        return -relative(1-x, 8-j)
    b = 2*x - 1
    if j == 0:
        return x-1
    if j == 4 or b < 0:
        return b
    if j == 2:
        return 2*b*b-1
    y = 4*b*b - 2
    return y*abs(y) - (2 if j == 1 else -2)


def symbols(norms, total):
    words = [max(j for j in range(8) if relative(F(d, total), j) <= 0) for d in norms]
    assert words == [encode(d, total-d, 3) for d in norms]
    return words


def prices(a, norms, powers, words, inner):
    bounds = ledger.corridors(words, norms, inner)
    d = norms[-1]
    j = len(norms)-1
    for k, (lo, hi) in enumerate(bounds[:-1]):
        fields = [(w, F(h, d)) for w, h in zip(words, norms)] if not k else [(words[j+k], F(1))]
        lower = min(relative(r*lo/G, w+1) for w, r in fields)
        upper = max(relative(r*hi/G, w) for w, r in fields)
        assert (lower > 0 and upper < 0) if inner else (lower <= 0 and upper >= 0)
    out = []
    for signed in (a, -a):
        start = 0 if signed > 0 else bounds[0][0]
        weights = ([signed**2] if signed > 0 else []) + [d*p for p in powers]
        path = check_path(weights, bounds[int(signed <= 0):], start)
        def rounded(r, up):
            return (1 + isqrt(r-1)) if r and up else isqrt(r)
        value = sum(rounded(w*m, not inner) for w, m in path) - rounded(a*a*start, inner)
        assert value == ledger.price(signed, d, powers, bounds, inner)
        out.append(value)
    return out


def records():
    count = Counter()
    singles = 0
    for head, tail in product((1, 16), product((0, 1, 4), repeat=3)):
        sums = list(accumulate((head, *tail)))
        total = sums[-1]
        words = symbols(sums[:-1], total)
        for j, v, s in product(range(3), ([1, 4, 16], [16, 4, 1]), (-1, 0, 1)):
            norms, powers = sums[:j+1], v[j:]
            d, a, q = sums[j], s*sums[j], sums[j]+sum(powers)
            target = q*d*G
            u, w = prices(a, norms, powers, words, False)
            pos, neg = prices(a, norms, powers, words, True)
            cut = isqrt(target//16)
            if u <= cut:
                expected = False, False
            elif -w > cut:
                expected = True, False
            else:
                expected = None, pos > cut and -neg <= isqrt((target-1)//16)
            result = ledger.decide(a, norms, powers, q, words)
            assert result == expected
            count[result] += 1
            single = strict.decide(a, d, sum(powers), q, 1, 4, 3, words[j])
            for signs in product((-1, 1), repeat=len(powers)):
                dot = a + sum(t*isqrt(p*r) for t, p, r in zip(signs, powers, tail[j:]))
                truth = dot > isqrt(q*total//16)
                assert strict.full(dot, total, q) == truth
                assert result[0] is None or result[0] == truth
                assert single is None or single == truth
                singles += single is not None
    print('records', count.total(), 'accept', count[True, False], 'reject', count[False, False],
          'two witnesses', count[None, True], 'unresolved', count[None, False],
          'single-word decisions checked across completions', singles)


def boundaries():
    assert symbols([1, 65], 65) == [7, 0] and symbols([1, 1], 65) == [7, 7]
    assert not strict.full(8, 65, 1025) and strict.full(256, 65, 1025)
    assert strict.decide(0, 1, 1025, 1025, width=3, code=7) is None
    assert ledger.decide(0, [1], [1, 1024], 1025, [7, 0]) == (False, False)
    norms = [100, 190]
    assert symbols(norms, 199) == [3, 1] and symbols(norms, 206) == [4, 1]
    assert not strict.full(3, 199, 1) and strict.full(4, 206, 1)
    assert strict.decide(0, 190, 1, 1, width=3, code=1) is None
    assert ledger.decide(0, norms, [1], 1, [3, 1]) == (False, False)
    assert ledger.decide(2, [1], [1], 8, [3]) == (None, False)
    assert ledger.decide(2, [1], [1], 8, [4]) == (None, True)
    assert symbols([4, 4], 8) == [4, 4] and symbols([4, 5], 8) == [4, 3]
    assert ledger.decide(-1, [1], [0, 0], 8, [4, 3]) == (None, False)
    total = 2**120
    norms = [total//2, total//2+1]
    assert symbols(norms, total) == [4, 3]
    assert F(1, 2) < F(norms[-1], total) < F(1, 2) + F(1, G)
    args = (0, norms, [1], 1, [4, 3])
    try:
        ledger.certified(*args)
    except AssertionError:
        pass
    else:
        raise AssertionError('expected an empty inner corridor')
    assert ledger.decide(*args) == (None, False)
    print('earlier and later fields, open contact, zero weights and narrow fallback checked')


def integers():
    k = 2**600
    for delta, sign in product((-1, 0, 1), (-1, 1)):
        q = 32*k + delta
        expected = (False if delta >= 0 else None) if sign > 0 else (True if delta > 0 else None)
        assert strict.decide(sign*k, k, k, q, sign) is expected
        assert strict.full(2*sign*k, 2*k, q, sign) is (delta*sign < 0)
        expected = (sign < 0) if delta >= 0 else None
        assert strict.decide(0, k, k, 16*k+delta, sign) is expected
    assert ledger.decide(2*k, [k], [k], 8*k, [3]) == (None, False)
    assert ledger.decide(2*k, [k], [k], 8*k, [4]) == (None, True)
    for stage in [(1, 0, 1, 0, 0), (3, 1, 0, 0, 0), (1, 1, 1, 3, 8), (True, 1, 1, 0, 0)]:
        assert strict.run([stage], lambda: (1, 2), 8) == (False, True, 1)
    print('one-unit perturbations at scale 2^600 and invalid prefix fallback checked')


if __name__ == '__main__':
    no_words()
    one_word()
    slopes()
    records()
    boundaries()
    integers()
