"""Circle labels by exact exponent arithmetic. No floating-point trigonometry."""
from collections import Counter
from fractions import Fraction as Q
from math import gcd

from check_forced_budgets import power, invcols, mm, transpose, dot


def odd_at_least(n):
    return n+(n % 2 == 0)


def label_test(s, t):
    n = 6*t+4
    r = odd_at_least(s+1)
    q = power(n*r)
    width = odd_at_least((q+r-1)//r)
    k = width*r
    p = power(2*t+1)
    assert k % 2 and k >= q >= p and width >= n
    assert 16*k > 3*q and 2*q*q+2 < 4*q*q
    labels = [[j+width*z for z in range(r)] for j in range(n)]
    padding = q-n*r
    unused = sorted(set(range(k))-set().union(*map(set, labels)))
    all_labels = [a for group in labels for a in group]+unused[:padding]
    assert len(all_labels) == len(set(all_labels)) == q
    # Separation from both zero and pi for each possible nonzero difference.
    assert all((2*z) % k != 0 for z in range(1, k))
    # A real coordinate monomial of degree d expands into exponents -d,-d+2,...,d.
    # At each nonzero frequency the phase multiset is a complete polygon,
    # repeated gcd(r,abs(frequency)) times. Its exact sum is zero.
    count = 0
    for a in labels[:2*t]:
        for freq in range(-s, s+1):
            phases = Counter((freq*(v-a[0])) % k for v in a)
            g = gcd(freq, r)
            assert phases == Counter({j*width*g: g for j in range(r//g)})
            assert (len(phases) == 1) == (freq == 0)
            count += 1
    assert padding+1 <= q and n*r <= q
    return count


def test_orientations(angles):
    t = len(angles)
    n = 6*t+4
    out = set()
    tested = 0
    for mask in range(1 << t):
        holes = []
        for i, (c, s) in enumerate(angles):
            bad = 0
            for sign in (-1, 1):
                w = (s, sign*c)
                second = (1, s)
                first_list = []
                for j, (a, b) in enumerate(angles):
                    negative = (a, -b) if mask >> j & 1 else (b, a)
                    assert sorted([negative, (b, a) if mask >> j & 1 else (a, -b)]) == sorted([(a, -b), (b, a)])
                    first_list.extend([dot((a, b), w), dot(negative, w)])
                if not all(first_list):
                    bad += 1
                for v in first_list:
                    first = (0, v if v else Q(1, 59))
                    assert mm(invcols(first, second), transpose((first, second))) == ((1, 0), (0, 1), (0, 0))
                tested += 1
            if bad == 2:
                holes.append(i)
            # At the tied price the dual value is independent of this orientation.
            budget = c*c/2
            assert (2*t+2-2*budget)/(2*n)+budget/n == Q(t+1, n)
        assert holes == [i for i in range(t) if mask >> i & 1]
        out.add(tuple(holes))
    assert len(out) == 2**t
    return len(out), tested


def check():
    frequencies = 0
    for t in (1, 2, 4):
        for order in range(1, 31):
            frequencies += label_test(order, t)
    angles = [(Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)),
              (Q(5, 13), Q(12, 13)), (Q(7, 25), Q(24, 25))]
    assert all(c*c+s*s == 1 for c, s in angles)
    subsets, cases = test_orientations(angles)
    print("90 address designs at orders 1 through 30, coset frequencies", frequencies)
    print("exception sets", subsets, "tested signed planes", cases)
    print("finite-grid separation uses compactness and continuity, no grid width inferred")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    check()
