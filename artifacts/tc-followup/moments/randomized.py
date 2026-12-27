"""Small exact controls for (7) and for the sample-mixture step.

These checks illustrate the proof. They do not reduce arbitrary kernels,
sample sizes or countably many pivot cases to the examples below.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product


def overlap(x, y):
    return max(F(), min(x[1], y[1])-max(x[0], y[0]))


def pivot_example(n):
    # Normalize integrals on I. Use a two-coordinate control for the
    # nuisance, eta=(U r1 + V r2)/32, and add (3/8)r_n in experiment D.
    # Test at fixed features 32(r_j + sum_{i>=3} 2^{-i} r_i * c_j),
    # c_1=1/12, c_2=1/6. Factors r_i are independent fair signs on I.
    assert n > 2
    dy = F(1, 2**n)
    coefficients = []
    for feature in (1, 2):
        sums = [F(), F(), F(), F()]
        for a, b, r in product((-1, 1), repeat=3):
            g = 32*((a, b)[feature-1] + feature*dy*r/12)
            for index, term in enumerate((F(1, 2), F(a, 32), F(b, 32), F(3*r, 8))):
                sums[index] += g*term/8
        coefficients.append(sums)
    assert coefficients == [[0, 1, 0, dy], [0, 0, 1, 2*dy]]

    # Query y=U+shift, repeat an arbitrary multiple of it, then use only
    # dependent rows on y<0. Otherwise retain 3*y + b*(V+2*shift).
    # b is chosen by an adaptive branch. Integrate (7) on each region.
    common = F()
    masses = [F(), F()]
    for lo, hi, b in [(-1, 0, 0), (0, F(1, 2), F(3, 4)), (F(1, 2), 2, -2)]:
        intervals = [(-1+shift, 1+shift) for shift in [F(), dy]]
        vertical = [tuple(sorted([b*(-1+2*s), b*(1+2*s)])) for s in [F(), dy]]
        jacobian = 4*abs(b) if b else 2
        for j, row in enumerate(intervals):
            y_width = overlap((lo, hi), row)
            v_width = vertical[j][1] - vertical[j][0] if b else 1
            masses[j] += F(y_width*v_width, jacobian)
        height = overlap(*vertical) if b else 1
        common += F(overlap((lo, hi), (-1+dy, 1)) * height, jacobian)
    assert masses == [1, 1] and 1-common == dy
    print(f"digit={n} ranks=1,2 integrated TV={1-common}")


def sample_example(k, n):
    # Condition on k samples in I. Under the reference signs, the
    # k digit products per scale are iid fair signs. Form the exact
    # density distribution of the uniform mixture over n scales.
    alpha = F(3, 4)
    density = Counter()
    for signs in product((-1, 1), repeat=k):
        p = F(1)
        for sign in signs:
            p *= 1 + alpha*sign
        density[p] += 1
    distribution = Counter({F(): 1})
    for _ in range(n):
        updated = Counter()
        for a, mass in distribution.items():
            for term, count in density.items():
                updated[a+term] += mass*count
        distribution = updated
    total = 2**(k*n)
    assert sum(distribution.values()) == total
    assert sum(d*m for d, m in distribution.items()) == total*n
    variance = sum((d/n-1)**2*m for d, m in distribution.items()) / total
    tv = sum(abs(d/n-1)*m for d, m in distribution.items()) / (2*total)
    assert variance == ((1+alpha**2)**k-1)/n
    assert 4*tv*tv <= variance <= F(4**k, n)
    print(f"samples in I={k} mixture size={n} TV={float(tv):.8f} variance={variance}")


if __name__ == "__main__":
    for digit in [3, 7, 40]:
        pivot_example(digit)
    for k in range(1, 4):
        for count in [1, 4, 16]:
            sample_example(k, count)
