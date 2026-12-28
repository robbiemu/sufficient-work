"""Independent exact checks for the single active coordinate."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise, product
from math import isqrt
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PRIOR = HERE.parent / "budget-gap"
H = Q(2, 3)
S = H**2 / 12


def check_sources():
    lines = (HERE / "inputs.sha256").read_text().splitlines()
    for line in lines:
        expected, path = line.split("  ", 1)
        assert sha256((ROOT / path).read_bytes()).hexdigest() == expected, path
    replay = subprocess.run(
        [sys.executable, "-B", str(PRIOR / "check.py")],
        cwd=ROOT, capture_output=True, check=True,
    )
    assert replay.stdout == (PRIOR / "check.txt").read_bytes()
    assert not replay.stderr
    print(f"Verified {len(lines)} pinned inputs and reproduced budget-gap/check.txt byte for byte.")


def check_split_selectors():
    # Divide each uniform residue and inactive dither into two equal intervals.
    # Each selector chooses one of four words on each of the four rectangles.
    states = list(product((-H / 4, H / 4), (H / 4, 3 * H / 4)))
    moments = []
    for indices in product(range(-2, 2), repeat=4):
        centers = [residue + j * H for (_, residue), j in zip(states, indices, strict=True)]
        mean = sum(centers) / 4
        second = sum(x**2 for x in centers) / 4 + H**2 / 48
        cross = sum(x * z for x, (z, _) in zip(centers, states, strict=True)) / 4
        best = mean**2 + S
        assert second >= best + cross**2 / S
        moments.append((second, cross, best))
    equal = adverse = 0
    for (xx, r, a), (yy, q, b) in product(moments, repeat=2):
        excess = xx * yy + 2 * r * q - a * b
        assert excess >= 0
        equal += excess == 0
        adverse += r * q < 0
    assert equal == 49 and adverse > 0
    print(f"All {len(moments)**2} split-selector pairs satisfy the sharp bound. "
          f"{equal} attain it and {adverse} have opposite cross moments.")


def best_column(a, b, sign):
    metric = a**2 + b**2 + 2 * S
    vertex = 4 * (a + sign * b) / metric
    candidates = [Q(-1), Q(1)]
    if -1 < vertex < 1:
        candidates.append(vertex)
    def loss(v):
        return sum(
            (w * v - target)**2 + S * (w**2 + v**2) + 2 * S**2
            for w, target in ((a, 4), (b, sign * 4))
        )
    return min((loss(v), v) for v in candidates)


def check_curve():
    a_grid = [Q(i, 11) for i in range(-11, 12)]
    b_grid = [Q(j, 13) for j in range(-13, 14)]
    for a, b in product(a_grid, b_grid):
        interior = abs(a) < 1 and abs(b) < 1
        for sign in (-1, 1):
            loss, v = best_column(a, b, sign)
            boundary, _ = best_column(1, a * b, sign)
            assert boundary <= loss and (boundary < loss) == interior
            k = a**2 + b**2 + 2 * S
            if abs(v) < 1:
                derivative = S + v**2 - 16 / k
            else:
                derivative = S + 1 - 4 / abs(a + sign * b)
            assert derivative < 0

    # Rational points on either side of each irrational clipping transition.
    scale = 10**12
    radicand = 7 - 2 * S
    root = isqrt(radicand.numerator * scale**2 // radicand.denominator)
    lo, hi = Q(root, scale) - 2, Q(root + 1, scale) - 2
    assert 0 < lo < hi < 1 and (lo + 2)**2 < radicand < (hi + 2)**2
    assert best_column(1, lo, -1)[1] == 1 > best_column(1, hi, -1)[1]
    assert best_column(1, -lo, 1)[1] == 1 > best_column(1, -hi, 1)[1]
    grid = sorted({Q(i, 64) for i in range(-64, 65)} | {lo, hi, -lo, -hi})
    pairs = {}
    c = Q(18310, 729)
    k = 1 + S
    for t in grid:
        first, v = best_column(1, t, 1)
        second, u = best_column(1, t, -1)
        metric = 1 + t**2 + 2 * S
        if u == 1:
            assert 16 + k * (second - c) == (4 + k * t)**2
            assert 4 + k * t > 0
        else:
            assert t > lo
            assert (32 + S * (1 + t**2) + 4 * S**2 - second) * metric == 16 * (1 - t)**2
        assert 2 * t * (S + v**2) - 8 * v < 0
        assert first + second >= 2 * c
        assert (first + second == 2 * c) == (t in (-1, 0, 1))
        pairs[t] = (first, second)
    for left, right in pairwise(grid):
        assert pairs[left][0] > pairs[right][0] and pairs[left][1] < pairs[right][1]
    assert pairs[Q(3, 4)] == (Q(57445, 2916), Q(259369961, 8246448))
    assert best_column(1, Q(3, 4), -1)[1] == Q(432, 707)
    for j in range(33):
        price = Q(j, 32)
        support = min(price * x + (1 - price) * y for x, y in (pairs[-1], pairs[1]))
        assert min(price * x + (1 - price) * y for x, y in pairs.values()) == support

    ceiling = Q(20848, 729)
    dual = 2 * c - ceiling
    lo, hi = Q(0), Q(1, 2)
    for _ in range(75):
        mid = (lo + hi) / 2
        if best_column(1, mid, -1)[0] < ceiling:
            lo = mid
        else:
            hi = mid
    assert (14 * lo + 54)**2 < 3574 < (14 * hi + 54)**2
    gap_lo, gap_hi = (best_column(1, t, 1)[0] - dual for t in (hi, lo))
    assert dual == Q(15772, 729)
    assert Q("0.35388786520238") < gap_lo < gap_hi < Q("0.35388786520242")
    print(f"Checked dominance at {len(a_grid)*len(b_grid)} weight pairs, derivative signs "
          f"across {len(grid)} frontier parameters and supports at 33 global prices.")
    print("Both clipping transitions and the midpoint encoder parameter have rational isolating bounds.")


def two_word_moments(step, center):
    # On [0,step) the representatives are r-step and r.
    cut = center + step / 2
    assert 0 <= cut <= step
    pieces = ((Q(0), cut), (cut - step, Q(0)))
    mean = sum((b**2 - a**2) / 2 for a, b in pieces) / step
    second = sum((b**3 - a**3) / 3 for a, b in pieces) / step
    return mean, second


def check_rectangle():
    # Simpson quadrature is exact here up to degree two in each inactive dither.
    nodes = ((Q(-5, 2), Q(1, 6)), (Q(0), Q(2, 3)), (Q(5, 2), Q(1, 6)))
    def loss(left, right):
        value = Q(0)
        for (z, p), (j, q) in product(nodes, repeat=2):
            x, xx = two_word_moments(Q(4), left * z)
            y, yy = two_word_moments(Q(4), right * j)
            value += p * q * (xx * yy + 2 * z * j * x * y + (z * j)**2)
        return value
    baseline = loss(0, 0)
    conditioned = loss(Q(3, 5), Q(-3, 5))
    rho, active_variance = Q(25, 12), Q(4, 3)
    assert baseline == Q(881, 144)
    assert conditioned == 2 * active_variance * rho == Q(50, 9)
    assert baseline - conditioned == (rho - active_variance)**2 == Q(9, 16)
    print("Two one-bit rectangular fields give loss 881/144 at constant zero centers "
          "and the exact minimum 50/9 at conditional centers.")


def check_vector_laws():
    # Z is a fair sign times (1,1). J is an independent fair sign times v.
    # Every centered function of one fair sign is a multiple of that sign.
    coords = [Q(j, 2) for j in range(-2, 3)]
    shifts = [Q(j, 4) for j in range(-4, 5)]
    feasible = [(m, u) for m, u in product(coords, shifts) if abs(m) + abs(u) <= 1]
    s = Q(1, 3)
    checks = 0
    for v in ((1, -1), (Q(1, 3), 0), (Q(1, 2), 0), (Q(4, 3), 0)):
        overlap = sum(v)
        least = {}
        for (m, u), (n, w) in product(feasible, repeat=2):
            value = Q(0)
            for i, j in product((-1, 1), repeat=2):
                x, xx = two_word_moments(Q(2), m + u * i)
                y, yy = two_word_moments(Q(2), n + w * j)
                inactive_product = i * j * overlap
                value += (xx * yy + 2 * inactive_product * x * y + inactive_product**2) / 4
            a, b = m**2 + s, n**2 + s
            delta = value - (a * b + overlap**2)
            assert delta == b * u**2 + a * w**2 + u**2 * w**2 + 2 * overlap * u * w
            least[m, n] = min(delta, least.get((m, n), delta))
            if a * b >= overlap**2 or abs(m) == 1 or abs(n) == 1:
                assert delta >= 0
            if overlap == Q(4, 3) and m == 1 and n == u == w == 0:
                assert value == Q(20, 9)
            if m == n == 0 and u == -w == 1:
                if overlap == s:
                    assert delta == 1
                if overlap == Q(4, 3):
                    assert delta == -1 and value == Q(8, 9)
            checks += 1
        for (m, n), delta in least.items():
            interior = abs(m) < 1 and abs(n) < 1
            assert (delta < 0) == (interior and (s + m**2) * (s + n**2) < overlap**2)
    assert (1 + s) * s < Q(4, 3)**2
    print(f"Verified {checks} conditional policy pairs with orthogonal, threshold "
          "and noncommuting rank-one covariances, including extreme means.")


def check_full_rank():
    # Two independent fair signs on each side give invertible factor matrices.
    # The two active steps are unequal. The best direction has overlap a.
    def loss(a, left, right):
        value = Q(0)
        for u, v, i, j in product((-1, 1), repeat=4):
            z = (u + v, v)
            inactive = (a * i, -a * i + Q(j, 2))
            dot = sum(x * y for x, y in zip(z, inactive, strict=True))
            assert dot == a * u * i + Q(v * j, 2)
            x, xx = two_word_moments(Q(2), left * u)
            y, yy = two_word_moments(Q(4), right * i)
            value += (xx * yy + 2 * dot * x * y + dot**2) / 16
        return value
    a = Q(2, 3)
    assert loss(a, 0, 0) == Q(4, 9) + a**2 + Q(1, 4)
    assert loss(a, Q(1, 2), -1) - loss(a, 0, 0) == Q(1, 4)
    a = Q(7, 6)
    assert loss(a, 0, 0) == Q(37, 18)
    assert loss(a, Q(1, 2), -1) == Q(65, 36)
    assert loss(a, 0, 0) - loss(a, Q(1, 2), -1) == (a - Q(2, 3))**2
    print("Noncommuting full-rank covariances with unequal active steps attain "
          "a gain of 1/4 on the leading direction.")


def check_dependent_residue():
    # The inactive field equals the centered representative of its active residue.
    # After fixing X = Z, integrate the input's two available choices over J.
    half = Q(1, 2)
    def loss(pieces):
        second = Q(0)
        for left, right, displacement in pieces:
            # J is uniform on [-1,1]. Y + J = 2J + displacement.
            second += ((2 * right + displacement)**3 - (2 * left + displacement)**3) / 12
        return second / 3
    baseline = loss(((Q(-1), Q(1), 0),))
    improved = loss(((Q(-1), -half, 2), (-half, half, 0), (half, Q(1), -2)))
    assert baseline == Q(4, 9) and improved == Q(1, 9)
    print("Tying the two local coordinates to one residue changes the zero-center "
          "loss to 4/9. A different selector gives 1/9 at the same means.")


if __name__ == "__main__":
    assert __debug__
    check_sources()
    check_split_selectors()
    check_curve()
    check_rectangle()
    check_vector_laws()
    check_full_rank()
    check_dependent_residue()
