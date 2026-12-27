"""Independent checks of the spherical book used by the seven-bit decoder."""

from fractions import Fraction as F
from itertools import combinations, product
from math import acos, atan2, cos, degrees, isqrt, radians, sin, sqrt, tan


def root_bracket(value):
    scale = 10**24
    lower = isqrt(value.numerator * scale**2 // value.denominator)
    lo, hi = F(lower, scale), F(lower + 1, scale)
    assert lo**2 <= value < hi**2
    return lo, hi


def golden_dot(left, right):
    """Each coordinate is an integer pair for a + b phi, with phi² = phi + 1."""
    constant = linear = 0
    for (a, b), (c, d) in zip(left, right):
        constant += a * c + b * d
        linear += a * d + b * c + b * d
    return constant, linear


def check_sites():
    vertices = []
    for first, second in product((-1, 1), repeat=2):
        row = ((0, 0), (first, 0), (0, second))
        vertices.extend(row[shift:] + row[:shift] for shift in range(3))
    assert len(set(vertices)) == 12

    # Normalizing divides each raw dot product by 2 + phi = sqrt(5) phi.
    # The entries below give the coefficients of 1 and a = 1/sqrt(5).
    lookup = {(2, 1): (1, 0), (-2, -1): (-1, 0), (0, 1): (0, 1), (0, -1): (0, -1)}
    gram = [[lookup[golden_dot(v, w)] for w in vertices] for v in vertices]
    edges = {pair for pair in combinations(range(12), 2) if gram[pair[0]][pair[1]] == (0, 1)}
    faces = [face for face in combinations(range(12), 3) if set(combinations(face, 2)) <= edges]
    assert len(edges) == 30 and len(faces) == 20
    sites = [(i,) for i in range(12)] + faces

    def numerator(left, right):
        terms = [gram[v][w] for v in left for w in right]
        return tuple(map(sum, zip(*terms)))

    a_lo, a_hi = root_bracket(F(1, 5))
    p_lo = root_bracket((1 + 2 * a_lo) / 3)[0]
    p_hi = root_bracket((1 + 2 * a_hi) / 3)[1]
    q_lo, q_hi = 5 * a_lo / 3, 5 * a_hi / 3

    def dot_upper(left, right):
        # The norm of three summed primary vertices is 3p.
        m, k = numerator(left, right)
        num_hi = m + max(k * a_lo, k * a_hi)
        count = int(len(left) == 3) + int(len(right) == 3)
        return max(num_hi / (3 * p_lo) ** count, num_hi / (3 * p_hi) ** count)

    upper = [[dot_upper(i, j) for j in sites] for i in sites]

    # The plane through (u,c,d) has normal W = alpha u + beta (c+d)
    # and equation W.z = s. Positive coefficients permit one-sided dot bounds.
    alpha_lo, alpha_hi = 1 + q_lo - 2 * p_hi, 1 + q_hi - 2 * p_lo
    beta_lo, beta_hi = 1 - p_hi, 1 - p_lo
    s_lo, s_hi = 1 + q_lo - 2 * p_hi**2, 1 + q_hi - 2 * p_lo**2
    assert min(alpha_lo, beta_lo, s_lo) > 0
    triangles = set()
    smallest_margin = None
    for edge in sorted(edges):
        c, d = (i + 12 for i, f in enumerate(faces) if set(edge) <= set(f))
        assert numerator(sites[c], sites[d]) == (2, 5)
        for u in edge:
            assert numerator(sites[u], sites[c]) == numerator(sites[u], sites[d]) == (1, 2)
            face = (u, c, d)
            triangles.add(face)
            for other in range(32):
                if other in face:
                    continue
                u_dot = upper[u][other]
                cd_dot = upper[c][other] + upper[d][other]
                projected = max(alpha_lo * u_dot, alpha_hi * u_dot)
                projected += max(beta_lo * cd_dot, beta_hi * cd_dot)
                margin = s_lo - projected
                assert margin > 0
                if smallest_margin is None or margin < smallest_margin:
                    smallest_margin = margin
    assert len(triangles) == 60
    assert {j for face in triangles for j in face} == set(range(32))

    # |W|² = s (alpha + 2 beta), since u,c,d all obey its plane equation.
    loss_lo = 1 - s_hi / (alpha_lo + 2 * beta_lo)
    loss_hi = 1 - s_lo / (alpha_hi + 2 * beta_hi)
    assert F("0.148805190622614") < loss_lo < loss_hi < F("0.148805190622615")
    reported_margin = F(int(smallest_margin * 10000), 10000)
    assert smallest_margin > reported_margin > 0
    print("32 distinct sites, 60 triangular facets, 1740 strict supporting comparisons")
    print("minimum unnormalized supporting margin exceeds", reported_margin)
    print("squared spherical loss strictly between 0.148805190622614 and 0.148805190622615")


def check_face_formulas():
    # A separate floating-point check uses atan2 directly and solves the
    # stationarity equation as a quadratic in cos(x/2). The source replay
    # gives the directed bounds for the strict comparisons in the proof.
    d_star = 1 - 1 / (tan(radians(36)) ** 2 + 2 * tan(radians(36)) * tan(radians(24)))
    weight = 2 * d_star * (sin(radians(36)) ** 2 - sin(radians(24)) ** 2)
    weight /= 1 - d_star * sin(radians(36)) ** 2
    for loss, faces in ((d_star, 60), (0.1535, 58)):
        h = sqrt(1 - loss)

        def g(gap):
            half = radians(gap / 2)
            return degrees(atan2(cos(half), h * sin(half)))

        limit = (720 + 480 * weight) / faces
        for k, a, b in ((1, 2, 2 + weight), (2, 2 + 2 * weight, 2 + weight)):
            linear = a * loss / 2
            constant = b * (1 - loss) - a * (1 - loss / 2)
            z = (-linear + sqrt(linear**2 - 4 * b * loss * constant)) / (2 * b * loss)
            x = 2 * degrees(acos(z))
            value = a * g(x) + 2 * b * g(180 - x / 2) - 180 - 64 * k * weight
            if (faces, k) == (60, 1):
                assert abs(value - limit) < 1e-11
            else:
                assert value < limit - 0.001
            print(f"{faces} faces, {k} marked, stationary value {value:.9f}, limit {limit:.9f}")

        gaps = (214, 101, 45)
        phases = (0, gaps[0], gaps[0] + gaps[1])
        points = [(sqrt(loss) * cos(radians(v)), sqrt(loss) * sin(radians(v)), h) for v in phases]

        def dot(v, w):
            return sum(a * b for a, b in zip(v, w))

        assert g(gaps[0]) < 0
        for i, vertex in enumerate(points):
            before, after = points[i - 1], points[(i + 1) % 3]
            p, q = dot(vertex, before), dot(vertex, after)
            observed = degrees(acos((dot(before, after) - p * q) / sqrt((1 - p * p) * (1 - q * q))))
            assert abs(observed - g(gaps[i - 1]) - g(gaps[i])) < 1e-10
    print("exterior-foot triangle reproduced at both tested radii")


if __name__ == "__main__":
    check_sites()
    check_face_formulas()
