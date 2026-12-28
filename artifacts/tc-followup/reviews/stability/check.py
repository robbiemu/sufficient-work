"""Independent exact examples for the shared ternary stability review."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt
from random import Random


def transpose(matrix):
    return list(zip(*matrix))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def multiply(left, right):
    columns = transpose(right)
    return [[dot(row, col) for col in columns] for row in left]


def diagonal(values):
    return [[v if j == i else 0 for j in range(len(values))]
            for i, v in enumerate(values)]


def gram(matrix):
    return multiply(matrix, transpose(matrix))


def difference(left, right):
    return [[a - b for a, b in zip(x, y, strict=True)]
            for x, y in zip(left, right, strict=True)]


def commutator(a, b):
    return difference(multiply(a, b), multiply(b, a))


def squared_norm(matrix):
    return sum(dot(row, row) for row in matrix)


def squared_off(matrix):
    return squared_norm(matrix) - sum(row[i] ** 2 for i, row in enumerate(matrix))


def entry_sum(matrix):
    return sum(abs(x) for row in matrix for x in row)


def reflection(v):
    length = dot(v, v)
    return [[int(i == j) - Q(2 * x * y, length) for j, y in enumerate(v)]
            for i, x in enumerate(v)]


def rotation(parameter):
    t = Q(parameter)
    c, s = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
    return [[c, -s], [s, c]]


def check_columns():
    # For a non-coordinate column the unique positive eigenvalue of its
    # off-diagonal outer product solves sum(x^2/(lambda+x^2)) = 1.
    # Bound the proposed threshold from below by directed rational roots.
    scale = 2 ** 40
    root_two_lower = Q(isqrt(2 * scale**2), scale)
    signed_permutation_classes = 0
    equality_cases = 0
    for size in range(1, 7):
        for column in combinations_with_replacement(range(1, 6), size):
            signed_permutation_classes += 1
            n = dot(column, column)
            if size == 1:
                assert squared_off(gram([[x] for x in column])) == 0
                equality_cases += 1
                continue
            if size == 2 and column[0] == column[1]:
                x = column[0]
                assert squared_off(gram([[x], [x]])) == 2*x**4
                # The two nonzero eigenvalues are +/-x^2. The proposed
                # nuclear bound is (1+sqrt(2))*(2*sqrt(2)-2)*x^2 = 2*x^2.
                equality_cases += 1
                continue
            lower_length = Q(isqrt(n * scale**2), scale)
            bound = (1 + root_two_lower) * (sum(column) * lower_length - n) / 2
            assert bound > 0
            assert sum(x*x / (bound + x*x) for x in column) < 1, column
    print(f"Column secular bounds: {signed_permutation_classes} classes, "
          f"{equality_cases} elementary equalities; support through 6.")


def check_factor_lift():
    # im A has dimension 3; the products use just 2 of those dimensions.
    # The same inner lift rescales two kernel rows carrying different inputs.
    axes = reflection([1, 2, -1, 3])
    weight = [[int(i == j and i < 3) for j in range(5)] for i in range(4)]
    inner = diagonal([1] * 5)
    inner[0][3], inner[2][4] = 2, -3
    inverse = diagonal([1] * 5)
    inverse[0][3], inverse[2][4] = -2, 3
    assert multiply(inner, inverse) == diagonal([1]*5)
    a = multiply(multiply(axes, weight), inner)
    raw_inputs = [
        [[Q(3, 5), 0], [0, -Q(1, 2)], [0, 0], [-90, 61], [91, -80]],
        [[0, -Q(2, 5), 0], [0, 0, Q(3, 4)], [0, 0, 0],
         [18, -120, 64], [-151, 47, 96]],
    ]
    stretch = diagonal([1, 1, 1, 151, 151])
    shrink = diagonal([1, 1, 1, Q(1, 151), Q(1, 151)])
    gauge = multiply(inverse, stretch)
    x = multiply(multiply(transpose(axes), a), gauge)
    assert x == weight
    losses, grams = [], []
    for raw in raw_inputs:
        b = multiply(inverse, raw)
        y = multiply(shrink, raw)
        assert all(abs(v) <= 1 for row in y for v in row)
        t = multiply(x, y)
        assert t == multiply(transpose(axes), multiply(a, b))
        grams.append(gram(t))
        losses.append(entry_sum(t) - squared_norm(t))
    assert squared_norm(commutator(*grams)) == 0
    assert losses == [Q(49, 100), Q(171, 400)]
    target = Q(1, 4)
    complementary = [(0, 1), (1, 0)]
    assert sum(u for u, v in complementary) == sum(v for u, v in complementary) == 1
    biased = sum((u*v - target)**2 for u, v in complementary) / 2
    assert biased == Q(1, 16) < target - target**2 == Q(3, 16)
    # In two dimensions the same coupling actually violates the commutator
    # inequality when product means are dropped; both target lines have norm 1/4.
    lines = [[[Q(3, 5)], [Q(4, 5)]], [[1], [0]]]
    targets = [[[Q(1, 4)*x for x in row] for row in line] for line in lines]
    for c in targets:
        assert squared_norm(c) == Q(1, 16)
    biased_comm = commutator(*(gram(c) for c in targets))
    assert 2*abs(biased_comm[0][1]) == Q(3, 800)
    assert 2*Q(1, 4)*Q(1, 16)*(biased-Q(3, 16)) == -Q(1, 256)
    print(f"Rectangular shared lift: rank(A)=3, joint rank=2, kernel scale 151, "
          f"floors {losses[0]}, {losses[1]}. Complementary scalar loss {biased}; "
          "two biased products give lower-bound LHS -1/256, commutator norm 3/800.")


def check_embeddings():
    rng = Random(1847)
    total = identity_fails = three_heavy = 0
    for m in (3, 4, 5, 8):
        for _ in range(16):
            # Mixed reflections give orthogonal frames beyond one Householder.
            vectors = [[rng.choice((-3, -2, -1, 1, 2, 3)) for _ in range(m)]
                       for _ in range(3)]
            u = multiply(reflection(vectors[0]), reflection(vectors[1]))
            rows = [row[:2] for row in multiply(u, reflection(vectors[2]))]
            assert multiply(transpose(rows), rows) == diagonal([1, 1])
            three_heavy += sum(dot(row, row) > Q(1, 2) for row in rows) == 3
            rays = [(-y, x) for x, y in rows if x or y]
            constraints = [(x, y, sum(abs(a*x + b*y) for a, b in rows)) for x, y in rays]
            identity_fails += any(abs(x)+abs(y) > limit for x, y, limit in constraints)
            found = False
            # Rational rotations only. On each cone between consecutive rays
            # the ambient norm is linear, so the tested rays certify all inputs.
            for denominator in (24, 97, 391, 1567):
                for numerator in range(-denominator//2, denominator//2 + 1):
                    c = denominator**2 - numerator**2
                    s = 2*numerator*denominator
                    z = denominator**2 + numerator**2
                    if all(abs(c*x-s*y) + abs(s*x+c*y) <= z*limit
                           for x, y, limit in constraints):
                        assert c*c + s*s == z*z
                        found = True
                        break
                if found:
                    break
            assert found, (m, vectors)
            total += 1
    assert identity_fails and three_heavy
    print(f"Plane compression: rational all-ray certificates on {total} "
          f"triple-reflection frames, {three_heavy} with 3 heavy rows, "
          f"{identity_fails} where the identity orientation fails.")


def check_plane():
    left_axes = [rotation(t) for t in [0, Q(1, 7), Q(2, 5), Q(5, 6)]]
    private_axes = [rotation(t) for t in [0, -Q(1, 3), Q(1, 4)]]
    spectra = [(1, 0), (Q(3, 4), Q(1, 4)), (Q(2, 5), Q(2, 5)), (0, 0)]
    cases, private_count = [], 0
    for (a, b), left in product(spectra, left_axes):
        rows = multiply(left, diagonal([a, b]))
        h = gram(rows)
        u, v = sorted(rows, key=lambda row: dot(row, row), reverse=True)
        c2 = dot(u, u)
        numerator = c2 + a*b + abs(dot(u, v))
        if c2:
            # Align longer row. The private rotation is the displayed
            # matrix divided by sqrt(c2); direct entries certify equality.
            unnormalized = [[u[0], -u[1]], [u[1], u[0]]]
            assert gram(unnormalized) == diagonal([c2, c2])
            assert entry_sum(multiply(rows, unnormalized)) == numerator
        for right in private_axes:
            oriented = multiply(rows, right)
            norm = entry_sum(oriented)
            assert norm*norm*c2 >= numerator*numerator
            cases.append((h, a, a*a - b*b, norm - a - b))
            private_count += 1
    for (h1, s1, gap1, e1), (h2, s2, gap2, e2) in product(cases, repeat=2):
        k = commutator(h1, h2)
        nuclear = 2 * abs(k[0][1])
        lhs = s1*gap2*e1 + s2*gap1*e2
        assert e1 >= 0 and e2 >= 0
        assert (lhs + nuclear)**2 >= 2 * nuclear**2
    # cos(phi)=4/5, sin(phi)=3/5. Endpoint costs are 2/5.
    # The equal deterministic excess is 4/sqrt(10)-1, versus 1/5 mixed.
    assert (1 + Q(1, 5))**2 < Q(16, 10)
    endpoint, k = Q(2, 5), Q(24, 25)
    assert (endpoint + k)**2 > 2*k*k
    print(f"Plane: {private_count} private orientations, {len(cases)**2} "
          "paired rational policies, including isotropic and zero tasks. "
          "A 3-4-5 pair has strict slack in the universal lower bound.")


def check_upper():
    cases = 0
    for r in (1, 2, 3, 4, 6):
        for q in range(1, min(2, r) + 1):
            singular = [Q(3, 4), Q(1, 3)][:q]
            for start in range(4):
                left = reflection([1 + (i + start) % 4 for i in range(r)])
                c = [[row[j] * singular[j] for j in range(q)] for row in left]
                p = multiply(c, transpose([row[:q] for row in left]))
                k = gram(c)
                assert multiply(p, p) == k
                tail = sorted(range(r), key=lambda i: p[i][i], reverse=True)[q:]
                keep = [i for i in range(r) if i not in tail]
                w = [[p[i][i] if i == row else 0 for row in keep] for i in range(r)]
                assert sum(p[i][i]**2 for i in tail) <= squared_off(p)
                assert (q+1)*sum(p[i][i]**2 for i in tail) <= q*squared_off(p)
                cross = multiply(transpose(c), w)
                if q == 1:
                    unnormalized = [[1 if cross[0][0] >= 0 else -1]]
                    z = 1
                    cross_max_squared = cross[0][0]**2
                else:
                    (a, b), (d, e) = cross
                    if a*e >= b*d:
                        u, v = a + e, d - b
                        unnormalized = [[u, -v], [v, u]]
                    else:
                        u, v = a - e, d + b
                        unnormalized = [[u, v], [v, -u]]
                    z = u*u + v*v
                    cross_max_squared = z
                    assert z == squared_norm(cross) + 2*abs(a*e - b*d)
                assert z > 0
                assert gram(unnormalized) == diagonal([z]*q)
                raw_cross = sum(dot(x, y) for x, y in zip(unnormalized, cross, strict=True))
                assert raw_cross > 0 and raw_cross**2 == cross_max_squared*z
                assert cross_max_squared >= sum(p[i][i]**2 for i in keep)**2
                # Right-padded input is dense until its row space is moved
                # back onto q slots. n=q also works by omitting the padding.
                right = reflection(list(range(1, q+3)))
                padded = [row + [0, 0] for row in c]
                supplied = multiply(padded, right)
                assert gram(supplied) == k and multiply(supplied, right) == padded
                m = entry_sum(multiply(c, unnormalized))
                star = sum(singular)
                # Exact check of 0 <= m/sqrt(z)-star <= sqrt(bound2).
                assert m*m >= star*star*z
                improved = 1 if q == r else Q(2*q+1, q+1)
                for factor in (2, improved):
                    bound2 = factor * (r-1) * q * squared_off(p)
                    excess = m*m + (star*star-bound2)*z
                    assert excess <= 0 or excess**2 <= 4*m*m*star*star*z
                assert squared_off(p)**2 <= r*squared_off(k)
                assert min(singular)**2*squared_off(p) <= squared_off(k)
                if q == 1:
                    assert min(singular)**2*squared_off(p) == squared_off(k)
                cases += 1
    for q in range(1, 7):
        # Equality in the supplementary truncation inequality.
        p = [[int(i == j) - Q(1, q+1) for j in range(q+1)] for i in range(q+1)]
        assert multiply(p, p) == p and sum(p[i][i] for i in range(q+1)) == q
        assert (q+1)*p[0][0]**2 == q*squared_off(p)
    print(f"Procrustes and square-root bounds: {cases} exact cases, "
          "r=1,2,3,4,6 and q=1,2 where available, minimal and padded columns. "
          "One-positive-eigenvalue Lipschitz examples attain equality. "
          "Supplementary sharp truncation ratio attains equality for q=1..6.")


def check_partition():
    t = Q(1, 8)
    rot = rotation(Q(1, 3))
    u = diagonal([1]*4)
    for i, row in enumerate(rot, 1):
        u[i][1:3] = row
    # Grams stay positive contractions by strict diagonal dominance of
    # the second matrix and its complement in the identity.
    k2 = diagonal([Q(i, 5) for i in range(1, 5)])
    k2[0][1] = k2[1][0] = Q(1, 40)
    k2[2][3] = k2[3][2] = -Q(1, 64)
    for i, row in enumerate(k2):
        assert sum(abs(x) for j, x in enumerate(row) if j != i) < min(row[i], 1-row[i])
    h2 = multiply(multiply(u, k2), transpose(u))
    for close in (Q(1, 4), Q(5, 16)):
        h1 = diagonal([0, Q(1, 4), close, 1])
        k1 = multiply(multiply(transpose(u), h1), u)
        comm2 = squared_norm(commutator(h1, h2))
        assert squared_norm(commutator(k1, k2)) == comm2
        assert squared_off(k1) <= 4*3**2*t*t
        assert squared_off(k2)*t*t <= comm2
        if close == Q(1, 4):
            assert squared_off(k1) == 0
            assert squared_off(k2)*Q(1, 4)**2 <= comm2
    print("Four-dimensional spectral partition: repeated and neighboring eigenvalues, "
          "cross-block Frobenius bounds and an exact zero-budget axis.")


def check_sharpness():
    p = [[Q(1, 2)]*2 for _ in range(2)]
    q = diagonal([1, 0])

    def shifted(matrix, coefficient, shift=0):
        return [[coefficient*v + int(i == j)*shift for j, v in enumerate(row)]
                for i, row in enumerate(matrix)]

    block_policies = 0
    for copies in (1, 2, 3):
        p_sum = [[p[i%2][j%2] if i//2 == j//2 else 0 for j in range(2*copies)]
                 for i in range(2*copies)]
        q_sum = diagonal([int(i%2 == 0) for i in range(2*copies)])
        k = commutator(p_sum, q_sum)
        assert gram(k) == diagonal([Q(1, 4)] * (2*copies))
        assert squared_norm(k) == Q(copies, 2)
        # Every singular value is 1/2, so ||k||_* = copies.
        assert copies**2 >= 2 * squared_norm(k)
        assert (copies**2 == 2 * squared_norm(k)) == (copies == 1)
        for d1, d2 in ((Q(1), Q(1)), (Q(1, 3), Q(4, 5))):
            scaled = commutator(shifted(p_sum, d1**2), shifted(q_sum, d2**2))
            assert gram(scaled) == diagonal([d1**4*d2**4/4]*(2*copies))
            nuclear = copies*d1*d1*d2*d2
            for j in range(copies+1):
                # Exact endpoint policy in every separate block. Excesses
                # are normalized by sqrt(2)-1 throughout this equality.
                e1, e2 = (copies-j)*d1, j*d2
                assert d1*d2*d2*e1 + d2*d1*d1*e2 == nuclear
                block_policies += 1
        delta, a = Q(1, 28), Q(1, 4)
        shifted_blocks = commutator(shifted(p_sum, delta, a*a),
                                    shifted(q_sum, delta, a*a))
        assert squared_norm(shifted_blocks) == copies * delta**4/2
        c, s = transpose(rotation(Q(1, 9)))[0]
        angular = gram([[c], [s]])
        angular_blocks = [[angular[i%2][j%2] if i//2 == j//2 else 0
                           for j in range(2*copies)] for i in range(2*copies)]
        g = Q(4, 9)
        angular_comm = commutator(shifted(q_sum, a*a), shifted(angular_blocks, g))
        assert squared_norm(angular_comm) == 2*copies*(a*a*g*c*s)**2

    for d in (Q(1, 2), Q(1, 4), Q(1, 10), Q(1, 50)):
        assert squared_norm(commutator(shifted(p, d*d), shifted(q, d*d))) == d**8/2
        shifted_comm = commutator(shifted(p, d, Q(1, 2)), shifted(q, d, Q(1, 2)))
        assert squared_norm(shifted_comm) == d**4/2 and Q(1, 2)+d <= 1
        c, s = transpose(rotation(d))[0]
        line = gram([[c], [s]])
        angle_comm = commutator(q, line)
        assert squared_norm(angle_comm) == 2*c*c*s*s
        assert 0 < c+s-1 <= 2*c*s
        mixed_comm = commutator(shifted(p, d*d), q)
        assert squared_norm(mixed_comm) == d**4/2
        nuclear = 2*abs(mixed_comm[0][1])
        for share in (Q(0), Q(1, 7), Q(1, 2), Q(1)):
            # Normalize excesses by sqrt(2)-1, their common endpoint factor.
            first, second = d*(1-share), share
            assert d*first + d*d*second == nuclear
    for a in (Q(1, 2), Q(1, 5), Q(1, 10)):
        for delta in (a*a/2, a*a):
            h1, h2 = shifted(p, delta, a*a), shifted(q, delta, a*a)
            assert squared_norm(commutator(h1, h2)) == delta**4/2
            assert a*a + delta <= 2*a*a <= 1
    print("Sharpness: 1, 2, 3 independent plane blocks; all three proposed "
          f"exponent families; {block_policies} block policies, 16 mixed-scale "
          "budgets and 6 variable-singular-floor shifts.")


if __name__ == "__main__":
    check_columns()
    check_factor_lift()
    check_embeddings()
    check_plane()
    check_upper()
    check_partition()
    check_sharpness()
