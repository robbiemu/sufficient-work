"""Independent, finite checks of rank updates, short averages and affine addresses. No external packages."""

from fractions import Fraction as F
from itertools import combinations, product


def check_updates(p):
    vectors = list(product(range(p), repeat=2))
    matrices = list(product(vectors, repeat=2))

    def ker(rows):
        return sum(
            1 << i
            for i, (x, y) in enumerate(vectors)
            if all((a * x + b * y) % p == 0 for a, b in rows)
        )

    def tr(rows):
        return tuple(zip(*rows))

    K = {A: ker(A) for A in matrices}
    dim = {p**i: i for i in range(3)}

    def d(mask):
        return dim[mask.bit_count()]

    def add(A, D):
        return tuple(tuple((a + b) % p for a, b in zip(u, v)) for u, v in zip(A, D))

    count = tight = 0
    for t in range(3):
        factors = list(product(vectors, repeat=t))
        for P, Q in product(factors, repeat=2):
            D = tuple(
                tuple(sum(v[i] * w[j] for v, w in zip(P, Q)) % p for j in range(2))
                for i in range(2)
            )
            kp, kq = ker(P), ker(Q)
            for A in matrices:
                new = add(A, D)
                x, y = K[A], K[tr(A)]
                xx, yy = K[new], K[tr(new)]
                assert xx & kq == x & kq and yy & kp == y & kp
                s, ss = d(x), d(xx)
                a, b = s - d(x & kq), s - d(y & kp)
                assert ss <= s + t - a - b
                tight += ss == s + t - a - b
                count += 1
    print("updates", p, count, "tight", tight)


def check_average(p):
    # V one dimensional, G_i the 22 standard column vectors in F_p^22.
    # delta=1/2, L=20, T=128. All nonzero subspaces jointly hit 22 > 21.
    T = 128
    dist, ranks = [F(1)] + [F(0)] * (p - 1), []
    for _ in range(T + 1):
        ranks.append(1 - dist[0] ** 22)
        dist = [(dist[i] + dist[i - 1]) / 2 for i in range(p)]
    avg = sum(ranks[:-1]) / T
    drift = sum(ranks[i + 1] - ranks[i] for i in range(T)) / T
    assert avg >= F(1, 2)
    assert drift == ranks[T] / T <= F(1, T)
    if p != 2:
        assert ranks[2] > ranks[1]
    print("average", p, "rounded", round(float(avg), 8))


def check_affine(n):
    # For n<2000 the h=b terminal outputs alone enumerate all
    # points supported on at most b coordinates.
    count = 0
    for b in range(n + 1):
        points = {
            sum((w >> j & 1) << i for j, i in enumerate(s))
            for s in combinations(range(n), b)
            for w in range(1 << b)
        }
        for rows in product(range(1 << n), repeat=b):

            def image(xs):
                return {
                    sum(((a & x).bit_count() % 2) << j for j, a in enumerate(rows))
                    for x in xs
                }

            assert image(points) == image(range(1 << n))
            count += 1
    print("all binary matrices with n <= 4, exactly", n, "columns:", count)


def check_hadamard_boundary():
    # A diagonal change has rank d but breaks the hypothesis for k>=2.
    for k in range(2, 10):
        d = 1 << k

        def switched(i, j):
            return 1 - 2 * (((i & j).bit_count() + (i == j)) % 2)

        assert sum(switched(0, j) * switched(3, j) for j in range(d)) == -4
    # The full-line budget for the sample is distinct from the panel count.
    # Even for the minimal illustrative C_1=1, at k=256 the sample exists
    # and the k+1 translates can require more than the entire panel budget.
    k = 256
    q = (pow(k + 2, 8) - 1).bit_length()
    h = ((1 << q) * (k + 1) - 1).bit_length()
    assert 2 * h <= k - q
    assert (1 << (2 * h)) > 1 + k * 6 * q
    print(
        "diagonal counterexamples=8 sample length bits",
        2 * h,
        "panel limit",
        1 + k * 6 * q,
    )


eps = F(1, 10**6)
q, r = 1 + 2 * eps, F(1, 4) + 4 * eps
assert q > r
assert (4 * q + r) / 5 == F("0.8500024") < F("0.9999")
assert q * F("0.9996") == F("0.9996019992") < F("0.9999")
for p in [2, 3]:
    check_updates(p)
for p in [2, 3, 5]:
    check_average(p)
for n in range(5):
    check_affine(n)
check_hadamard_boundary()
