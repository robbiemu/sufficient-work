"""Independent exact cases for the fixed-axis tests. Requires Python 3.11."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor, gcd, prod


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def tr(a):
    return tuple(zip(*a, strict=True))


def mul(a, b):
    return tuple(tuple(dot(x, y) for y in tr(b)) for x in a)


def scale(a, s):
    return tuple(tuple(x*s for x in row) for row in a)


def cross(u, v):
    return tuple(u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3))


def fibers():
    # Six unoriented, distinct ternary rows in dimension three.
    rows = [u for u in product((-1, 0, 1), repeat=3) if u > (0, 0, 0)]
    counts = [0]*5
    good = 0
    for a in combinations(rows, 6):
        volumes = {abs(dot(x, cross(y, z))) for x, y, z in combinations(a, 3)} - {0}
        assert volumes
        counts[max(volumes)] += 1
        # Intersect the column space with two coordinate hyperplanes.
        # The primitive generator must fit the ternary alphabet on every such line.
        heights = []
        for x, y in combinations(a, 2):
            v = [abs(dot(row, cross(x, y))) for row in a]
            heights.append(max(v)//gcd(*v))
        assert (max(heights) == 1) == (len(volumes) == 1)
        good += len(volumes) == 1
    assert sum(counts) == 1716 and good == counts[1] + 1
    print("rank 3, counts by largest minor 1..4", counts[1:], "qualifying matrices", good)


def loss(a, split):
    return tuple(sum(abs(x)-x*x for row in a for x in row[l:h])
                 for l, h in ((0, split), (split, len(a[0]))))


def verify(x, y, law, split):
    t = mul(x, y)
    atoms = [(p, u, v, mul(u, v)) for p, u, v in law]
    assert sum(p for p, *_ in atoms) == 1 and all(p > 0 for p, *_ in atoms)
    for k, matrix in enumerate((x, y, t), 1):
        for i, row in enumerate(matrix):
            for j, a in enumerate(row):
                assert -1 <= a <= 1
                assert all(atom[k][i][j] in (floor(a), ceil(a)) for atom in atoms)
                assert sum(atom[0]*atom[k][i][j] for atom in atoms) == a
    return loss(t, split)


def adjacent(a, h):
    return tuple(tuple((1 if x > 0 else -1)*int(h < abs(x)) for x in row) for row in a)


def completion():
    # An intermediate TU plane. Neither the product line nor the full
    # exterior hyperplane on either side passes the basis test.
    x = tr(((1, 0, 1, 0), (0, 1, -1, 0), (Q(-1, 2), Q(1, 2), Q(1, 2), Q(1, 2)),
            (0, 0, 0, 0)))
    y = scale(((2, -1, -2), (4, -2, -4), (0, 0, 0)), Q(1, 8))
    y += ((Q(2, 3), Q(2, 3), Q(1, 3)),)
    assert all(dot(col, (-1, 1, 1, -3)) == 0 for col in tr(x))
    assert all(dot(row, (1, -2, 2)) == 0 for row in y)
    assert mul(x, y) == tuple(tuple(c*z for z in y[0]) for c in (1, 2, -1, 0))
    law = [(Q(1, 24), adjacent(x, Q(i, 24)), adjacent(y, Q(i, 24))) for i in range(24)]
    for start in (0, 2):
        a, b = tr(tr(x)[start:]), y[start:]
        draws = [(p, tr(tr(u)[start:]), v[start:]) for p, u, v in law]
        k = len(b)
        # A nonorthogonal basis change mixes the two exterior completions.
        def shear(q):
            return tuple(tuple(int(i == j)+q*int(i < k-1 and j == k-1)
                               for j in range(k)) for i in range(k))
        left, right = mul(a, shear(-3)), mul(shear(3), b)
        assert mul(left, right) == mul(a, b)
        assert mul(left, shear(3)) == a and mul(shear(-3), right) == b
        forward = verify(a, b, draws, 1)
        reverse = verify(tr(b), tr(a), [(p, tr(v), tr(u)) for p, u, v in draws], 2)
        assert sum(forward) == sum(reverse)
        print("completion", 14*k, "bits", *forward, "transpose", *reverse)


H = ((1, 0), (0, 1), (1, 1), (1, -1))
J = ((1, 0), (2, 0), (0, 1))


def matching(y):
    # The six equiprobable draws have at most one occupied slot except
    # for the first draw. Fill signed output demands greedily, last slot first.
    x = scale(H, Q(1, 6))
    t = mul(x, y)
    n = len(t[0])
    assigned = [[[0]*n for _ in range(2)] for _ in H]
    for i, row in enumerate(t):
        for j, z in enumerate(row):
            need = abs(z)
            for l in (1, 0):
                if z*H[i][l]*y[l][j] > 0:
                    chosen = min(6*need, abs(y[l][j]))
                    assigned[i][l][j] = chosen
                    need -= chosen*Q(1, 6)
            assert need == 0
    for slots in ((0, 1), (2, None), (3, None), (None, 2), (None, 3), (None, None)):
        u = tuple(tuple(h*int(slots[l] == i) for l, h in enumerate(row))
                  for i, row in enumerate(H))
        choices = []
        for l, i in enumerate(slots):
            for j, a in enumerate(y[l]):
                q = (assigned[i][l][j] if i is not None else
                     2*abs(a)-sum(w[l][j] for w in assigned)*Q(1, 3))
                assert 0 <= q <= 1
                choices.append([(p, v) for p, v in ((1-q, 0), (q, 1 if a > 0 else -1)) if p])
        # Enumerate conditionally independent scalar draws within each slot.
        for draw in product(*choices):
            probs, values = zip(*draw)
            yield prod(probs)*Q(1, 6), u, (values[:n], values[n:])


def same_spaces():
    t = Q(1, 24)
    y = scale(tr(J), t)
    easy = [(t, H, adjacent(y, i*t)) for i in range(24)]
    print("same spaces, fixed weight", *verify(H, y, easy, 2))
    hard = mul(((1, 2), (1, 1)), y)
    z = mul(H, hard)
    assert sum(dot(row, row) for row in z) == 45*t*t < 1
    assert 16*3*dot(tr(z)[1], tr(z)[1]) > 1
    # A required first pivot is missing from every adjacent output in
    # the corresponding space, even allowing arbitrary integer pivots.
    for f, target in ((H, tr(z)[0]), (J, z[0])):
        assert target[0] > 0
        for pivot in product((-1, 0, 1), repeat=2):
            if all(floor(a) <= dot(row, pivot) <= ceil(a)
                   for row, a in zip(f, target, strict=True)):
                assert pivot[0] == 0
    x, v = scale(H, Q(1, 6)), scale(hard, 6)
    law = list(matching(v))
    print("same spaces, random pair", *verify(x, v, law, 2),
          "transpose", *verify(tr(v), tr(x), [(p, tr(b), tr(a)) for p, a, b in law], 1))


def penalty():
    assert mul(tr(H), H) == ((3, 0), (0, 3))
    for p, q in product(range(-2, 3), repeat=2):
        z = [dot(row, (p, q)) for row in H]
        assert dot(z, z) >= 3*(abs(p)+abs(q))
        assert dot(z[2:], z[2:]) >= 2*(abs(p)+abs(q))
    for t in (Q(1, 12), Q(1, 24), Q(1, 97)):
        x, y = scale(H, Q(1, 6)), scale(tr(H), 6*t)
        mixed = verify(x, y, matching(y), 2)
        # Activate all deterministic-side partner entries in a single event.
        fixed = tuple(sum(t*u*u-(t*u)**2 for row in mul(H, tr(H)) for u in row[l:l+2])
                      for l in (0, 2))
        assert mixed == (6*t-6*t*t, 8*t-12*t*t)
        assert fixed == (mixed[0], mixed[1]+4*t)
        print("32 bits, t", t, "random", *mixed, "fixed", *fixed)


def simplex():
    endpoint = Q(1, 4)+Q(5, 128**2)+Q(100, 256)
    assert 16*15*endpoint/256 < 1
    assert 16*15*Q(100, 256) > 1
    for s in (1, Q(1, 16)):
        row = [s*Q(1, 2)]*10 + [s*Q(1, 128)]*20 + [s*Q(i, 16) for i in range(1, 11)]
        assert loss([row], 30) == (s*Q(165, 32)-s*s*Q(10245, 4096),
                                   s*Q(55, 16)-s*s*Q(385, 256))
        print("simplex", s, "losses", *loss([row], 30))
    assert 14+14+2*14+4*min(15, 20) == 116
    print("simplex charges", *(2*k*(15+20) for k in (14, 15, 116)))


if __name__ == "__main__":
    fibers()
    completion()
    same_spaces()
    penalty()
    simplex()
