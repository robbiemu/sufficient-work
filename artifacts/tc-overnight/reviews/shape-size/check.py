"""Independent checks for shape-rate.md. Run from the checkout root."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


def splits(limit):
    for r in range(1, limit + 1):
        for h in range(1, limit // r + 1):
            for q in range(1, limit // (r * h) + 1):
                yield r, h, q


def rounded(*lengths):
    return sum((x - 1).bit_length() for x in lengths)


def components(r, q, mask):
    groups = []
    for i, j in product(range(r), range(q)):
        if mask & (1 << (q * i + j)):
            edge = {i, r + j}
            for old in groups.copy():
                if old & edge:
                    groups.remove(old)
                    edge |= old
            groups.append(edge)
    return [(sum(x < r for x in group), sum(x >= r for x in group))
            for group in groups]


def below_threshold(square_left, square_right):
    b = 3 + square_left + square_right
    ns = ne = nc = nr = nq = 0
    for r, h, q in splits(2 ** (b - 1)):
        ns += 1
        if min(r, h, q) == 1:
            continue
        for mask in range(1, 1 << (r * q)):
            ne += 1
            parts = components(r, q, mask)
            if len(parts) == 1:
                nc += 1
                continue
            if square_left and all(x == 1 for x, _ in parts) and r == 2:
                nr += 1
                new = 1, r * h, q
            elif square_right and all(y == 1 for _, y in parts) and q == 2:
                nq += 1
                new = r, h * q, 1
            else:
                raise AssertionError((r, h, q, parts))
            assert rounded(*new) <= rounded(r, h, q)
            assert new[0] * new[1] * new[2] <= r * h * q
    print(f"b<{b} square_left={square_left} square_right={square_right} splits={ns} "
          f"nonsingleton graphs={ne} connected={nc} fold U={nr} fold W={nq}")


def times(c, v):
    return tuple(c * x for x in v)


def mul(A, B):
    return tuple(tuple(sum(x * y for x, y in zip(row, col, strict=True))
                       for col in zip(*B)) for row in A)


def scale(c, A):
    return tuple(times(c, row) for row in A)


def columns(*cols):
    return tuple(zip(*cols, strict=True))


def diag(*v):
    return tuple(tuple(x if i == j else 0 for j in range(len(v)))
                 for i, x in enumerate(v))


def rank(A):
    rows = [list(map(Q, row)) for row in A]
    count = 0
    for j in range(len(A[0])):
        p = next((row for row in rows if row[j]), None)
        if p is None:
            continue
        rows.remove(p)
        count += 1
        for row in rows:
            c = row[j] / p[j]
            row[:] = [a - c * b for a, b in zip(row, p)]
    return count


@cache
def low_choices(h, q, modes):
    """Matrix slots for two lows after normalizing one unsplit high group."""
    assert 8 <= h * q < 12
    if h < 2 or q < 3:
        return ()
    # Work in the first two coordinates. Anchor words have zero tail.
    # In this range either every v or every W is specified by the high.
    assert h == 2 or q == 3
    z = Q(4, 25), Q(3, 25)
    choices = []
    for (i, u), (j, w) in product(product(range(h), range(q)), repeat=2):
        first = {0: (1, 1), 1: (2, 3)}
        for label, second, a in [(i, u, 1), (j, w, 2)]:
            if second < 3:
                v = times(a * modes[second], z)
                if first.setdefault(label, v) != v:
                    break
        else:
            if u == w and first[j] != times(2, first[i]):
                continue
            # Repeated entries can be merged. With distinct W, equal low
            # second products force distinct U exactly when u and w differ.
            choices.append(1 + (u != w))
    return tuple(choices)


def audit_counts(p, modes):
    joint = separate = 12 * p
    for r, h, q in splits(12 * p - 1):
        if r < p or h * q < 8:
            continue
        assert r < 2 * (p - 1) + 1
        for rows in low_choices(h, q, modes):
            if r >= p - 1 + rows:
                joint = min(joint, r * h * q)
                if rows == 1:
                    separate = min(separate, r * h * q)
    assert separate == 12 * p
    if modes == (1, 3, 5):
        b = rounded(8 * p)
        assert joint == min(separate, 10 * (p + 1))
        assert rounded(joint) == rounded(p, 3, 4) == b + 1
        assert rounded(p + 1, 2, 5) == b + 2
        print(f"p={p} joint={joint} separate={separate} "
              f"packed exact={b+1} fieldwise (p+1,2,5)={b+2}")
    else:
        assert modes == (1, 2, 5) and joint == 9 * (p + 1)
        print(f"changed modes={modes} p={p} joint={joint} separate={separate}")


def fixture(k, m, p, modes):
    """Generate the source and test the codewords with exact arithmetic."""
    d = Q(1, (120 * p * m) ** (2 * k + 3))
    eps = Q(1, 101)
    I = diag(*([1] * k))
    g = (1,) * m
    c = (-1, 0, 1) + (0,) * (m - 3)
    Z = [tuple(1 + (i == j) for i in range(m)) for j in range(3, k + 1)]
    t = (4, 3) + (0,) * (k - 2)
    w = (Q(-3, 5), Q(4, 5)) + (0,) * (k - 2)
    low = columns(g, tuple(2 + x for x in c), *Z)
    second = (tuple(x - 2*d*y for x, y in zip(t, w)), times(d, w), *I[2:])
    S0 = mul(low, second)
    f = [(1, 1) + (0,) * (k - 2), (2, 3) + (0,) * (k - 2)]
    P = columns(*f, *I[2:])
    inv = ((3, -2) + (0,) * (k - 2), (-1, 1) + (0,) * (k - 2), *I[2:])
    E, Ei = (tuple(tuple(x + b for x in row) for row in I)
             for b in (Q(1, 10*k), Q(-1, 11*k)))
    assert mul(P, inv) == mul(E, Ei) == I
    groups = [low]
    for i in range(1, p):
        x = (1, 1, 2 + Q(i, 4*p)) + (1,) * (m - 3)
        y = (1, 2) + (1,) * (m - 2)
        groups.append(columns(x, y, *(tuple(a + b - 1 for a, b in zip(x, z))
                                       for z in Z)))
    for X in groups:
        assert rank(X) == k
    for X, Y in combinations(groups, 2):
        assert rank(tuple(x + y for x, y in zip(X, Y))) > k

    books = {name: [set(), set(), set()] for name in ("approach", "three", "joint")}
    labels = {name: [{}, {}, {}] for name in books}
    clashes = {name: set() for name in books}
    types = set()
    draws = 0
    for i, X in enumerate(groups):
        for j, lam in product(range(2), modes if i else [None]):
            draws += 1
            a, s = f[j][:2]
            Y = columns(f[j] if i else times(a, I[0]))
            W = scale(lam, I) if i else second
            source = mul(X, Ei), mul(E, Y), mul(E, W)
            assert all(x > 0 for A in source for row in A for x in row)
            F, S = (mul(source[0], B) for B in source[1:])
            z = times(Q(1, lam), f[j]) if i else times(Q(a, 25), t)
            assert rank(S) == k and mul(S, columns(z)) == F
            types.add(z)
            if i:
                approach = joint = X, columns(f[j]), W
                three = mul(X, P), columns(I[j]), scale(lam, inv)
            else:
                approach = (columns(g, times(eps, c), *Z), columns(f[j]),
                            (t, times(d / eps, w), *I[2:]))
                three = low, Y, second
                if modes == (1, 3, 5):
                    weights = (Q(25, 4), Q(25*s, 3*a)) + (1,) * (k - 2)
                    U = mul(S0, diag(*(Q(1, x) for x in weights)))
                    joint = U, columns(f[j]), diag(*weights)
                else:
                    joint = scale(Q(a, 2), S0), columns(times(Q(2, 25), t)), scale(Q(2, a), I)
            for name, code in (("approach", approach), ("three", three), ("joint", joint)):
                U, v, V = code
                assert mul(U, V) == S
                err = sum((x[0] - y[0])**2 for x, y in zip(mul(U, v), F))
                assert err == (2 * (s * eps)**2 if not i and name == "approach" else 0)
                for field, (key, word) in enumerate(zip(source, code)):
                    books[name][field].add(word)
                    if labels[name][field].setdefault(key, word) != word:
                        clashes[name].add(field)
    size = {name: tuple(map(len, fields)) for name, fields in books.items()}
    assert len(types) == 8 and draws == 2 + 6 * (p - 1)
    assert size["approach"] == (p, 2, 4) and size["three"] == (p, 3, 4)
    assert size["joint"] == ((p+1, 2, 5) if 3 in modes else (p+1, 3, 3))
    assert clashes == {"approach": set(), "three": set(), "joint": {0, 2}}
    print(f"k={k} m={m} n={k} p={p} modes={modes} draws={draws} books={size}")


def zero_first():
    e = diag(1, 1, 1)
    U, V = columns(*e[:2]), columns(*e[1:])
    A, B = e[:2], e[1:]
    S, T = mul(U, A), mul(V, B)
    assert rank(S) == rank(T) == 2
    assert rank(S + T) == rank(tuple(x + y for x, y in zip(S, T))) == 3
    assert [(r, h, q) for r, h, q in splits(4) if r >= 2 and q >= 2] == [(2, 1, 2)]
    v = columns((1, 0))
    for a in [Q(1, 2), Q(1, 17), Q(1, 10000)]:
        assert mul(scale(a, U), scale(1/a, A)) == S
        assert mul(scale(a, U), v) == columns(times(a, e[0]))
        assert mul(V, v) == columns(e[1])
    print("zero first allowed at two bits forces (2,1,2), reciprocal scaling verified")


if __name__ == "__main__":
    manifest = Path(__file__).with_name("inputs.sha256")
    expected, filename = manifest.read_text().strip().split()
    assert sha256(Path(filename).read_bytes()).hexdigest() == expected
    print(f"verified {filename} {expected}")
    for left, right in product([False, True], repeat=2):
        below_threshold(left, right)
    for p in (2, 4, 8, 16, 32, 64):
        audit_counts(p, (1, 3, 5))
    for dims in [(2, 3, 2), (3, 6, 4), (4, 5, 8)]:
        fixture(*dims, (1, 3, 5))
    audit_counts(8, (1, 2, 5))
    fixture(2, 3, 8, (1, 2, 5))
    zero_first()
    print("All checks passed.")
