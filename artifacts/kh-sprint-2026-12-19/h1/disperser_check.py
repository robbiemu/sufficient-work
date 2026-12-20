"""Small checks of the rank-disperser proof, not its asymptotic construction."""

from fractions import Fraction
from itertools import product


def dot(x, y):
    return (x & y).bit_count() % 2


def act(a, x):
    return sum(dot(row, x) << i for i, row in enumerate(a))


def dim(space):
    n = len(space)
    assert n and not n & (n - 1)
    return n.bit_length() - 1


def image(a, space):
    return {act(a, x) for x in space}


def ker(a, space):
    return {x for x in space if not act(a, x)}


def perp(space, n):
    return {x for x in range(1 << n) if not any(dot(x, y) for y in space)}


def rank(a, space):
    return dim(image(a, space))


def subspaces(n):
    spaces = {frozenset([0])}
    for _ in range(n):
        spaces |= {s | {x ^ y for y in s} for s in spaces for x in range(1 << n)}
    return spaces


def average_step():
    # Every binary matrix space of 2-by-2 matrices, every quotient of the target.
    count = strict = 0
    for space in subspaces(4):
        maps = [(a & 3, a >> 2) for a in space]
        for removed in subspaces(2):
            lookup = [min(y ^ z for z in removed) for y in range(4)]
            images = [{lookup[x] for x in image(a, range(4))} for a in maps]
            lhs = rhs = 0
            for i, a in enumerate(maps):
                ka = {x for x in range(4) if not lookup[act(a, x)]}
                for j, b in enumerate(maps):
                    lhs += dim({lookup[x] for x in image(b, ka)})
                    rhs += dim(images[i] & images[j])
            assert lhs <= rhs
            strict += lhs < rhs
            count += 1
    # diag(a,b,a+b) has symbolic rank three but no nonsingular binary value.
    ranks = [a + b + (a ^ b) for a, b in product(range(2), repeat=2)]
    assert max(ranks) == 2 and sum(ranks) == 6
    print(f"quotient_averages={count} strict={strict} diagonal_ranks={ranks}")


def defects(a, u):
    return ker(a, u), perp(image(a, u), len(a))


def update(a, p, q):
    out = list(a)
    for pi, qi in zip(p, q):
        for j in range(len(a)):
            if (pi >> j) & 1:
                out[j] ^= qi
    return tuple(out)


def verify_update(a, u, p, q):
    x, y = defects(a, u)
    b = update(a, p, q)
    xx, yy = defects(b, u)
    assert dim(x) == dim(y) and dim(xx) == dim(yy)
    assert dim(xx) <= dim(x) + len(p) - rank(q, x) - rank(p, y)
    assert ker(q, xx) <= x and ker(p, yy) <= y
    return x, y, xx, yy


def updates():
    count = new_x = new_y = 0
    for n, t in ((3, 1), (2, 2)):
        r = 2
        for u in subspaces(n):
            if dim(u) != r:
                continue
            for a in product(range(1 << n), repeat=r):
                for p in product(range(1 << r), repeat=t):
                    for q in product(range(1 << n), repeat=t):
                        x, y, xx, yy = verify_update(a, u, p, q)
                        new_x += bool(xx - x)
                        new_y += bool(yy - y)
                        count += 1
    print(f"updates={count} new_kernel={new_x} new_annihilator={new_y}")


def mul(a, b):
    # Carryless multiplication modulo X^8+X^4+X^3+X+1.
    z = 0
    while b:
        if b & 1:
            z ^= a
        a <<= 1
        if a & 256:
            a ^= 0x11B
        b >>= 1
    return z


def rows(*coords):
    return tuple(1 << i for i in coords)


def refresh():
    # Toy windows with 8-to-6 compressors of relative expected loss 1/16
    # for dimensions <=4. This toy uses different sizes than the proof.
    n = 14
    a = (0,) * 5 + rows(*range(5, n))
    q = rows(0, 1, 5)
    p = rows(0, 1, 5)
    x, y, xx, yy = verify_update(a, set(range(1 << n)), p, q)
    assert dim(x) == 5 and dim(xx) == 4 and xx - x and yy - y
    for z in range(1, 256):
        assert len({mul(seed, z) for seed in range(256)}) == 256
    samples = [0] * 256
    eps = Fraction(1, 16)
    old_loss = 0
    for side, old, new, cut in [(0, x, xx, q), (1, y, yy, p)]:
        w = [
            rows(0, 1, 5),
            rows(0, 1, 2, 3, 4),
            rows(*range(8)),
            rows(0, 1, 2, 3, 4, 6, 7, 8),
        ]
        if side:
            w = [tuple(reversed(v)) for v in w]
        f = [dim(ker(v, old)) for v in w]
        old_loss += sum(4**j * v for j, v in enumerate(f))
        assert f == [3, 0, 0, 0]
        # R1 and R3 without the update rows both miss the new bit 5.
        assert dim(ker(w[1] + w[3], new)) == 1
        assert dim(ker(w[1] + cut + w[3], new)) == 0
        for j in range(3):
            retained = () if j == 0 else w[j - 1] + cut
            source = w[1] + cut if j == 0 else w[j + 1]
            assert len(source) == 8
            words = [act(source, z) for z in ker(retained, new)]
            losses = []
            for seed in range(256):
                size = sum((mul(seed, z) & 63) == 0 for z in words)
                loss = dim(range(size))
                losses.append(loss)
                samples[seed] += 4**j * loss
            allowed = f[j + 1] + eps * (f[j - 1] if j else dim(new))
            assert Fraction(sum(losses), 256) <= allowed
    avg = Fraction(sum(samples), 256)
    assert avg <= (Fraction(1, 4) + 4 * eps) * old_loss + 2 * eps * dim(xx)
    print(
        f"shared_seeds={len(samples)} old_weighted_loss={old_loss} mean_new_loss={avg} perfect={samples.count(0)} missed_without_update_rows=1"
    )


def widths():
    tests = 0
    c, ratio = 10**10, Fraction(9999, 10000)

    def ceil(x):
        return -(-x.numerator // x.denominator)

    for s in [
        Fraction(2000),
        Fraction(2000999, 1000),
        Fraction(2010),
        Fraction(10**12) * ratio**37,
    ]:
        for j in (0, 1, 2, 15, 30):
            w = c * 2**j * s
            for n in (ceil(w * ratio) + 1, ceil(w), ceil(2 * w), ceil(3 * w)):
                t = s // 1000
                out = min(n, ceil(w * ratio))
                if out == n:
                    continue
                p = out if not j else out - min(n, ceil(w / 2)) - t
                m = min(n, ceil(2 * w)) + (0 if j else t)
                assert 6 * p >= m and p >= 8 * (10**7 + 1) * s
                tests += 1
    print(f"unclipped_width_cases={tests}")


if __name__ == "__main__":
    average_step()
    updates()
    refresh()
    widths()
