"""Replay anchored Walsh switches. Bit 1 means sign -1, all correlations unnormalized."""
from math import log, sqrt
from random import Random


def rank(rows):
    basis = {}
    for r in rows:
        while r:
            i = r.bit_length()
            if i not in basis:
                basis[i] = r
                break
            r ^= basis[i]
    return len(basis)


def replay(k, t, seed):
    d = 1 << k
    cutoff = sqrt(2 * d * log(4 * d))
    low = t - 1
    V = range(t)  # coordinate subspace, eta(y) = y & low
    A, D = {0, t + 3, 2*t + 5}, {0, 1, 2}
    available = sorted(set(range(d)) - {a ^ v for a in A for v in V})
    W = [sum(((x & y).bit_count() & 1) << y for y in range(d)) for x in range(d)]
    assert rank(W) == k
    if seed is None:
        s = sum(((y & (y >> (k//2))).bit_count() & 1) << y for y in range(d))
    else:
        s = Random(seed).getrandbits(d)
    b = [d - 2*(w ^ s).bit_count() for w in W]
    if sum(u >= sqrt(d)/2 for u in b) < sum(-u >= sqrt(d)/2 for u in b):
        s ^= (1 << d) - 1
        b = [-u for u in b]
    initial = max(map(abs, b))
    assert initial <= cutoff and (initial == sqrt(d)) == (seed is None)
    choices = []
    for eta in sorted(set(V) - {y & low for y in D}):
        C = sum(1 << y for y in range(eta, d, t))
        values = [d//t - 2*((w ^ s) & C).bit_count() for w in W]
        for z, u in enumerate(values):
            assert t*u == sum((-1)**(eta & v).bit_count()*b[z ^ v] for v in V)
        z = max(available, key=lambda x: abs(values[x]))
        choices.append((abs(values[z]), eta, z, C, values[z]))
    chosen, total, used = [], 0, 0
    for piece in sorted(choices, reverse=True):
        chosen.append(piece)
        total += piece[0]
        used |= piece[3]
        if total > cutoff:
            break
    assert total > cutoff
    x0 = next(x for x in available if all((x ^ z) >= t for _, _, z, _, _ in chosen))
    residual = d - used.bit_count() - 2*((W[x0] ^ s) & ~used).bit_count()
    B = W.copy()
    for _, _, z, C, value in chosen:
        target = W[z] if (value < 0) == (residual < 0) else ~W[z]
        flip = (W[x0] ^ target) & C
        assert flip.bit_count() * (2*t) == d
        for v in V:
            B[x0 ^ v] ^= flip
            B[z ^ v] ^= flip
        assert (B[x0] ^ target) & C == 0
    assert all(B[a] == W[a] for a in A)
    assert all((r ^ w) & (1 << y) == 0 for r, w in zip(B, W) for y in D)
    for i, r in enumerate(B):
        assert r.bit_length() <= d
        assert all((r ^ q).bit_count() == d//2 for q in B[:i])
    radius = sum((r ^ w).bit_count() for r, w in zip(B, W))
    scores = [abs(d - 2*(r ^ s).bit_count()) for r in B]
    m = len(chosen)
    assert radius == m*d and rank(B) <= k + m
    assert scores[x0] == abs(residual) + total > cutoff
    print(f'{d=} {t=} {seed=} {initial=} {cutoff=:.4f} {x0=} {residual=} {total=}',
          f'target={scores[x0]} peak={max(scores)} {radius=} rank={rank(B)}/{k+m}',
          [(eta, z, u) for _, eta, z, _, u in chosen])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to keep checks enabled')
    replay(8, 16, None)
    replay(8, 16, 0)
    replay(10, 8, 1)
