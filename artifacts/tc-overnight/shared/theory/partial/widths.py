"""Exact rational fixtures for widths.md. Requires block.py and check.py."""
from fractions import Fraction as F
from block import STATES, eye, join, mul, product, projection, scale, sq, sub


def losses(z, d):
    ident = eye(d)
    first = sum(F(w, 10)*sq(sub(product(z[i], z[j]), scale(u, ident)))
                for w, i, j, _, u, _ in STATES)
    second = sum(F(w, 10)*sq(sub(product(z[i], z[j]), scale(v, ident)))
                 for w, i, _, j, _, v in STATES)
    return first, second


def exact_frames(r):
    q, p = r//2, (r+1)//2
    basis = eye(2*r+p)
    u1, u2 = basis[:p], basis[p:r]
    v1, v2 = basis[r:r+p], basis[r+p:2*r]
    h = basis[2*r:]
    frames = [u1+u2, v2+h, v1+u2, u1+h[:q], v1+v2, u1+u2]
    assert all(product(x, x) == eye(r) for x in frames)
    z = dict(enumerate(frames))
    z.update(dict(zip('sgtf', frames[1:5])))
    z['h'] = z['j'] = scale(0, z[0])
    assert losses(z, r) == (0, 0)
    print(f'r={r}: p={p}, q={q}, width={len(basis)}, zero losses')


def scalar_channel(a):
    vals = [F(1,a), F(1,a), F(1,a), F(1,a), 0, a]
    z = {i: [[x]] for i, x in enumerate(vals)}
    z['s'] = z['g'] = z['t'] = [[a]]
    z['f'] = z['h'] = z['j'] = [[0]]
    assert losses(z, 1) == (F(1,10)+F(2,5*a**4), 0)


def complement_identity(d, s):
    # One shared s-dimensional orthogonal summand and noncommuting d-planes.
    k = 2*d+s
    unit = eye(k)
    zeros = [[F(0)]*s for _ in range(d)]
    a = projection(unit[:d])
    b = projection(join(join(eye(d), scale(2, eye(d))), zeros))
    r = projection(unit[2*d:])
    ca, cb = sub(unit, a), sub(unit, b)
    assert mul(ca, r) == mul(cb, r) == r
    assert sq(sub(mul(ca, cb), r)) == sq(mul(a, b))
    # Take P1=A, P2=B, P3=A, P4=B, P5 the complement of B off R.
    last = sub(cb, r)
    assert sq(mul(b, last)) == 0
    first_term = mul(mul(ca, cb), last)
    middle_term = mul(mul(mul(ca, b), a), last)
    tail_term = mul(mul(ca, b), first_term)
    assert sub(sub(mul(ca, last), first_term), middle_term) == tail_term


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for r in range(1, 7):
        exact_frames(r)
    for a in (1, 2, 5, 11):
        scalar_channel(a)
    for d, s in ((3, 1), (5, 2)):
        complement_identity(d, s)
    print('width-one losses and complementary projection identities pass')
