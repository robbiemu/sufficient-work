"""Exact checks for finite-keys.md. Standard library only."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, isqrt
from random import Random
from struct import pack, unpack


def split(k, n, r, b):
    for s in range(max(0, b-n), min(b, k)+1):
        x = F(comb(k-s, r), comb(k, r))
        y = F(comb(n-b+s, r), comb(n, r))
        yield s, x, y


def constants():
    for b, r, L, key_count, lower in [
        (30, 5, 100, 1064, F(2422406483, 48382401600)), (61, 1, 6, 76, F(5, 96)),
    ]:
        assert key_count == 64+2*r*L
        rows = list(split(16, 48, r, b))
        A = min(x+y for _, x, y in rows)
        penalty = 0
        for s, x, y in rows:
            M = max(x, y)
            if M < A:
                w = (A-M)/min(x, y)
                assert 0 < w <= 1
                assert w*(x+y)+(1-w)*M == A
                assert w*x*y == M*(A-M)
                penalty = max(penalty, w*x*y)
        assert penalty <= A*A/4
        assert (1-F(1, L))*A-(A*A/4 if penalty else 0) == lower > F(1, 20)
        stronger = (1-F(1, L))*A-penalty
        passing, n1, n2 = min((x+y-x*y, s, b+1-s) for s, x, y in split(16, 48, r, b+1))
        assert passing <= F(1, 20)
        print("cap", b, "r", r, "A", A, "lower", lower, "refined", stronger,
              "next", (n1, n2), "risk", passing)


def chain(k, n, r, L):
    rng = Random(77231)
    ins = range(k)
    out = range(k, k+n)
    marks = [(rng.sample(ins, r), rng.sample(out, r)) for _ in range(L)]
    f = [None]*(L+1)
    f[L] = rng.sample(range(n+2*r*L+1, k+n+2*r*L+1), k)
    for step in reversed(range(L)):
        f[step] = f[step+1].copy()
        for idx, i in enumerate(marks[step][0]):
            f[step][i] = n+1+2*r*step+idx
    past = rng.sample(range(1, n+1), n)
    for step, (im, om) in enumerate(marks):
        left = f[step]+past
        for idx, j in enumerate(om):
            past[j-k] = n+1+2*r*step+r+idx
        right = f[step+1]+past
        bad = f[step]+past
        assert all(len(set(row)) == k+n for row in (left, right, bad))
        assert min(left[:k]) > max(left[k:]) and min(right[:k]) > max(right[k:])
        assert {i for i in range(k+n) if left[i] != bad[i]} == set(om)
        assert {i for i in range(k+n) if right[i] != bad[i]} == set(im)
        new = set(sorted(range(k+n), key=lambda j: -bad[j])[:k])
        assert set(ins)-new == set(im) and new-set(ins) == set(om)
    print("chain", k, n, r, "steps", L, "all strict, marks and transitions verified")


def adaptive_intersection(k=3, n=4):
    # Given the sorted bad word, permutations of each stratum are independent.
    # Rules may read metric values and choose both the stratum and the next ID.
    checks = 0
    for r in (1, 2):
        ins = tuple(range(n-r, n))+tuple(range(n+r, n+k))
        out = tuple(range(n-r))+tuple(range(n, n+r))
        marked = set(range(n-r, n+r))
        for b, key in product(range(1, k+n), range(5)):
            def enumerate_events(a, c):
                hist = {}
                total = 0
                for left, right in product(permutations(a), permutations(c)):
                    total += 1
                    rem = [list(range(k)), list(range(k, k+n))]
                    stack = [list(left), list(right)]
                    z = key+3
                    for _ in range(b):
                        h = (z//2) % 2
                        if not rem[h]:
                            h = 1-h
                        if not stack[h]:
                            break
                        i = rem[h].pop(z % len(rem[h]))
                        score = stack[h].pop()
                        if score in marked:
                            break
                        z = (z+2)*(i+3)+score*score+5
                    else:
                        if z % 3:
                            s = k-len(rem[0])
                            hist[s] = hist.get(s, 0)+1
                return {s: F(v, total) for s, v in hist.items()}
            genuine = enumerate_events(ins, out)
            clean = enumerate_events(ins[r:], out[:-r])
            for s, x, y in split(k, n, r, b):
                assert genuine.get(s, 0) == x*y*clean.get(s, 0)
                checks += 1
    print("ordinary-stack intersection identities", checks)


def binary32(x):
    return unpack(">f", pack(">f", x))[0] == x


def rows():
    D = 2**24
    d = D//128
    assert (F(3, 10000)+F(1, D))**2+F(2, D) < F(1, 2000)**2
    assert 12*(F(1, 128)-F(64, 2**22)) > F(9, 100)
    assert 2 > (F(7, 5)+F(24, 2000))**2
    assert F(24, 2000)/F(9, 100)+F(24, 100)*2/F(7, 5) < F(4, 5)
    heads = []
    coordinates = set()
    max_left = 0
    for i in range(1, 65):
        a = d*(i <= 16)+4*i
        heads.append(F(a*a, a*a+d*d))
        for j in range(1, 1065):
            b = 5*j-3*(a//4)
            assert max(a, d, abs(b))*100 < D
            R = D**2-a*a-d*d-b*b
            h = isqrt(R)
            rem = R-h*h
            max_left = max(max_left, rem)
            assert rem < 2*D
            extra = [((rem >> bit) & 1) << (bit//2) for bit in range(25)
                     for _ in range(1+(bit % 2))]
            assert len(extra) == 37 and sum(v*v for v in extra) == rem
            assert ((D-h)**2+rem)*2000**2 < D**2
            assert 3*a+4*b == 5*4*j
            coordinates.update((a, d, b, h, 4*j, *extra))
    assert len(set(heads)) == 64 and min(heads[:16]) > max(heads[16:])
    assert all(binary32(v/D) and binary32(-v/D) and binary32(2*v/D) for v in coordinates)
    print("rows", 64*1064, "strict head, unit norm, exact key, binary32 factors, maximum residual numerator", max_left)


if __name__ == "__main__":
    assert __debug__
    constants()
    chain(16, 48, 5, 100)
    chain(16, 48, 1, 6)
    adaptive_intersection()
    rows()
