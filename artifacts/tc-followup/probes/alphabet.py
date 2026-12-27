"""Exact finite-alphabet boundary for perfect-set completeness, no floating arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import comb

K, N = 16, 48


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def samples(size, final, special, illegal):
    # A clean observation contains no illegal rows. In a uniform sample
    # each choice of visible middle levels has this probability.
    normal = size-len(special)-illegal
    assert normal >= 0
    for vector in product((False, True), repeat=len(special)):
        seen = {j for j, bit in zip(special, vector) if bit}
        prob = F(choose(normal, final-len(seen)), comb(size, final))
        if prob:
            yield seen, prob


def clean(a, b):
    return not a or not b or min(a) > max(b)


def policy(i, o, lo, hi):
    # Central levels are named 1,2,3. lo and hi count invalid candidates.
    total = F()
    for a, p in samples(K, 13, i, lo):
        for b, q in samples(N, 45, o, hi):
            if not clean(a, b):
                continue
            if 1 in a:
                leave = 3
            elif 3 in b:
                leave = 0
            else:
                leave = F(48, 61) if 2 in a else F(39, 61)
            for m, z in ((int(leave), 1-(leave % 1)), (int(leave)+1, leave % 1)):
                if not z:
                    continue
                for aa, u in samples(3, 3-m, i-a, lo):
                    for bb, v in samples(3, m, o-b, hi):
                        if clean(a | aa, b | bb):
                            total += p*q*z*u*v
    return total


def first_two():
    assert min(F((K-s)*(N-15+s), K*N) for s in range(16)) == F(1, 16)
    print("64 levels, worst risk floor at cap 15", F(1, 16), "at cap 16", 0)

    for cap in (52, 53):
        d = K+N-cap
        floor = F(d*(d+1), 4*K*N)
        for left in range(d+1):
            right = d-left
            x = sum(max(0, N-cap+i) for i in range(1, K-left+1))+left*right
            y = sum(max(0, K-cap+i) for i in range(1, N-right+1))+left*right
            assert x+y == d*(d+1)//2+left*right
            assert F(x+y, 2*K*N) >= floor
        tail = 0
        for i in range(1, K+1):
            for j in range(1, N+1):
                tail += i+j > cap
        assert F(tail, 2*K*N) == floor
        assert (floor <= F(1, 20)) == (cap == 53)
        print("65 levels, exact minimax risk at cap", cap, floor)
    for cap in (60, 61):
        ratio = F(K+N-cap, K+N)
        assert (ratio <= F(1, 20)) == (cap == 61)
        print("66 levels, single-row lower bound at cap", cap, ratio)


def main():
    assert __debug__
    first_two()
    count = perfect = 0
    peak = F()
    for labels in product("-IO", repeat=3):
        i = {k for k, label in enumerate(labels, 1) if label == "I"}
        o = {k for k, label in enumerate(labels, 1) if label == "O"}
        for lo, hi in product(range(4), repeat=2):
            # Outside the overlap there are exactly N low and K high levels.
            if lo > len(o)+hi or hi > len(i)+lo:
                continue
            prob = policy(i, o, lo, hi)
            count += 1
            if lo == hi == 0 and clean(i, o):
                perfect += 1
                assert prob == 1
            else:
                peak = max(prob, peak)
                assert prob <= F(1, 20)
    print("67 levels, cases with each invalid count <=3", count, "perfect", perfect, "peak bad risk", peak)
    print("Larger invalid counts always hit.")
    assert peak == F(3, 61)
    for label, v in [
            ("49 I and 50 O", F(3, 16)*(F(3, 48)+F(45, 48)*F(13, 61))),
            ("50 I and 51 O", F(3, 48)*(F(3, 16)+F(13, 16)*F(45, 61))),
            ("49 I and 51 O", F(3, 16)*F(3, 48))]:
        print(label, "upper", v)
        assert v <= F(1, 20)

    # All four corners and auxiliary one-row failures. One-based levels.
    left_i, left_o = list(range(52, 68)), list(range(2, 50))

    def misses(a, b):
        assert len(set(a+b)) == K+N and 1 <= min(a+b) <= max(a+b) <= 68
        return len(set(sorted(a+b, reverse=True)[:K]) & set(b))

    def change(a, j, v):
        z = a.copy()
        z[j] = v
        return z

    assert misses(left_i, left_o) == 0
    for s in range(K):
        a = change(left_i, s, 50)
        assert misses(a, left_o) == 0
        for j in range(K):
            assert misses(change(a, j, 1), left_o) == 1
        for t in range(N):
            assert misses(a, change(left_o, t, 51)) == 1
    for t in range(N):
        b = change(left_o, t, 51)
        assert misses(left_i, b) == 0
        for j in range(N):
            assert misses(left_i, change(b, j, 68)) == 1
    print("68 levels, 768 crossings and", K*K+N*N, "single-row neighbors checked")
    debit = F(max(i*(3-i) for i in range(4)), K*N)
    risk = (F(1, K)+F(1, N))*3-debit
    floor = risk/(1+F(K, N)+F(N, K))
    print("intersection charge", debit, "necessary risk", floor)
    assert floor > F(1, 20)


if __name__ == "__main__":
    main()
