"""Exact independent checks for 64 to 68 numerical levels and both updates."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, isqrt, perm


K, N = 16, 48
TARGET = F(2305, 48384)


def early_bounds():
    for cap in range(17):
        # Each omitted pair supplies the same transcript as the original panel.
        pairs = [(K-s)*(N-cap+s) for s in range(cap+1)]
        assert F(min(pairs), K*N) == F(K-cap, K)
    print("64 levels, cap 15 floor", F(1, 16))

    for cap in range(N, K+N+1):
        d = K+N-cap
        # Enumerate the two positions of the switch key and opposite witness.
        miss = sum(i+j > cap for i in range(1, K+1) for j in range(1, N+1))
        lower = []
        for u in range(d+1):
            # Charge each row on the base through its earliest possible
            # ordinal on the paired path, or all opposite omissions if hidden.
            v = d-u
            def charge(size, opposite, hidden, other):
                return sum(other if j > size-hidden else max(0, opposite-cap+j)
                           for j in range(1, size+1))
            total = charge(K, N, u, v) + charge(N, K, v, u)
            assert total == miss+u*v
            lower.append(total)
        assert miss == min(lower) == comb(d+1, 2)
        assert (F(miss, 2*K*N) <= F(1, 20)) == (cap >= 53)
    print("65 levels, caps 48 through 64 matched, caps 52 and 53",
          F(comb(13, 2), 2*K*N), F(comb(12, 2), 2*K*N))


# Uppercase denotes I, lowercase O. A/a, B/b, C/c are ascending central
# levels. L and h are improper I and O. A dot is an ordinary proper row.
def clean(s):
    return not any(x.lower() < y for x in s if x.isupper()
                   for y in s if y.islower())


def plans(rule, seen):
    if 'A' in seen:
        return [('OOO', F(1))]
    if ('b' if rule == 66 else 'c') in seen:
        return [('III', F(1))]
    if rule == 66:
        return [('IIO', F(3, 4)), ('III', F(1, 4))]
    if rule == 67:
        p = F(48 if 'B' in seen else 39, 61)
        return [('IIO', p), ('III', 1-p)]
    if not seen:
        return [('IOI', F(1, 2)), ('OIO', F(1, 2))]
    if seen == 'a':
        return [('IIO', F(2, 3)), ('III', F(1, 3))]
    p = {'C': F(1), 'B': F(1123, 4914), 'b': F(3791, 17010),
         'aB': F(163, 630), 'aC': F(7, 34), 'bC': F(9025, 44226),
         'BC': F(1, 4), 'ab': F(1, 4), 'aBC': F(1, 4), 'abC': F(1, 4)}[seen]
    return [('OOO', p), ('III', 1-p)]


@cache
def finish(rule, seen, ins, outs, word):
    if not word:
        return F(1)
    source = ins if word[0] == 'I' else outs
    total = F()
    for j, key in enumerate(source):
        if key in 'Lh' or not clean(seen+key):
            continue
        rest = source[:j]+source[j+1:]
        left, right = (rest, outs) if word[0] == 'I' else (ins, rest)
        todo = word[1:]
        if rule == 'sharp':
            if key == 'A' or (word == 'IOI' and key == 'C'):
                todo = 'O'*len(todo)
            if key == 'c' or (word == 'OIO' and key == 'a'):
                todo = 'I'*len(todo)
        total += finish(rule, seen+key, left, right, todo)
    return total/len(source)


def evaluate(rule, middle, lo, hi):
    # Condition on every subset of central keys left in the final 3+3.
    # Each named residual key has distinct positions within its stratum.
    total = F()
    for flags in product((False, True), repeat=len(middle)):
        seen = ''.join(c for c, flag in zip(middle, flags) if flag)
        if not clean(seen):
            continue
        hidden = ''.join(c for c in middle if c not in seen)+'L'*lo+'h'*hi
        ins = ''.join(c for c in hidden if c.isupper())
        outs = ''.join(c for c in hidden if c.islower())
        if len(ins) > 3 or len(outs) > 3:
            continue
        a = sum(c.isupper() for c in seen)
        b = len(seen)-a
        p = F(perm(13, a)*perm(3, len(ins)), perm(K, a+len(ins)))
        q = F(perm(45, b)*perm(3, len(outs)), perm(N, b+len(outs)))
        for word, weight in plans(rule, seen):
            total += p*q*weight*finish(rule, seen, ins.ljust(3, '.'), outs.ljust(3, '.'), word)
    return total


def all_profiles(rule, size, goal):
    count = perfect = 0
    values = {}
    for labels in product((0, 1, 2), repeat=size-64):
        middle = ''.join(('', c, c.upper())[j] for j, c in zip(labels, 'abc'))
        for lo, hi in product(range(4), repeat=2):
            below = N-labels.count(1)-hi+lo
            above = K-labels.count(2)-lo+hi
            if below > N or above > K:
                continue
            count += 1
            p = evaluate(rule, middle, lo, hi)
            if lo == hi == 0 and clean(middle):
                perfect += 1
                assert p == 1
            else:
                values[middle+'L'*lo+'h'*hi] = p
    peak = max(values.values())
    assert peak == goal
    print(size, "levels, policy", rule, "profiles", count, "perfect", perfect,
          "peak", peak, "tight", *sorted(t for t, p in values.items() if p == peak))


def lower_bounds():
    # Pad every decision to cap 61. v counts omitted O and u omitted I.
    assert F(4, 64) > F(1, 20) > F(3, 64)
    f = []
    for v in range(4):
        u = 3-v
        charged = [max(0, pos-13) for pos in range(1, K-u+1)]
        assert sum(charged)-v == comb(v, 2)
        f.append(u*comb(v, 2) + sum(comb(z, 2) for z in charged))
    combined = [f[v]+f[3-v] for v in range(4)]
    floor = (3+F(min(combined), 2*K*N))/63
    assert floor == TARGET
    print("67 levels, one-sided charges", f, "combined", combined, "floor", floor)
    overlap = max(u*(3-u) for u in range(4))
    # 68 levels. Directly clear K*N in the two one-row estimates.
    bound = F(3*(K+N)-overlap, K*N+K*K+N*N)
    assert bound == F(95, 1664) > F(1, 20) > F(2, N)
    print("68 levels, cap 61 floor", bound, "cap 62 risk at most", F(2, N))


def directions():
    # Work in units 2^-22 on the readout and the two cancellation axes.
    # The first variable coordinate is 3*j units of 2^-34.
    d, delta, ell = 2**22, 2**15, 2**16
    rows = []
    for idx in range(1, 65):
        a = 2*idx + (delta if idx <= K else 0)
        residual = d*d-a*a-(a//2)**2-2*delta**2-2*ell**2-1
        h = isqrt(residual)
        assert 0 <= residual-h*h < 2*d
        assert 1000*(d*d-h*h) < d*d
        axes = [0, 0]
        axes[int(idx > K)] = h*(-1)**idx
        rows.append((a, *axes))
        for j in range(1, 69):
            # Readout and first hidden dot cancel. Query norm is 3/2.
            assert (a-2*(a//2))*2048+3*j == 3*j
            assert (3*j)**2 <= 4096**2
    assert min(x[0] for x in rows[:K]) > max(x[0] for x in rows[K:])
    for centered in (False, True):
        weights = [4*int(i < K)-int(centered) for i in range(64)]
        readout, x, y = (sum(a*b for a, b in zip(col, weights)) for col in zip(*rows))
        assert readout*100 > 9*4*d
        assert (x*x+y*y)*2000**2 <= (24*4*d)**2
        for _, a, _ in rows[:K]:
            for _, _, b in rows[K:]:
                assert 25*((x-4*a)**2+(y+4*b)**2) > 49*(4*d)**2
    assert F(24, 2000)/F(9, 100)+F(24, 31)/F(7, 5) < F(4, 5)
    print("Classifier checks", 64*68, "keys and", 2*K*N, "exchange projections")


if __name__ == '__main__':
    assert __debug__
    early_bounds()
    all_profiles(66, 66, F(3, 64))
    all_profiles(67, 67, F(3, 61))
    all_profiles('sharp', 67, TARGET)
    lower_bounds()
    directions()
