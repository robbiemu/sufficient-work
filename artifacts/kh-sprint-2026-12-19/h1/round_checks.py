"""Small exact H1 composition checks. Python standard library only.

The n=1024 example is deliberately denser in pools than the large-n
adversary guarantees. Its two query batches are concrete examples.
The asymptotic lower bound is proved in rounds.md, not by this replay.
"""

from random import Random
from itertools import combinations
from collections import Counter

rng = Random(20261219)
h, R, C, n = 4, 64, 16, 1024
universe = range(n)
V = range(h)
A = range(R)


def dot(a, b):
    return (a & b).bit_count() & 1


def mul(x, y):  # F_4 with X²+X+1=0
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x & 4:
            x ^= 7
    return z


def slope(w, u):
    return u | (mul(w, u) << 2)


def offset(w, z):
    return (w << 4) | (z << 2)


def pi(w, a):
    return dot(a, slope(w, 1)) + 2 * dot(a, slope(w, 2))


axis = {w << 4 for w in V}
ann = [set(a for a in A if not pi(w, a)) for w in V]
for s, t in combinations(V, 2):
    assert ann[s] & ann[t] == axis
assert len({offset(w, z) ^ slope(w, u) for w in V for z in V for u in V}) == R

# The first-batch addresses are fixed using public physical c and pool
# positions. Each selected column is touched in a distinct non-axis a
# group within its c. These are specified before the permutations.
first = [(0, j) for j in universe]
free = [list(range(n // 2)), list(range(n // 2, n))]
for side in free:
    rng.shuffle(side)
pools, ordinary = {}, {}
neighbors = {}
for c in range(C):
    nonaxis = sorted(set(A) - axis)
    rng.shuffle(nonaxis)
    for w in V:
        for z in V:
            p = offset(w, z)
            if z < 2:
                J = tuple(side.pop() for side in free for _ in range(2))
                pools[c, w, z] = J
                for j in J:
                    a = nonaxis.pop()
                    neighbors[c, j] = a
                    first.append((a * C + rng.randrange(C), j))
            else:
                for u in V:
                    ordinary[free[u // 2].pop()] = (c, p ^ slope(w, u))
assert not any(free)
perm = []
for c in range(C):
    sigma = {a: a for a in axis}
    for w in V:
        avail = sorted(ann[w] - axis)
        rng.shuffle(avail)
        for z in (0, 1):
            for j in pools[c, w, z]:
                a = neighbors[c, j]
                assert a not in sigma
                sigma[a] = avail.pop()
    unused = sorted(set(A) - set(sigma.values()))
    rng.shuffle(unused)
    for a in A:
        if a not in sigma:
            sigma[a] = unused.pop()
    assert set(sigma.values()) == set(A) and sigma[0] == 0
    perm.append(sigma)

hidden = {j: (c, w, z) for (c, w, z), J in pools.items() for j in J}


def first_bit(i, j):
    a, b = divmod(i, C)
    if j in ordinary:
        c, e = ordinary[j]
    else:
        c, w, z = hidden[j]
        assert pi(w, perm[c][a]) == 0
        e = offset(w, z)
    return dot(c, b) ^ dot(e, perm[c][a])


first_reply = [first_bit(i, j) for i, j in first]
second_row = 1 + (sum((s + 1) * v for s, v in enumerate(first_reply)) % (n - 1))
second = [(second_row, j) for j in universe]


# The last addresses are now fixed. A pool can use two independent
# switches if the target projects outside the span of the second row.
def available(a, c, w):
    y = pi(w, perm[c][a])
    other = pi(w, perm[c][second_row // C])
    return [u for u in V if dot(u, y) and not dot(u, other)]


counts = [sum(2 * bool(available(a, c, w)) for c, w, z in pools) for a in A]
assert sum(counts) >= len(pools) * R
target_a = max(A, key=counts.__getitem__)
target = target_a * C + 3


def make_children(chosen):
    groups = {}
    for key, J in pools.items():
        c, w, z = key
        ok = available(chosen, c, w)
        u = ok[0] if ok else 0
        reps = [v for v in V if v < (v ^ u)] if u else [0, 1]
        labels = reps + [v ^ u for v in reps] if u else list(V)
        assert sorted(labels) == list(V)
        groups[key] = (u, labels)
    return groups


def materialize(groups, flips):
    out = []
    for a in A:
        # On b=0 build the inner values directly, then modulate by b.
        base = 0
        for j, (c, e) in ordinary.items():
            base |= dot(e, perm[c][a]) << j
        for key, J in pools.items():
            c, w, z = key
            u, labels = groups[key]
            y = pi(w, perm[c][a])
            for ell, j in enumerate(J):
                v = dot(offset(w, z), perm[c][a]) ^ dot(y, labels[ell])
                v ^= dot(y, u) & ((key, ell % 2) in flips)
                base |= v << j
        out.extend(base ^ mask for mask in modulation)
    return out


c_label = [ordinary[j][0] if j in ordinary else hidden[j][0] for j in universe]
modulation = [sum(dot(c, b) << j for j, c in enumerate(c_label)) for b in range(C)]


def check(rows):
    assert len(rows) == n and rows[0] == 0
    assert all((x ^ y).bit_count() == n // 2 for x, y in combinations(rows, 2))
    assert [rows[i] >> j & 1 for i, j in first] == first_reply


alt = materialize(make_children(second_row // C), set())
check(alt)
groups = make_children(target_a)
base = materialize(groups, set())
check(base)
second_reply = [base[i] >> j & 1 for i, j in second]
s = [0] * n
for (_, j), v in zip(first + second, first_reply + second_reply):
    s[j] ^= v


# Flip exactly one active column per trade to align with all residual terms.
def term(rows, j):
    return 1 - 2 * (s[j] ^ (rows[target] >> j & 1))


active = {pools[key][i]: (key, i) for key, (u, _) in groups.items() if u for i in (0, 1)}
assert len(active) == counts[target_a]
residual = sum(term(base, j) for j in range(n // 2) if j not in active)
flips = {label for j, label in active.items() if (term(base, j) < 0) != (residual < 0)}
forced = materialize(groups, flips)
for candidate in (forced, materialize(groups, {s for s in active.values() if rng.randrange(2)})):
    check(candidate)
    assert [candidate[i] >> j & 1 for i, j in second] == second_reply
peak = abs(sum(term(forced, j) for j in range(n // 2)))
assert peak == abs(residual) + len(active)
# ln(4096) = 12 ln(2) < 12.
assert peak * peak > 12 * n
print(
    "n, pools, first and second sizes, second row",
    n,
    len(pools),
    len(first),
    len(second),
    second_row,
)
print("target choices by switch count over a", sorted(Counter(counts).items()))
print(
    "target, independent switches, selected flips, residual, forced magnitude",
    target,
    len(active),
    len(flips),
    residual,
    peak,
)
print("four exact full Gram checks, first replies and both switch replays passed")

# Integer parameter checks at and past the theorem's threshold. The floor
# and exponent tests do not construct the extremely large matrices.
trials = 0
for r in range(2, 21):
    scale = 15 ** (r - 1)
    for extra in (0, 1, 2, 31, 400):
        for slack in (0, 1, scale - 1):
            k = (6 + extra) * scale + slack
            ell = k // scale - 6
            E = 0
            j = k
            e = ell
            for level in range(r - 1):
                j //= 5
                assert j >= 5 + e
                E += 11 + 2 * e
                e = 11 + 3 * e
            assert j >= 7 + e
            E += 8 + e
            assert E == 8 + 2 * e - ell and k >= 3 * E
            assert (ell + 7) * scale > k
            trials += 1
print("exact variable-round parameter tests", trials)
