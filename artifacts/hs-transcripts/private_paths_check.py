"""Run python3 -B artifacts/hs-transcripts/private_paths_check.py.

Exact finite checks of (1)–(3) in private-paths.md, with two moving labels.
Enumerate all swaps at D=2. At D=3 freeze half the lines to identity in
each layer. Check cycle routing and edge-product laws separately.
The asymptotic regime, public padding and amplification are outside scope.
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod
from random import Random


def chi(x, y):
    return (-1)**((x & y).bit_count() % 2)


def entry(pi, D, y, x):
    """Bit i*W+n of pi swaps the two labels on line n in layer i."""
    W = 1 << D
    u, a = divmod(x, 2)
    v, b = divmod(y, 2)
    for i in range(D):
        suffix = (W >> i) - 1
        line = (v & ~suffix) | (u & suffix)
        a ^= (pi >> (i*W + line)) & 1
    return chi(u, v) * chi(a, b)


def stages(pi, D, values):
    W = 1 << D
    repeats = 0
    for i in range(D + 1):
        if i < D:
            repeats |= sum(1 << (i*W+n) for n in range(W)
                           if values[2*n] == values[2*n+1])
            values = [values[k ^ ((pi >> (i*W + k//2)) & 1)] for k in range(2*W)]
        bit = W >> i
        values = [values[k & ~bit] + (-1 if k & bit else 1)*values[k | bit]
                  for k in range(2*W)]
    return values, repeats


def entropy(keys):
    """N times the bit entropy. Each fixed transcript imposes affine equations."""
    sizes = Counter(keys).values()
    n = sum(sizes)
    assert n.bit_count() == 1 and all(k.bit_count() == 1 for k in sizes)
    return sum(k * (n.bit_length() - k.bit_length()) for k in sizes)


def check_replies(samples, tree, W, i, s, prefix, groups, reveal, word, w):
    """Compare conditional reply counts at each reachable tree node."""
    matching = {}
    coarse, fine = Counter(), Counter()
    for pi, transcript, _, _ in samples:
        known = pi & (prefix | reveal)
        node = 1
        for ybit in transcript:
            y, x = tree[node]
            diff = word(y // 2) ^ w
            if not diff:
                key = node, known, pi & groups[word(x // 2)]
                assert matching.setdefault(key, ybit) == ybit
            else:
                ell = s - diff.bit_length()
                through = (i + ell + 1)*W
                key = node, pi & ((1 << through) - 1)
                coarse[key, ybit] += 1
                fine[key, pi & reveal, ybit] += 1
            node = 2*node + ybit
    for (key, extra, bit), count in fine.items():
        assert count * coarse[key, 1-bit] == fine[key, extra, 1-bit] * coarse[key, bit]


def check_window(samples, tree, D, i, s, ci, V, Q, exp_S):
    W, r = 1 << D, 1 << s
    prefix = (1 << (i*W)) - 1
    layer = ((1 << W) - 1) << (i*W)

    def word(n):
        return (n >> (D-i-s)) & (r-1)

    groups = [sum(1 << (i*W+n) for n in range(W) if word(n) == j) for j in range(r)]
    corr = info = 0
    for w in range(r):
        reveal = sum(1 << (a*W+n) for a in range(i+1, D) for n in range(W)
                     if (word(n) ^ w) >> max(0, i+s-a) == 0)
        check_replies(samples, tree, W, i, s, prefix, groups, reveal, word, w)
        F = [(pi & (prefix | reveal), t) for pi, t, _, _ in samples]
        hf = entropy(F)

        def conditional(mask):
            return entropy((f, row[0] & mask) for f, row in zip(F, samples)) - hf

        joint = conditional(layer)
        corr += sum(map(conditional, groups)) - joint
        info += V - joint

        # F, Z_w and all other groups determine every swap on unequal pairs.
        rows = [y for y in range(2*W) if word(y // 2) == w]
        seen = {}
        for f, (pi, _, z, repeats) in zip(F, samples):
            slice_z = tuple(z[y] for y in rows)
            for group in groups:
                key = f, slice_z, group, pi & (layer ^ group)
                swaps = pi & group & ~repeats
                assert seen.setdefault(key, swaps) == swaps

    # Multiply through by r, in addition to the common sample count N.
    phi = sum((r >> k) * ci[i+k] for k in range(s))
    assert corr <= phi and info <= phi + Q
    E = sum((repeats & layer).bit_count() for _, _, _, repeats in samples)
    gap = r*V - (r+1)*phi - Q - r*E
    assert gap <= 0 or 1 << gap <= exp_S**r


def run(D, depth, seed, tied=False):
    rng = Random(seed)
    W, T = 1 << D, 2 << D
    private = [i*W+n for i in range(D) for n in range(W) if D == 2 or (i+n)%2 == 0]
    samples, tree = [], {}
    for bits in product((0, 1), repeat=len(private)):
        pi = sum(bit << k for bit, k in zip(bits, private))
        node, transcript = 1, []
        for _ in range(depth):
            if node not in tree:
                tree[node] = rng.randrange(T), rng.randrange(T)
            bit = int(entry(pi, D, *tree[node]) == 1)
            transcript.append(bit)
            node = 2*node + bit
        f = [(max(x, 1) if tied else x+1)*chi(x, node) for x in range(T)]
        z, repeats = stages(pi, D, f)
        assert all(z[y] == sum(entry(pi, D, y, x)*f[x] for x in range(T))
                   for y in range(T))
        samples.append((pi, tuple(transcript), z, repeats))

    N = len(samples)
    if tied:
        assert any(repeats & 1 for _, _, _, repeats in samples)
    V, Q = N * (len(private) // D), N * depth
    H = [entropy((pi & ((1 << (i*W))-1), t) for pi, t, _, _ in samples)
         for i in range(D+1)]
    ci = [V + H[i] - H[i+1] for i in range(D)]
    assert sum(ci) == H[0] <= Q

    # Coordinate fiber sizes need not be powers of two. Use 2**(N*S) in (3).
    numerator = 1 << (T * (N * len(private) - H[0]))
    denominator = prod(k**k for y in range(T)
                       for k in Counter((t, z[y]) for _, t, z, _ in samples).values())
    exp_S = Fraction(numerator, denominator)
    for i in range(D):
        for s in range(1, D-i+1):
            check_window(samples, tree, D, i, s, ci, V, Q, exp_S)
    print(f"D={D} baselines={N} depth={depth} N*c_i={ci}")


def check_cycles(D, s, h):
    r, m = 1 << s, 1 << (s-1)
    tail = D - 3*s + 1
    A, B, windows, inputs = {}, {}, {}, set()
    edges = [(a, (a+x) % m) for x in range(2) for a in range(m)]
    for c in product(range(m), range(r), range(1 << tail)):
        p, middle, z = c
        for j, (a, f) in enumerate(edges):
            u = (((j*m + (a ^ p))*r + middle) << tail) + z
            v = (((p*r + middle)*m + f) << (tail+1)) + z
            inputs.add(u)
            w = v >> (D-s)
            assert windows.setdefault(c, w) == w
            path = [((v >> k) << k) | (u % (1 << k)) for k in range(D-1, 0, -1)]
            assert A.setdefault((c, a), path[:2*s-1]) == path[:2*s-1]
            assert B.setdefault((c, f), path[2*s-1:]) == path[2*s-1:]
    assert inputs == set(range(1 << D))
    assert len({path[s-1] for path in A.values()}) == len(A)  # layer s
    assert len({path[s-2] for path in B.values()}) == len(B)  # layer 3s-2
    assert Counter(windows.values()) == {w: len(windows)//r for w in range(r)}

    # Enumerate one cycle's vertex assignments, including noncommuting S4.
    perms = list(permutations(range(h)))
    size = len(perms)
    compose = [[perms.index(tuple(b[i] for i in a)) for a in perms] for b in perms]
    law = Counter(tuple(compose[v[m+f]][v[a]] for a, f in edges)
                  for v in product(range(size), repeat=r))
    assert len(law) == size**(r-1) and set(law.values()) == {size}
    for j in range(r):
        assert len({e[:j] + e[j+1:] for e in law}) == len(law)
    print(f"D={D} s={s} cycles={len(windows)} h={h} edge tuples per cycle={len(law)}")


if __name__ == "__main__":
    run(2, 0, 117)
    run(2, 5, 122)
    run(2, 17, 134, tied=True)
    run(3, 9, 53)
    check_cycles(5, 2, 4)
    check_cycles(9, 3, 2)
