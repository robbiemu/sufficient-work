"""Run python3 -B artifacts/hs-pair/finish.py (Python 3.10+).

The selector only calls get. Read counts include the anchor and stop after
k ordinary choices, the first region and the full word. Dense checks run
separately. Proxy widths can fail the sufficient cosh test. No rounded
packets are materialized.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, islice
from math import ceil, comb, cosh, exp, isqrt, log, sqrt
from random import Random


def W(i, j):
    return (-1)**(i & j).bit_count()


def phase(i):
    return (-1)**sum(((i >> k) & 3) == 3 for k in range(0, i.bit_length(), 2))


def moments(n=256):
    # p counts positive terms in phase(v)*S_h(v). Put z = exp(2x)-1 >= 0.
    # After multiplying by 2 exp(hx), cosh and signed sinh have polynomials
    # (1+z)^p +/- (1+z)^(h-p). Compare coefficients with 2(1+z/2)^h and 0.
    positives = [0]*n
    for h in range(n+1):
        hist = Counter(positives)
        for k in range(h+1):
            left = sum(count*comb(p, k) for p, count in hist.items())
            right = sum(count*comb(h-p, k) for p, count in hist.items())
            assert left >= right
            assert (left+right)*2**k <= 2*n*comb(h, k)
        for v in range(n):
            positives[v] += phase(v)*phase(h)*W(v, h) > 0
    print("exact cosh and signed sinh, all x >= 0, prefix lengths 0 through", n)


def bits(n):
    return n.bit_length()-1


def select(B, t, k, F, h, get, anchor):
    """Yield the paid anchor, the old k choices, then the continuation.

    F counts first-region blocks. In a later region [R,2R), the suffix
    below bit R is Y | a | b' | e from high to low. Only Y,a are read.
    """
    P = 1 << ((k-1)//t).bit_length()
    g = t << h
    assert P <= F <= B//2 and g << h <= F
    get = cache(get)
    for a in range(B):
        for y in range(t):
            get(a, y, 0)
    yield 0, anchor

    def buckets(columns, count, stride=1):
        out = [[] for _ in range(count)]
        for j in columns:
            index = 0
            for i in range(bits(count)):
                mask = stride << i
                ratio = get(mask, 0, j)*get(0, 0, j)*get(mask, 0, 0)*get(0, 0, 0)
                if (ratio < 0) != (mask == B//2):
                    index |= 1 << i
            out[index].append(j)
        return out

    # The first screen stops at P, recording the rejects by highest set bit.
    live = range(1, B*t)
    rejected = {}
    R = B//2
    while R >= P:
        live, rejected[R] = buckets(live, 2, R)
        R //= 2

    def initial(columns, start, size):
        for r, block in enumerate(buckets(columns, size), start):
            assert len(block) == t
            for i, j in enumerate(block):
                if r == k//t and i < k % t:
                    yield j, 1  # keep the old partial word without a copy read
                else:
                    yield j, phase(r//t)*get(0, r % t, j)

    yield from initial(live, 0, P)
    R = P
    while R < F:
        yield from initial(rejected[R], R, R)
        R *= 2
    while R < B:
        stride = R//g
        for code, group in enumerate(buckets(rejected[R], g, stride)):
            y, a = divmod(code, 1 << h)
            v = a*(stride >> h)
            for j in group:
                yield j, get(v, y, j)*get(v, y, 0)*get(0, y, 0)
        R *= 2


def replay(B, t, k, F, h, raw, anchor=-1):
    transcript = {}

    def get(a, y, j):
        assert (a, y, j) not in transcript
        transcript[a, y, j] = raw(a, y, j)
        return transcript[a, y, j]

    d = B*t
    stream = select(B, t, k, F, h, get, anchor)
    word = list(islice(stream, k+1))
    q = ((k-1)//t).bit_length()
    N = k//t
    copies = t*(N-(N+t-1)//t)
    first = d + 3*d-2 + (q-2)*(t << q) + copies
    assert len(transcript) == first and word[0] == (0, anchor)
    selected = dict(word)
    off = sum(j not in selected for _, _, j in transcript)
    assert off == first-d-(1+bits(B))*k-copies

    word.extend(islice(stream, F*t-k))
    # Complete the labels below F. Nonzero inner rows need copies except
    # on the retained partial sites. The row-zero copies are already cached.
    skipped = k % t if N % t else 0
    early = first + sum(i*(t << i) for i in range(q, bits(F))) + F*(t-1)-copies-skipped
    assert len(transcript) == early
    word.extend(stream)
    # Each later ordinary site pays log2(g) bits. Only group (0,0) uses
    # the cached baseline for its copy. This group includes the paid anchor.
    g = t << h
    total = early + ((B-F)*t-1)*bits(g) + (B-F)*t*(g-1)//g
    assert len(transcript) == total
    assert sorted(j for j, s in word if abs(s) == 1) == list(range(d))
    return word, list(transcript.items()), (first, early, total)


def dense(B, t, raw):
    # Columns as sign vectors. Check pairwise orthogonality by Hamming distance.
    cols = [[raw(a, y, j) for a in range(B) for y in range(t)] for j in range(B*t)]
    assert all(abs(x) == 1 for col in cols for x in col)
    packed = [sum(1 << i for i, x in enumerate(col) if x < 0) for col in cols]
    assert all((x ^ y).bit_count() == B*t//2 for x, y in combinations(packed, 2))
    return cols


def proxy(B, t, k, F, h, seed):
    d = B*t
    rng = Random(seed)
    layout = rng.sample(range(d), d)
    sigma = rng.choices((-1, 1), k=d)
    private = [rng.sample(range(t), t) for _ in range(B)]
    signs = rng.choices((-1, 1), k=d)

    def raw(a, y, j):
        b, u = divmod(layout[j], t)
        i = private[b][y]
        switch = -1 if t == 16 and b % 2 and i % 4 == u//4 == 0 else 1
        return sigma[a*t+y]*W(a, b)*switch*W(i, u)*signs[j]

    word, _, counts = replay(B, t, k, F, h, raw, (-1)**seed)
    cols = dense(B, t, raw)
    # Rebuild the ideal groups directly from the hidden permutation.
    g = t << h
    groups = defaultdict(list)
    for j, slot in enumerate(layout):
        r = slot//t ^ layout[0]//t ^ (B//2)
        if r < F:
            groups[0, r].append((j, phase(r//t)*cols[j][r % t]))
        else:
            R = 1 << bits(r)
            code, low = divmod(r-R, R//g)
            y, a = divmod(code, 1 << h)
            b = low//(R//g >> h)
            groups[R, code].append((j, W(a, b)*cols[j][y]))

    c = sqrt(2*log(4*d)/d)
    subtotal = [word[0][1]*x for x in cols[0]]
    worst = exp(-c*c/2)*cosh(c)
    n = 1
    for R, code in sorted(groups):
        ideal = [0]*d
        for j, s in groups[R, code]:
            ideal = [u+s*x for u, x in zip(ideal, cols[j])]
            if j == 0:
                continue
            assert word[n] == (j, 1 if not R and code == k//t and n <= k else s)
            subtotal = [u+word[n][1]*x for u, x in zip(subtotal, cols[j])]
            n += 1
            peak = max(map(abs, subtotal))
            score = exp(-n*c*c/2)*sum(cosh(c*x) for x in subtotal)/d
            worst = max(worst, score)
            if R:
                assert peak <= isqrt(2*F*t)+(3*R-F)*t//g+2*t+2
            else:
                assert score <= exp(c*(3*t+1)+c*c*t*t/2) + 1e-10
        if R:
            y, a = divmod(code, 1 << h)
            for row, value in enumerate(ideal):
                aligned = row % t == y and row//t % (R//g) == a*(R//g >> h)
                assert abs(value) == (R*t//g if aligned else 0)
        else:
            assert all(abs(x) == t*(row % t == code % t) for row, x in enumerate(ideal))
    assert n == d and peak <= isqrt(2*F*t)+(B-F)*t//g+2*t+2
    print("proxy", (B, t, k, F, h), "reads", counts, "peak", peak,
          "max normalized cosh", round(worst, 5))


def outside():
    pi = list(range(64))
    runs, peaks = [], []
    for swaps in ((), ((1, 33), (5, 37), (3, 41), (14, 54), (15, 47),
                       (20, 52), (21, 53))):
        for i, j in swaps:
            pi[i], pi[j] = j, i

        def raw(a, y, j):
            b, u = divmod(j, 4)
            return W(a, pi[b] if y == 1 else b)*W(y, u)

        runs.append(replay(64, 4, 53, 16, 1, raw))
        word, _, counts = runs[-1]
        cols = dense(64, 4, raw)
        totals = [sum(s*cols[j][i] for j, s in word) for i in range(256)]
        peaks.append(max(map(abs, totals)))
    assert runs[0] == runs[1]  # ordered reads with answers, commitments and counts
    assert counts == (1186, 1197, 1938) and word[53] == (180, 1)
    assert totals[4*32+1] == 60
    # The four-entry ratio at j=4, a=32 must be independent of y in the promise.
    ratios = [raw(32, y, 4)*raw(0, y, 4)*raw(32, y, 0)*raw(0, y, 0) for y in (0, 1)]
    assert ratios == [1, -1]
    target = sqrt(512*log(1024))
    assert peaks == [36, 60] and peaks[0] < target < peaks[1]
    print("same transcript and word, reads", counts, "peaks", peaks, "target", round(target, 5))


def parameters():
    # Bound log(2) by the series for 2 atanh(1/3) and a geometric tail.
    lo = sum(Fraction(2, k*3**k) for k in range(1, 14, 2))
    hi = lo + Fraction(9, 4*15*3**15)
    for e in (2048, 4096, 8192, 16384, 32768):
        d = 1 << e
        L = ceil((2*e+7)*lo)
        assert L == ceil((2*e+7)*hi)
        k = d//(8*L**5)
        lower, upper = 2*(e+2)*lo, 2*(e+2)*hi  # lambda squared
        scale = 1 << bits(lower//1024)  # 1/p0
        g = 1 << ((bits(ceil(256*d/lower)-1)+2)//2)
        assert 2 <= scale and 1024*scale <= lower <= upper < 2048*scale
        assert 256*d <= g*g*lower <= g*g*upper < 1024*d
        assert g*g*scale <= d and (k+1)*upper*L**4 <= d
        for t in (1, 2, 1 << bits(isqrt(k))):
            assert t <= g and t*t <= k <= d//scale
            # ct <= 1/64 puts the early exponent below 1/8, the late one below 0.
            assert 64**2*t*t*upper <= d
        # In construct.md (8), (1.4(1+L^-8)-w)/(1.55-w) is largest at w=0.
        # Drop the factor 1-L^-6 and overcharge rounding by 1/d.
        assert Fraction(28, 31)*(1+Fraction(1, L**8)) + Fraction(1, d) < 1
    print("15 balanced parameter checks, no tables")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    moments()
    proxy(32, 1, 3, 8, 1, 5)
    proxy(64, 4, 53, 16, 1, 6)
    proxy(128, 2, 33, 32, 2, 17)
    proxy(128, 8, 67, 32, 1, 1)
    proxy(64, 16, 256, 16, 0, 72)
    outside()
    parameters()
