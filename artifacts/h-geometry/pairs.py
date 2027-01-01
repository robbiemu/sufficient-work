"""Flat consecutive pairs. Selector probes and independent full checks are separate."""

from collections import Counter


def walsh(p, j):
    return (-1) ** ((p & j).bit_count() % 2)


def choose(d, read, pivot):
    anchor = [read(0, j) for j in range(d)]
    label = [0] * d
    if pivot:
        # Hidden signed Walsh: each collision forces one independent row.
        # Cap the work even when the input lacks this promise.
        for t in range(d.bit_length() - 1):
            first = [None] * d
            for j, x in enumerate(label):
                if first[x] is not None:
                    i = first[x]
                    break
                first[x] = j
            else:
                break
            for p in range(1, d):
                if read(p, i) * anchor[i] != read(p, j) * anchor[j]:
                    break
            for j in range(d):
                if read(p, j) != anchor[j]:
                    label[j] |= 1 << t
    # Without pivots this just alternates along the anchor row.
    parity = [1] * d
    ratios = []
    for j in range(0, d, 2):
        x = label[j] ^ label[j + 1]
        ratios.append(parity[x] * anchor[j] * anchor[j + 1])
        parity[x] *= -1
    return ratios


def check(name, d, entry, failures, pivot_cost, exact=None):
    k = d.bit_length() - 1
    assert d == 1 << k
    for pivot, expected in enumerate(failures):
        probes = 0

        def read(p, j):
            nonlocal probes
            probes += 1
            return entry(p, j)

        eps = choose(d, read, pivot)
        assert probes == (pivot_cost if pivot else d) <= d * (1 + 3 * k)
        # Independent row check stops at first violation. No feedback to choose.
        for p in range(d):
            score = sum(eps[i] * entry(p, 2*i) * entry(p, 2*i+1) for i in range(d//2))
            if 2 * (k+1) * score > d//2:
                result = (p, score)
                break
            assert score == 0
        else:
            result = None
        print(name, "pivots" if pivot else "anchor", probes, "probes,", result or "all zero")
        assert result == expected

    if exact is not None:
        # Every possible ratio vector, retaining just the distinct product rows.
        rows = {sum((entry(p, j) != entry(p, j+1)) << (j//2) for j in range(0, d, 2))
                for p in range(d)}
        peaks = Counter(max(d//2 - 2 * (r ^ x).bit_count() for r in rows)
                        for x in range(1 << (d//2)))
        optimum, winners = exact
        assert (min(peaks), peaks[optimum]) == exact
        print(name, "optimum", optimum, "minimizers", winners)


def fixtures():
    # golay_check.py fixes only the first ten columns. Vary only the completion.
    cols = [0, 1, 2, 3, 4, 5, 8, 9, 16, 17]
    cols += [j for j in range(32) if j not in cols]
    for name, right, failures, exact in [
        ("ascending", (7, 11, 13), (None, None), (0, 12870)),
        ("swap", (13, 11, 7), ((2, 4), None), (0, 6864)),
        ("cycle", (11, 13, 7), ((6, 4), (0, 4)), (2, 13728)),
    ]:
        cols[11:16:2] = right
        assert sorted(cols) == list(range(32))
        check(name, 32, lambda p, j: walsh(p, cols[j]), failures, 254, exact)

    def switched(p, j):
        a, y = divmod(p, 128)
        b, v = divmod(j, 128)
        if b:
            y = {64: 127, 127: 64}.get(y, y)
        return walsh(a, b) * walsh(y, v)

    check("switch", 256, switched, (None, None), 2814)


def linear(v, n):
    # Use 2-bit blocks, with a 3-bit block first in odd dimension.
    if not n:
        return 0
    bits = 2 if n % 2 == 0 else 3
    x = v % (1 << bits)
    y = ((x << 1) % (1 << bits)) ^ (3 * (x >> (bits-1)))
    return y | (linear(v >> bits, n-bits) << bits)


def character_or_tensor(n, read):
    # Public first half. At (0,y), product on pair v is W(f(y),v)
    # with f(y)=y XOR L^T pi(y). At (1,y) the product changes sign.
    N = 1 << n
    seen = [False] * N
    for y in range(N):
        f = y
        for j in range(n):
            if read(y, 2*(1 << j)+1) < 0:
                f ^= 1 << j
        seen[f] = True
    if False in seen:
        z = seen.index(False)
        return z, [walsh(z, v) for v in range(N)]
    # Full Walsh spectrum. Tensor [1,1,1,-1] and an optional final [1,1].
    mask = sum(1 << i for i in range(0, n-1, 2))
    return None, [walsh(v & mask, v >> 1) for v in range(N)]


def cross(n, switch=False):
    N = 1 << n
    image = [linear(v, n) for v in range(N)]
    assert len(set(image)) == len({v ^ x for v, x in enumerate(image)}) == N
    pi = list(range(N))
    if switch:
        pi[64], pi[127] = pi[127], pi[64]

    probes = 0

    def read(p, j):
        nonlocal probes
        probes += 1
        a, y = divmod(p, N)
        v, b = divmod(j, 2)
        return walsh(a, b) * walsh(pi[y], image[v]) if b else walsh(y, v)

    missing, eps = character_or_tensor(n, read)
    assert probes == n*N and (missing is not None) == switch
    # Independently compute the complete score diagnostic after selection.
    scores = [sum(eps[v] * walsh(y, v) * walsh(pi[y], image[v]) for v in range(N))
              for y in range(N)]
    cap = 2 * (N // (4 * (n+2)))  # largest even score allowed
    peak = max(map(abs, scores))
    assert peak**2 == (0 if switch else N << (n % 2))
    full = scores + [-x for x in scores]
    bad = next(((p, x) for p, x in enumerate(full) if x > cap), None)
    assert bool(bad) == (not switch and n <= 9)
    print("cross", 2*N, probes, "probes, missing", missing,
          "even cap", cap, "peak", peak, "first violation", bad)
    if switch:
        assert missing == 32
        return
    # Surjective f: Parseval forces peak² >= N for *every* choice.
    assert (cap**2 < N) == (n <= 9)
    # Independently take ratios +1, orientations eps on the first labels.
    # Linearity makes both half-sums Walsh spectra in permuted order.
    hs = max(abs(sum(eps[v] * (walsh(p, v) + walsh(p, N+image[v]))
                     for v in range(N))) for p in range(2*N))
    assert hs**2 <= 8*N
    print("HS peak", hs)


if __name__ == "__main__":
    fixtures()
    for n in range(2, 11):
        cross(n)
    cross(7, switch=True)
