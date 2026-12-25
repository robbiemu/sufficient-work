"""Exact finite-population pilot tests. Run with Python 3.10+ and assertions enabled."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def rectangle(full_pilot_order):
    """'I' = head insider, 'O' = outsider. Best full key first, including tie priority."""
    insiders_left = full_pilot_order.count("I")
    a = j = 0
    for token in full_pilot_order:
        if token == "O":
            j += 1
            a = max(a, j * insiders_left)
        elif token == "I":
            insiders_left -= 1
        else:
            raise ValueError("expected a binary pilot order")
    return a


def pilot_statistic(head_order, k, pilot_keys):
    """Call after probing. Head order and score keys already include fixed tie priority."""
    insiders = frozenset(head_order[:k])
    order = sorted(pilot_keys, key=pilot_keys.get, reverse=True)
    if len(set(pilot_keys.values())) != len(pilot_keys):
        raise ValueError("full keys must include deterministic tie priority")
    return rectangle("".join("I" if i in insiders else "O" for i in order))


def hyper_counts(n, h, s):
    """Counts of s-subsets containing exactly x of h marked elements."""
    return {x: comb(h, x) * comb(n - h, s - x)
            for x in range(max(0, s - (n - h)), min(h, s) + 1)}


def least_favorable(n, k, s, t, h):
    """Counts for the largest possible CDF at h misses."""
    assert 0 < k < n and 0 <= h <= min(k, n-k)
    assert 0 <= s <= k and 0 <= t <= n-k
    out = Counter()
    for x, count_x in hyper_counts(k, h, s).items():
        for y, count_y in hyper_counts(n-k, h, t).items():
            out[x*y] += count_x * count_y
    assert sum(out.values()) == comb(k, s) * comb(n-k, t)
    return out


def tail(counts, a):
    return Q(sum(v for j, v in counts.items() if j <= a), sum(counts.values()))


def threshold(counts, alpha=Q(1, 20)):
    """Largest integer a with worst-case lower tail at most alpha."""
    running = 0
    total = sum(counts.values())
    for area, weight in sorted(counts.items()):
        running += weight
        if running > alpha * total:
            return area - 1
    raise ValueError("alpha must be less than one")


def worst_order(n, k, h):
    return "I"*(k-h) + "O"*h + "I"*h + "O"*(n-k-h)


def count_subsequence(word, target):
    """Direct subsequence DP, independent of the hypergeometric computation."""
    f = [1] + [0]*len(target)
    for token in word:
        for j in range(len(target), 0, -1):
            if target[j-1] == token:
                f[j] += f[j-1]
    return f[-1]


def full_order_dp(word, s, t):
    """Exact distribution of A over all pilot subsets for any rank word."""
    states = {(0, 0, 0): 1}
    for token in word:
        after = defaultdict(int, states)
        for (i, j, a), value in states.items():
            if token == "I" and i < s:
                after[i+1, j, a] += value
            elif token == "O" and j < t:
                after[i, j+1, max(a, (j+1)*(s-i))] += value
        states = after
    return Counter({a: v for (i, j, a), v in states.items() if i == s and j == t})


def audit_64():
    n, k, s, t = 64, 16, 10, 22
    w = comb(k, s) * comb(n-k, t)
    assert w == 219304343511437184
    last = Q(1)
    for h in range(k+1):
        freq = least_favorable(n, k, s, t, h)
        word = worst_order(n, k, h)
        assert full_order_dp(word, s, t) == freq
        passing = count_subsequence(word, "I"*s + "O"*t)
        passing += count_subsequence(word, "I"*(s-1) + "OI" + "O"*(t-1))
        assert passing == freq[0] + freq[1]
        p = tail(freq, 1)
        assert p <= last
        last = p
        if h >= 5:
            assert p <= Q(1189, 25662)
            print(f"h={h:2d} pass={passing:17d}/{w}  p={float(p):.9f}")
        if h == 5:
            assert p == Q(1189, 25662) and threshold(freq) == 1
            assert tail(freq, 2) > Q(1, 20)
            print(f"at h=5  p(A<=1)={p}  p(A<=2)={tail(freq, 2)}")
    for h in range(k+1):
        assert pilot_statistic(tuple(range(n)), k,
                               {i: (0, -i) for i in range(n)}) == 0
        keys = {i: (1 if (i < k-h or k <= i < k+h) else 0, -i) for i in range(n)}
        assert pilot_statistic(tuple(range(n)), k, keys) == h*h


def brute_small(n=8, k=3, s=2, t=3):
    """Enumerate every binary full order and all independent pilot subset choices."""
    maxima = {}
    orders = samples = 0
    for insider_positions in combinations(range(n), k):
        outsider_positions = tuple(i for i in range(n) if i not in insider_positions)
        word = "".join("I" if i in insider_positions else "O" for i in range(n))
        h = word[:k].count("O")
        freq = Counter()
        orders += 1
        for a, b in product(combinations(insider_positions, s),
                            combinations(outsider_positions, t)):
            sub = "".join(word[i] for i in sorted(a + b))
            area = rectangle(sub)
            direct = sum(j < i for i in a for j in b)
            assert (area <= 1) == (direct <= 1)
            x, y = sum(i >= k for i in a), sum(j < k for j in b)
            assert area >= x*y
            freq[area] += 1
            samples += 1
        assert freq == full_order_dp(word, s, t)
        bound = least_favorable(n, k, s, t, h)
        for r in range(s*t+1):
            assert tail(freq, r) <= tail(bound, r)
            maxima[h, r] = max(maxima.get((h, r), Q(0)), tail(freq, r))
    for (h, r), p in maxima.items():
        assert p == tail(least_favorable(n, k, s, t, h), r)
    print(f"brute n={n} k={k} s={s} t={t} orders={orders} pilot draws={samples}")


def scale():
    print("n k s t h0 a* p(A<=a*) p(A<=a*+1)")
    for n, k, s, t in ((32, 8, 5, 11), (64, 16, 10, 22), (128, 32, 17, 47),
                        (256, 64, 34, 94), (512, 128, 66, 190)):
        h = k//4 + 1
        freq = least_favorable(n, k, s, t, h)
        a = threshold(freq)
        assert tail(freq, a) <= Q(1, 20) < tail(freq, a+1)
        print(n, k, s, t, h, a, f"{float(tail(freq, a)):.9f}",
              f"{float(tail(freq, a+1)):.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions enabled")
    audit_64()
    brute_small()
    brute_small(10, 4, 2, 4)
    scale()
