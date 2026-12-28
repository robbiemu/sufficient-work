"""Independent check of the extended mask comparison. All units are exact."""

from collections import Counter
from itertools import chain, combinations, permutations, product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

G = 76
ROWS = 52 * G
HERE = Path(__file__).resolve().parent
EXTENT = 128*508 + 63*2048
STRIDE = 195 << 80
TAIL = (2*52*1016*7//4) << 71


def split(n):
    # Split F at the minimum, and the auxiliary G (no witness needed) at
    # the maximum. The next two positions never score across either cut.
    f, aux = [1], [1]
    for m in range(n):
        f.append(sum(comb(m, k) * f[k] * aux[m-k] for k in range(m+1)))
        aux.append(sum(comb(m, k) * aux[k] * aux[m-k] * (1 + (k >= 2))
                       for k in range(m+1)))
    return f[-1]


def tests(prices):
    for j in range(3, len(prices)):
        lo, hi = sorted(prices[j-2:j])
        eligible = [i for i in range(j-2) if prices[i] < lo]
        if eligible and hi < prices[j]:
            yield j, eligible[-1]


def words(n, large):
    a = [0]
    for k in range(1, n):
        a.append(2*a[-1] + 1 if k in large else a[-1] + n+1-k)
    return a


def curve(prices, gains):
    # All optimum masks at every attainable cost, with no tie-breaking.
    masks = [s for k in range(len(prices)+1)
             for s in combinations(range(len(prices)), k)]
    cost = {s: sum(prices[i] for i in s) for s in masks}
    best, winners, result = -1, [], {}
    for s in sorted(masks, key=cost.get):
        gain = sum(gains[i] for i in s)
        if gain > best:
            best, winners = gain, []
        if gain == best:
            winners.append(s)
        result[cost[s]] = tuple(winners)
    return cost, result


def small():
    n = 6
    ranks = range(n)
    total = ties = 0
    comparisons = Counter()
    for offsets in (list(ranks), [1 << i for i in ranks],
                    [64 - (1 << (n-i-1)) for i in ranks]):
        prices = [1000 + v for v in offsets]
        signatures = set()
        for order in permutations(ranks):
            questions = dict(tests([prices[i] for i in order]))
            for wins in product((False, True), repeat=len(questions)):
                large = {j for j, yes in zip(questions, wins, strict=True) if yes}
                a = words(n, large)
                cost, answers = curve(prices, [1000 + a[order.index(i)] for i in ranks])
                ties += any(len(opts) > 1 for opts in answers.values())
                transcript = []
                for k in range(n+1):
                    prefix = tuple(range(k))
                    best = tuple(sorted(order[n-k:]))
                    cap = sum(prices[n-k:])
                    assert answers[cost[prefix]] == (prefix,)
                    assert answers[cap] == (best,)
                    transcript.append(best)
                for j, i in questions.items():
                    suffix = order[j+1:]
                    x = tuple(sorted(suffix + (order[i], order[j])))
                    y = tuple(sorted(suffix + order[j-2:j]))
                    comparisons[(cost[x] > cost[y]) - (cost[x] < cost[y])] += 1
                    result = answers[max(cost[x], cost[y])]
                    assert result == (x if j in large else y,)
                    transcript.append(result[0])
                signatures.add(tuple(transcript))
                total += 1
        assert len(signatures) == split(n)
    assert ties and len(comparisons) == 3
    print("Six-tile curves, curves with optimum ties elsewhere", total, ties)
    print("Forced decisions with X cheaper, equal, dearer", *(comparisons[k] for k in (-1, 0, 1)))


def boundaries():
    # One-based labels. At 14 the rightmost cheap partner wins, and a
    # missing-suffix competitor and an even cheaper partner are affordable.
    def opt(p, a, budget, floor=100):
        x = [floor + v for v in p]
        _, answers = curve(x, [100 + v for v in a])
        return {tuple(i+1 for i in s) for s in answers[budget]}

    p = [1, 2, 6, 3, 4, 5, 7]
    a = [0, 1, 2, 3, 4, 8, 9]
    assert (5, 1) in set(tests(p))
    assert opt(p, a, 314) == {(2, 6, 7)}
    assert opt(p, [0, 1, 2, 3, 4, 6, 7], 314) == {(2, 6, 7), (4, 5, 7)}
    assert opt(p, [0, 1, 2, 3, 4, 5, 6], 314) == {(4, 5, 7)}
    # Relax the strict last-price test. Pair 24 becomes affordable.
    assert opt([1, 2, 3, 3], [0, 4, 7, 9], 205) == {(2, 4)}
    # Remove separation by price count. Three switches fit a two-set budget.
    assert opt([1, 2, 3, 100], [0, 4, 7, 9], 101, 0) == {(1, 2, 3)}
    # Without separation by gain, count two can lose at its cheapest ceiling.
    _, answer = curve([10, 11, 12], [1, 2, 4])
    assert answer[21] == ((2,),)
    print("Skipped partner, equality, tied-price and count boundaries passed")


def alphabet():
    # Restrict all high private inputs to multiples of 1/4096 from -256
    # through 256. The first high field alone suffices for the first task.
    width = 1 << 77
    for nh in [1, 32, 4096] + [4032]*4 + [8128]*12:
        for w in (90, 90, 76, 91):
            step = nh * w << 69
            assert step <= width
            width += 512 * step
    high_step = 90 << 69
    assert G * ((1 << (G-1))-1) < (1 << 77) + 512 * high_step
    extreme = words(G, range(3, G))
    for value in extreme:
        q, r = divmod(value, high_step)
        assert 0 <= q <= 512 and r < 1 << 77
    # Conservative magnitude bound from the construction's two intercepts.
    floor = ((85766148 - 640000) << 83) - EXTENT*STRIDE - 3072*TAIL - (width-1)
    assert floor > 37*(width-1)
    print("Private sites, maximum all-win word", width, extreme[-1])
    return width


def base_sites():
    # Lower proof's four-square seed and stage displacements, in 2^-40 units.
    count = 1 << 72
    for c in range(4, 13):
        n = 32 if c == 4 else 512
        peak = 255 << (19 if c <= 6 else 26 if c <= 11 else 28)
        gap = 1 << (26 if c < 12 else 28)
        initial = 7*255 << (18 if c <= 6 else 20 if c <= 11 else 27)
        endpoint = n * 15 * peak // 16
        jump = 2*gap * (ROWS * 15 * (initial + endpoint) // 16
                        + n * 129**2 * peak // 128**2)
        assert jump <= count
        count += ROWS * endpoint**2
    unit = 15 << 32
    jump = 2*ROWS * sum(((7 << 36) + n*unit)*d*unit
                        for n, d in [(480, 128), (497, 125), (512, 1)])
    assert jump <= count
    return count + ROWS * unit**2 * (480**2 + 497**2 + 4**2)


def second(width):
    seed = base_sites()
    # Enumerate orbit starts on two edges of the (q,b) rectangle. One
    # progression step moves targets by (u,v,v,v,v) in units of 2^-10.
    u, v = 60*63, -30*32
    norm = u*u + 4*v*v
    bias = 36*13*127
    largest = u*(120*508 + 896) + v*(-60*2048 - 8*bias - 4*896) + norm
    assert (largest * ROWS << 60) <= seed
    sites = [0] * (2*EXTENT + 1)
    pairs = 0
    for q in range(-508, 509):
        start = -2048 if q-63 < -508 else 2048-127
        for b in range(start, 2049):
            t = min((508-q)//63, (b+2048)//128)
            pairs += t+1
            # Minimum directional derivative over private errors ±448.
            slope = u*(120*q - 896) + v*(60*b - 8*bias + 4*896)
            assert slope > 0
            extra = t*(slope + t*norm)
            pos = EXTENT + 128*q + 63*b
            assert sites[pos] == 0
            sites[pos] = seed + (extra * ROWS << 60)
    assert pairs == 1017*4097 and sites[0] == sites[-1] == seed
    shifts = chain(((-i*TAIL, seed) for i in range(3072, 0, -1)),
                   ((i*STRIDE, mass) for i, mass in enumerate(sites) if mass),
                   ((2*EXTENT*STRIDE + i*TAIL, seed) for i in range(1, 3073)))
    masses = Counter()
    previous = None
    for shift, mass in shifts:
        gap = width if previous is None else shift-previous
        assert 0 < gap <= width
        masses[gap] += mass
        previous = shift
    # Select an unordered distinct set touching the new strip, then label it.
    total = factorial(G)*sum(m*(comb(width, G)-comb(width-h, G))
                             for h, m in masses.items())
    count = len(sites) - sites.count(0) + 6144
    print("Prefix pairs, shifts including tails, seed", pairs, count, seed)
    return total, count


if __name__ == "__main__":
    assert __debug__
    small()
    boundaries()
    weight = split(G)
    price, shifts = second(alphabet())
    # Compare the complete integers only after the independent calculations.
    reported = (HERE.parent / "interfaces/windows.txt").read_text().splitlines()
    assert weight == int(reported[-2].split()[-1])
    source, size = run_path(str(HERE.parent / "price/counts.py"))["expanded_counts"]()
    assert (price, shifts) == (source[1], size)
    print("Weighted permutations", weight)
    print("Distinct-price bits and order-only bits", (price-1).bit_length(),
          (price*factorial(G)-1).bit_length())
    lower = price * weight
    assert 1 << 8357 < lower <= 1 << 8358
    print("Millionths of 2^8357 rounded down, required bits",
          lower*10**6 >> 8357, (lower-1).bit_length())
