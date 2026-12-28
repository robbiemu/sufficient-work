"""Exact checks of the choice-only comparison, independent of thresholds/check.py."""
from itertools import accumulate, combinations
from math import comb, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "price"))
import replay
from packet import tensors

N, MREF = 76, 34
K = N - MREF
UNIT = 1 << 22
GAIN, LOSS = 32, 256  # units of 2^-88
W = [tensors.weight_rows(i) for i in range(N)]
DEC = [[(tensors.encode(w, 7), tensors.encode(w, 8)) for _, w in tile] for tile in W]


def dot(w, x):
    return sum(y * x.get(i, 0) for i, y in w.items())


def public(task):
    cols = tensors.activation_columns([0]*N, task, [0]*4)
    return [tensors.encode(col, 127) for col in cols]


def private_sites():
    # Reconstruct gain slopes at each private address from the public rows.
    slopes = []
    for sa, x in public(0):
        deltas = [sa * (s7*dot(w7, x) - s8*dot(w8, x))
                  for (s7, w7), (s8, w8) in DEC[0]]
        assert deltas[-1] == 0
        slopes.append([sum(2*r*d*w.get(584+j, 0) for d, (r, w) in zip(deltas, W[0]))
                       for j in range(4)])
    for i, lane in enumerate(tensors.LANES):
        slope = (sum(slopes[2*i][:2])-sum(slopes[2*i+1][:2]) if i < 2
                 else sum(slopes[i+2][:2]))
        assert slope * (1 << (22+lane.x_tick)) == GAIN << (7*i)
    # Levels j/4096 alone cover the full private interval including zero-code ties.
    levels = {j: j << 10 for j in range(-256, 257)}
    tensors.bf16_in(levels, -14, 4)
    levels[257] = 127 * UNIT // 8
    assert tensors.encode(levels, 127) == (UNIT//8, {257: 127})
    size = 1 << 77
    for row in slopes[13:]:
        for slope in row:
            step, rem = divmod(slope << 10, GAIN)
            assert rem == 0 and 0 < step <= size
            size += 512 * step
    assert size == 12353460320426604198960924983296 and size % 4 == 0
    assert size*GAIN < 1277318 << 88
    return size


def baseline_sites():
    # Only q=b=0 is needed. Check the root lattice and every interval jump.
    bank = public(1)
    special = W[0][-1][1]
    field = [special[540]+special[541]] + [special[i] for i in (544, 546, 548, 550)]
    span = 1
    for w in field:
        step, rem = divmod(2*w, 16)
        assert rem == 0 and 0 < step <= span
        span += 127*step
    assert min(sa for sa, _ in bank[:4]) > 2*510
    step = special[28] - special[29]
    assert 256*step <= 16*span and span + 256*510*step//16 >= 1 << 36
    sites = 1 << 72
    regular = 52*N
    rho = W[0][-2][1][28]
    levels = [0] + [a << e for e in range(1, 19) for a in range(128, 256)]
    for col in range(4, 13):
        peak = 255*(2 if col <= 6 else 256 if col <= 11 else 1024)
        assert 2*peak < bank[col][0]
        limit = levels.index(peak)
        gap = max(levels[j+1]-levels[j] for j in range(limit))
        length = 32 if col == 4 else 512
        p = (255 << (22+tensors.LANES[col-2].x_tick)) * (7*UNIT//2)
        shared = length*peak*rho
        jump = 2*gap*(regular*rho*(shared+p) + length*peak*special[28]**2)
        assert jump <= LOSS*sites and shared**2 % LOSS == 0
        sites += regular*shared**2//LOSS
    early = sites
    prev = [0, 0, 0]
    p = 7*UNIT**2//16
    for j, a in enumerate((128, 256, 384, 480), 1):
        b = (4096*j-a)//32
        state = [h*rho*(UNIT//16) for h in (a, b, -j)]
        assert state[0]+32*state[1]+4096*state[2] == 0
        jump = sum(abs(x-y)*(abs(x+y)+2*p) for x, y in zip(state, prev))
        assert regular*jump <= LOSS*early
        prev = state
    increment = regular*sum(x*x for x in prev)
    assert increment % LOSS == 0
    sites += increment//LOSS
    assert sites == 13430784483056822902472568733696
    return early, sites


def count(size, sites):
    # Complement the h positions on the right of a cut. An even subset maps
    # to a t-set with t congruent to h mod 2, and left minus right is t-h.
    m, k, n = MREF, K, N
    L = 1 << (m-1)
    def mean_numerator(h):
        imbalance = sum(abs(t-h)*comb(m, t) for t in range(h % 2, m+1, 2))
        twice = m*(L//2)-imbalance
        assert twice % 2 == 0
        return (1+min(h, m-h))*L + (k-1)*(twice//2)
    denom = prod(mean_numerator(h) for h in range(1, m))
    capacity = size-2-41*284-33*715
    bad = comb(L, 2)*561*76*715
    assert bad*10000 < capacity
    numerator = sites*L**(n-2)*capacity**(n-1)*(capacity-bad)
    assert denom << 9067 < numerator < denom << 9068
    # Count excluded lattice words directly by covering each projected
    # integer point with its unit cube inside the enlarged simplex.
    enlargement = k+1+(m-1)*715
    safe = capacity**n - bad*(capacity+enlargement)**(n-1)
    assert sites*L**(n-2)*safe > denom << 9067
    print("Simplex capacity and excluded numerator", capacity, bad)
    print("Original and lattice counts over 2^9067 in trillionths, rounded down",
          *(v*10**12//(denom << 9067) for v in (numerator, sites*L**(n-2)*safe)))


def small():
    prices = (1000, 1061, 1095, 1128)
    masks = [s for r in range(5) for s in combinations(range(4), r)
             if sum(prices[j] for j in s) <= 2156]
    for d, expected in [(1, [(0, 3)]), (9, [(0, 3), (1, 2)]), (10, [(1, 2)])]:
        gains = (1000, 1000+d, 1151, 1160)
        scores = {s: sum(gains[j] for j in s) for s in masks}
        best = max(scores.values())
        assert [s for s in masks if scores[s] == best] == expected
    print("Four-tile boundary checked at gain gaps", 1, 9, 10)


def table(task, words, **args):
    # Use the price replay only to make a source. Re-encode with the older
    # normal-bits encoder and sum raw squared errors across all 4,864 rows.
    cols = replay.make(words, task, 0, 0, **args)
    bank = public(task)
    for col, expected in zip(cols, bank, strict=True):
        assert max(col) < 896 and tensors.encode(col, 127) == expected
        tensors.bf16_in(col, -14, 4)
    result, base = [], 0
    for rows, decoded in zip(W, DEC):
        loss7 = loss8 = 0
        for (r, w), ((s7, w7), (s8, w8)) in zip(rows, decoded):
            for col, (sa, x) in zip(cols, bank):
                y = dot(w, col)
                q7, q8 = sa*s7*dot(w7, x), sa*s8*dot(w8, x)
                assert y % 16 == q8 % 8 == 0
                loss7 += r*(y-q7)**2
                loss8 += r*(y-q8)**2
        result.append(loss8-loss7)
        base += loss8
    assert len({a-GAIN*u for a, u in zip(result, words)}) == 1
    bias = (1-2*task)*85766148*(1 << 88)
    assert abs(result[0]-GAIN*words[0]-bias) < 640000 << 88
    return result, base


def full(size, early, sites):
    # Signed differences of distinct patterns have base-three coefficients
    # at most two in magnitude. The leading digit dominates all smaller ones.
    x = [size-1-281*(3**33-3**j) for j in range(MREF)]
    span = sum(x[17:])-sum(x[:17])
    index = 20
    gaps = [284]*(K-1)
    gaps[index-1] += x[-1]-x[-2]
    gaps[0] += x[0]-span-1-sum(gaps)
    prices = list(accumulate(gaps, initial=0))+x
    assert min(gaps) == 284 and x[0]-prices[K-1] == span+1
    # Assign the highest price to the exceptional first tile.
    order = [(33*j-1) % N for j in range(N)]
    assert len(set(order)) == N
    second = [size-1-prices[i] for i in order]
    assert min(second) == 0 and max(second) == size-1
    neg, start = table(1, second)
    prices = [-z for z in neg]
    assert min(prices) > 37*(max(prices)-min(prices))
    layers = [(j, 32 if j == 4 else 512, 0) for j in range(4, 13)]
    roots = (68719476735, 370725, 402, 1329)
    assert sum(r*r for r in roots) == (1 << 72)-1
    end, early_end = table(1, second, low=layers, roots=roots)
    assert end == neg and early_end-start >= LOSS*(early-1)
    lower, down = table(1, second, stage=-4)
    upper, up = table(1, second, stage=4)
    assert lower == upper == neg and down+up-2*start == 2*LOSS*(sites-early)
    print("Second baseline shifts in loss ticks", *((v-start)//LOSS for v in (early_end, down, up)))
    target = tuple(sorted((order.index(index), order.index(N-2))))
    other = tuple(sorted((order.index(index-1), order.index(N-1))))
    cap = sum(prices[i] for i in target)
    assert cap-sum(prices[i] for i in other) == 284*GAIN
    assert sum(sorted(prices)[:3]) > cap
    pairs = [(a, b) for a, b in combinations(range(N), 2) if prices[a]+prices[b] <= cap]
    gap = x[-1]//4-x[-2]//4
    for extra, expected in ((0, [other]), (gap-1, sorted((target, other))), (gap, [target])):
        words = [j+(j >= index)*extra for j in range(K)]+[size//2+t//4 for t in x]
        gains, _ = table(0, [words[i] for i in order])
        assert min(gains) > 37*(max(gains)-min(gains))
        assert 2*min(gains) > max(gains)
        scores = {pair: sum(gains[j] for j in pair) for pair in pairs}
        best = max(scores.values())
        winners = [p for p, v in scores.items() if v == best]
        assert winners == expected and scores[target]-scores[other] == GAIN*(1+extra-gap)
        print("Gap, affordable pairs, winning labels from zero", 1+extra, len(pairs), winners)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    size = private_sites()
    early, sites = baseline_sites()
    print("Private words and early and compensated baseline sites", size, early, sites)
    count(size, sites)
    small()
    full(size, early, sites)

