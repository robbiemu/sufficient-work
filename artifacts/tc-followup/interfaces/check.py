"""Checks of value-only and choice-only W4 results. Standard library, no weights file."""
from itertools import product, combinations, combinations_with_replacement, permutations
from math import comb, factorial
from random import Random
import values as v
from values import c
import counts
import small
import replay


def width(n):
    return (n-1).bit_length()


def tiny(g):
    data = small.makesmall(g)
    pairs = list(product(range(0, 33, 8),repeat=2))
    t = v.Ordered(c.Coder(data,g,pairs,bins=2))
    top = t.n-1
    old,_,_ = small.codewords(data,g,32,pairs)
    offset = used = 0
    for s in range(t.laws[-1].end+1):
        bodies = [x for x in combinations_with_replacement(range(t.n),g)
                  if not s or x[-1] == top]
        for a in range(top+2):
            seq = [b for b in bodies if b[0] >= a]
            assert v.tail(top,g-int(s>0),a,int(s>0)) == (
                len(seq), sum(map(sum,seq)), sum(x[0] for x in seq))
        for x in bodies:
            word = [d+s for d in x]
            u,r,b,e = t.traverse(vector=word)
            assert u == s and r == list(x) and b == offset
            offset = e
            for addr in range(b,e):
                assert t.traverse(code=addr) == (u,r,b,e)
            gains = [t.origin+32*d for d in word]
            if tuple(gains) in old:
                _,j,res,last = old[tuple(gains)]
                for i in range(j,last+1):
                    loss = 256*i+res
                    assert t.unpack(t.pack(loss,gains)) == (loss,gains)
                    used += 1
    assert offset == t.radix
    print("ordered toy, tiles, used, allocated",g,used,offset)


def cost_count():
    lower, _ = counts.expanded_counts()
    full = [c.model(t).radix for t in (0,1)]
    y = v.second()
    n, g = y.n, y.g
    assert n == c.model(0).n and g == 76
    print("task widths, lower, sufficient and sorted sufficient",
          *map(width,lower), *map(width,full), width(y.radix))
    assert [width(z) for z in lower+full] == [7964]*4
    gfac = factorial(g)
    a,b = divmod(lower[0]*lower[1],gfac)
    assert b == 0
    assert width(a) == 15558 and width(y.radix*full[0]) == v.BITS
    print("value only, lower and upper",width(a),v.BITS)
    print("millionths lower / 2^15557 down, upper / 2^15559 up",
          (10**6*a)>>15557, -((-10**6*y.radix*full[0])>>15559))
    print("known priority, choice lower and upper",width(lower[1]), width(full[1]))
    print("lex priority, choice lower and upper",width(lower[1]*gfac),width(full[1]*gfac))
    # Jensen on the number of visible comparisons. Use integer powers.
    e = lower[1]*gfac
    w = e**12 << (g-3)
    assert (1 << (12*8339)) < w < (1 << (12*8340))
    any_choice = full[1]*(n**g-(n-1)**g)
    print("unrestricted choices, lower and upper",8340,width(any_choice))
    assert 2**(g-1) < replay.EXTENDED and g*g < replay.EXTENDED
    assert width(any_choice) == 15717
    assert width(lower[1]*gfac) == width(full[1]*gfac) == 8334
    assert 2*g*80192465 > g*g*1277318


def value_inverse():
    # All equal-price and equal-gain pairs included. Only optimal values observed.
    g = 4
    sets = [s for j in range(g+1) for s in combinations(range(g), j)]
    cases = 0
    for price in product((7,8,9), repeat=g):
        for gain in product((7,8,9), repeat=g):
            pairs = [(sum(price[i] for i in s),sum(gain[i] for i in s)) for s in sets]
            baseline = (100,4)
            request = lambda b:max((v for cost,v in pairs if cost+baseline[1]<=b), default=None)
            grid = [request(b) for b in range(42)]
            feasible = next(i for i,x in enumerate(grid) if x is not None)
            assert feasible == baseline[1]
            avg = grid[-1]
            # Gain above empty mask is observed by subtracting the optimum
            # first loss from its value at the feasibility threshold.
            sizes = [(-1 if x is None else round(g*x/avg)) for x in grid]
            starts = [sizes.index(j) for j in range(g+1)]
            answer = [(b-a,grid[b]-grid[a]) for a,b in zip(starts,starts[1:])]
            order = sorted(zip(price,gain),key=lambda z:(z[0],-z[1]))
            assert answer == order
            cases += 1
    print("value-only curves inverted including ties",cases)


def exponents(n, order):
    # Increasing gains whose consecutive gaps realize all requested signs.
    pred = [set() for _ in range(n-1)]
    for i,bit in order.items():
        if bit:
            pred[i+2].add(i)
        else:
            pred[i].add(i+2)
    used = set()
    gaps = [0]*(n-1)
    for a in range(1,n):
        j = next(j for j in range(n-1) if j not in used and pred[j] <= used)
        gaps[j] = a
        used.add(j)
    g = [0]
    for d in gaps:
        g.append(g[-1]+d)
    return g


def quadruples():
    n = 7
    sets = [list(combinations(range(n), j)) for j in range(n+1)]
    score = lambda a,s:sum(a[i] for i in s)
    patterns = comparisons = extra = 0
    for p in permutations(range(1,n+1)):
        indices = [i for i in range(n-3) if p[i] == min(p[i:i+4]) and p[i+3] == max(p[i:i+4])]
        patterns += len(indices)
        for bits in product((False,True),repeat=len(indices)):
            g = exponents(n,dict(zip(indices,bits)))
            for i,bit in zip(indices,bits):
                rest = tuple(range(i+4,n))
                x,y = (i,i+3)+rest,(i+1,i+2)+rest
                b = max(score(p,x),score(p,y))
                best = max(score(g,s) for s in sets[len(x)] if score(p,s) <= b)
                opts = [s for s in sets[len(x)] if score(p,s)<=b and score(g,s)==best]
                assert opts == [x if bit else y]
                comparisons += 1
            extra += 1
    assert patterns*12 == (n-3)*factorial(n)
    print("seven tiles, orders, windows, distinguishable choices, checks",
          factorial(n),patterns,extra,comparisons)


def source(task,words):
    raw = replay.make(words,task,0,0)
    table = replay.losses(raw,task,len(words))
    return sum(x for x,_ in table),replay.gains(table)


def tensors():
    g = 76
    rng = Random(261226)
    words = [1<<i for i in range(g)]
    rng.shuffle(words)
    second = [(i%19)*7 for i in range(g)]
    rng.shuffle(second)
    pair = (source(0,words),source(1,second))
    for (_,gains),word in zip(pair,[words,second]):
        assert len({a-32*u for a,u in zip(gains,word)}) == 1
    addr = v.encode(pair)
    assert v.decode(addr) == v.canonical(pair)
    assert v.encode(tuple((k,y[::-1]) for k,y in pair)) == addr
    print("full-shape price indexing, distinct second prices, used bits",
          len(set(second)),addr.bit_length())
    # Two alternatives with the same gain order, different winning pairs.
    asc = [0,1,2,4]+list(range(5,77))
    desc = [0,2,3,4]+list(range(5,77))
    p = [78-i for i in range(76)]
    second_cost = source(1,p)[1]
    for a in (asc,desc):
        first = source(0,a)[1]
        assert first == sorted(set(first))
        p2 = [-z for z in second_cost]
        assert p2 == sorted(set(p2))
        assert p2[0]+p2[3] == p2[1]+p2[2] < p2[1]+p2[3]
        assert (first[0]+first[3] > first[1]+first[2]) == (a is asc)
    print("common preference order, opposite forced masks at size 74")


if __name__ == "__main__":
    assert __debug__
    for size in (1,2,3):
        tiny(size)
    cost_count()
    value_inverse()
    quadruples()
    tensors()
