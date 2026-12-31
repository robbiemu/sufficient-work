"""Exact checks for the paired Walsh transfer in scale.md. Python >=3.10."""
from fractions import Fraction
from functools import cache, reduce
from itertools import combinations
from math import comb, prod
from operator import xor
from pathlib import Path
from random import Random

from learn import threshold

N = 512
LIMIT = threshold([1]*N, 1, 2*N)


def walsh(a):
    a = list(a)
    h = 1
    while h < len(a):
        for start in range(0, len(a), 2*h):
            for i in range(start, start+h):
                x, y = a[i], a[i+h]
                a[i], a[i+h] = x+y, x-y
        h *= 2
    return a


def peak(a):
    return max(map(abs, walsh(a)))


def order(physical):
    """HS ranker specialized to independent swaps. ID keeps physical order."""
    result = physical[:1]
    while len(result) < len(physical):
        span = set(result)
        shift = result[0] ^ next(y for y in physical if y not in span)
        result.extend(y for y in physical if y ^ shift in span)
    return result


def check_moves(physical):
    """Replay the fitted fourth-feature stumps by XOR convolution."""
    seen = [0]*len(physical)
    for actual in order(physical):
        triples = walsh(v**3 for v in walsh(seen))
        counts = {y: triples[y]//(6*len(seen)) for y in physical if not seen[y]}
        high = max(counts.values()) or 1

        def score(y):
            feature = 100*counts[y]//high
            return 2*(feature >= 25) + (feature >= 50)
        assert max(counts, key=score) == actual
        seen[actual] = 1


@cache
def even_failure(u):
    """Union bound via a degree-six majorant of the conditional row tail."""
    r = N-u
    a = 34 + r%2
    b = a+2
    ratio = 0
    for s in range(r%2, r+1, 2):
        count = sum(comb(u, j) for j in range(u+1)
                    if (s+u-2*j)%4 == 0 and abs(s+u-2*j) > LIMIT)
        if count:
            poly = s*s*(s*s-a*a)*(s*s-b*b)
            assert poly > 0
            ratio = max(ratio, Fraction(count, (1 << (u-1))*poly))
    moment = r*(15*r*r-30*r+16 - (a*a+b*b)*(3*r-2) + a*a*b*b)
    return N*ratio*moment


def relations(points):
    """Affine evaluation rank and a basis of dependencies on quadratic columns."""
    pivots, kernel = {}, []
    for i, y in enumerate(points):
        bits = [j for j in range(9) if y >> j & 1]
        col = 512 | y
        for a, b in combinations(bits, 2):
            col |= 1 << (10 + b*(b-1)//2 + a)
        word = 1 << i
        while col:
            p = col & -col
            if p not in pivots:
                pivots[p] = col, word
                break
            value, dep = pivots[p]
            col ^= value
            word ^= dep
        else:
            kernel.append(word)
    return sum(p < 1024 for p in pivots), kernel


@cache
def ball_sum(u, weight):
    """Signed sum of a character over the Hamming ball of radius u-31."""
    return sum((-1)**j * comb(weight, j) * comb(u-weight, k-j)
               for k in range(u-30) for j in range(k+1))


def close_to_affine(points):
    u = len(points)
    h, kernel = relations(points)
    if len(kernel) > 12:
        return 1  # Skip expensive enumerations.
    dual = [0]
    for word in kernel:
        dual += [x ^ word for x in dual]
    return Fraction(sum(ball_sum(u, x.bit_count()) for x in dual), 1 << (u-h))


def full_rank(k):
    """Probability of maximal rank for odd k."""
    return prod(1-Fraction(1, 2**j) for j in range(3, k+1, 2))


def depth(path):
    for u in range(42, 30, -1):
        if even_failure(u) + close_to_affine(path[-u:]) < full_rank(9):
            return N-u
    return N-30


ALL = (1 << N)-1
ROWS = [sum(((y & t).bit_count() & 1) << y for y in range(N)) for t in range(N)]
BENT = reduce(xor, (ROWS[1 << j] & ROWS[2 << j] for j in range(0, 8, 2)))


def proposals():
    yield BENT
    rng = Random(111)
    terms = [ROWS[1 << i] & ROWS[1 << j] for i, j in combinations(range(9), 2)]
    for _ in range(15):
        yield reduce(xor, (v for v in terms if rng.getrandbits(1)), 0)


def passes(mask, known):
    r = known.bit_count()
    return all(N-r + abs(r-2*((row ^ mask) & known).bit_count()) <= LIMIT
               for row in ROWS)


def candidates(path, cap):
    """First feasible odd prefix for each proposal, before seeing any answers."""
    known = [0]
    for y in path:
        known.append(known[-1] | (1 << y))
    out = []
    for q in proposals():
        if not passes(q, known[cap]):
            continue
        lo, hi = 0, cap
        while lo+1 < hi:
            mid = (lo+hi)//2
            if passes(q, known[mid]):
                hi = mid
            else:
                lo = mid
        assert not passes(q, known[hi-1])
        out.append((hi, q))
    return sorted(out, key=lambda p: p[0])


def replay(path, schedule, omega):
    """Accept only after checking both peaks with the observed orientations."""
    known = observed = reads = 0
    for r, q in schedule:
        for y in path[reads:r]:
            known |= 1 << y
            observed |= ((omega >> y) & 1) << y
            reads += 1
        z = q ^ observed
        if passes(z, ALL):
            assert passes(z ^ observed, known)
            assert 444 <= reads == known.bit_count() == r
            return reads
    raise AssertionError('Fixture needs additional search')


def references():
    assert LIMIT == 92
    constant = 2*peak(1-2*(BENT >> y & 1) for y in range(N))
    assert constant == 64 <= threshold([1]*(2*N), 1, 2*N)
    print('constant peak, signing and identification reads', constant, 0, N)
    note = Path(__file__).parents[1] / 'hs-transcripts' / 'pairs.md'
    word = ''.join(note.read_text().split('~~~text')[1].split('~~~')[0].split())
    f = [{'.': 0, '+': t, '-': -t}[c] for c in word for t in (1, 1, 1, -1)]
    free = [y for y, v in enumerate(f) if not v]
    assert len(free) == 64 and relations(free)[0] == 10
    assert peak(f) == 28 and peak(v or 1 for v in f) <= LIMIT
    print('positive example reads, worst odd peak', N-len(free), len(free)+peak(f))


def main():
    references()
    lex = list(range(N))
    assert order(lex) == lex
    check_moves(lex)
    assert even_failure(30) < full_rank(9)
    assert even_failure(48) < Fraction(7, 16)*full_rank(5)
    print('even bounds u=30,40,41,48', *(even_failure(u) for u in (30, 40, 41, 48)))
    print('lex certified cap', 464)
    results = []
    at_41 = []
    for seed in range(300, 364):
        p = Random(seed).sample(range(N), N)
        if seed == 300:
            check_moves(p)
        paths = [p, order(p)]
        caps = [depth(path) for path in paths]
        assert caps == [472, 471]
        assert [relations(path[-41:])[0] for path in paths] == [10, 9]
        at_41.append([close_to_affine(path[-41:]) for path in paths])
        plans = [candidates(path, c) for path, c in zip(paths, caps)]
        answers = [0, Random(9000+seed).getrandbits(N), *(plan[0][1] for plan in plans)]
        results.append(caps + [replay(path, plan, omega)
                               for omega in answers for path, plan in zip(paths, plans)])
    print('affine union bounds at u=41, ID then HS')
    for col in zip(*at_41):
        print(min(col), max(col))
    print('cap, positive, shuffled, ID-aligned, HS-aligned. ID then HS')
    for col in zip(*results):
        print(min(col), sum(col), max(col))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to check all certificates')
    main()
