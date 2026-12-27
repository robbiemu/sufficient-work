"""Deterministic tests of the sampler, score interface and fallback."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from random import Random

from policy import IDS, WEIGHTS, TABLE, MASS, decide, suffix_sums, unrank


def samples():
    w = (4, 2, 2, 7, 1, 5, 2, 3)
    total = 0
    for k in range(9):
        sums = suffix_sums(w,k)
        mass = sums[0][k]
        counts = Counter(unrank(w,sums,k,t) for t in range(mass))
        assert counts == {s: prod(w[i] for i in s) for s in combinations(range(8),k)}
        total += mass
    assert total==prod(1+a for a in w)
    print("all tickets in small tables",total)
    # Compare full-size suffix sums to a forward product excluding each prefix.
    for i in range(33):
        row = [1]
        for w in reversed(WEIGHTS[i:]):
            row = [a+w*b for a,b in zip(row+[0],[0]+row)][:8]
        assert tuple(row+[0]*(8-len(row)))==TABLE[i]
    assert unrank(WEIGHTS,TABLE,7,0)==tuple(range(7))
    assert unrank(WEIGHTS,TABLE,7,MASS-1)==tuple(range(25,32))
    # Rare bad-order approval misses nine displaced IDs.
    avoid = F(TABLE[9][7],MASS)
    assert 0<avoid<F(1,20)
    print("mass bits",MASS.bit_length(),"nine shifted pass",f"{float(avoid):.12f}")


def trials():
    calls = []
    def run(proxy, keys, tickets):
        calls.clear()
        draws = iter(tickets)
        def draw(limit):
            assert limit==MASS
            return next(draws)
        def score(i):
            assert i not in calls
            calls.append(i)
            return keys[i]
        result = decide(proxy,score,draw)
        assert next(draws,None) is None
        ref = sorted(IDS,key=lambda i:(-keys[i],i))
        sel = set(result.sample)
        assert len(sel)==14 and len(set(proxy[:32])&sel)==7
        a = [i for i in proxy if i in sel]
        b = [i for i in ref if i in sel]
        assert result.sample==tuple(a)==tuple(calls[:14])
        assert result.approved==(a==b)
        assert result.full_rows==len(calls)==(14 if a==b else 64)
        assert result.order==tuple(proxy if a==b else ref)
        return result

    assert run(IDS, [0.0]*64, (1,2)).approved
    assert not run(IDS, IDS, (1,2)).approved
    bad = [-k for k in list(reversed(range(55,64)))+list(range(55))]
    ok = run(IDS,bad,(MASS-1,MASS-1))
    fail = run(IDS,bad,(0,0))
    assert ok.approved and not fail.approved and ok.order!=fail.order
    print("same bad order, sampled inversions",ok.sampled_inversions,fail.sampled_inversions)
    rng = Random(3301)
    for _ in range(128):
        order = rng.sample(IDS,64)
        values = [F(rng.randrange(-8,9),4) for i in IDS]
        for i in (2,17,50):
            values[i] = float(values[i])
        tickets = (rng.randrange(MASS),rng.randrange(MASS))
        run(order,values,tickets)
        a = sorted(IDS,key=lambda i:(-values[i],i))
        assert run(a,values,tickets).approved
    print("128 checked permutations and 128 perfect matching controls")
    for proxy,score,draw in ((IDS[:-1],lambda i:0,lambda n:0),
                              (IDS,lambda i:float("nan"),lambda n:0),
                              (IDS,lambda i:0,lambda n:n)):
        try:
            decide(proxy,score,draw)
        except ValueError:
            continue
        raise AssertionError("invalid request accepted")
    print("three malformed requests rejected")


if __name__=="__main__":
    assert __debug__
    samples()
    trials()
