"""Exact small permutations for the post-study label diagnostic."""
from fractions import Fraction as Q
from itertools import permutations, product, combinations
from math import comb

from explanation import quota


def shuffles(y, f):
    classes = sorted(set(y))
    ids = [[i for i in f if y[i]==k] for k in classes]
    for seq in product(*(permutations(z) for z in ids)):
        replacements = {k:iter(w) for k,w in zip(classes,seq,strict=True)}
        yield [next(replacements[y[i]]) for i in f]


def main():
    order = [0, 1, 2, 3, 4]
    n, m = 0, 0
    for y, f in product(product(range(3),repeat=5),
                        (order, order[::-1], [2,1,4,0,3])):
        actual = list(shuffles(y,f))
        m += len(actual)
        loss = Q(sum(sum(i>j for i,j in combinations(r,2)) for r in actual), len(actual))
        for k in range(1, 6):
            out = quota(y,order,f,k)
            assert loss == Q(out["mean_inversions"])
            assert 1-2*loss/comb(5,2) == Q(out["mean_tau"])
            hits = [len(set(r[:k]) & set(order[:k])) for r in actual]
            assert (min(hits),max(hits)) == (out["lower"],out["upper"])
            assert Q(sum(hits), len(hits)) == Q(out["mean_hits"])
            n += 1
    print(f"{n} quota and priority checks over {m} labeled permutations")


if __name__ == "__main__":
    main()
