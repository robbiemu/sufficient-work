"""Exact checks for the original-weighted-RMS OV specialization.

The proof only needs exp(-L) < 2**(-L); this checker uses the latter as a
rigorous upper bound and contains no floating-point exponentials.
"""
from fractions import Fraction as F
from itertools import combinations, product
import json


def run():
    threshold = F(1, 128)
    positive = F(1, 65)
    negative = F(1, 64*129*129)
    assert positive > threshold
    assert (positive-threshold)**2 > positive/400
    assert threshold > negative
    assert (threshold-negative)**2 > negative/400
    assert positive > F(1, 1600)  # derivative of t-sqrt(t)/20 is positive.
    assert F(105, 100)**2/F(2) < F(3, 4)**2
    assert F(3, 4)**3 < F(1, 2)

    vectors = list(product((0, 1), repeat=4))
    checks = positive_queries = negative_queries = 0
    for original in combinations(vectors, 2):
        pool = list(original)+[original[0]]*126
        m = len(original)
        log_ceiling = (m+128-1).bit_length()
        L = 3*log_ceiling
        for query in vectors:
            products = [sum(a*b for a, b in zip(key, query)) for key in pool]
            scores = [sum((-L*2*b)*a for a, b in zip(key, query))//2
                      for key in pool]
            assert scores == [-L*z for z in products]
            witnesses = sum(z == 0 for z in products)
            original_yes = any(sum(a*b for a, b in zip(key, query)) == 0
                               for key in original)
            assert bool(witnesses) == original_yes
            if witnesses:
                t_lower = F(witnesses, 64+witnesses)
                assert t_lower >= positive
                assert (t_lower-threshold)**2 > t_lower/400
                positive_queries += 1
            else:
                pool_upper = sum(F(1, 1 << (L*z)) for z in products)
                assert pool_upper <= F(m+127, 1 << L)
                t_upper = pool_upper/(64+pool_upper)
                assert t_upper < negative
                assert (threshold-t_upper)**2 > t_upper/400
                negative_queries += 1
            checks += 1
    return dict(boolean_pairs=120, queries=checks,
                positive_queries=positive_queries, negative_queries=negative_queries,
                padded_pool=128, exact_window=64, dimension=4,
                threshold=str(threshold), positive_t_lower=str(positive),
                negative_t_upper=str(negative),
                positive_squared_margin=str((positive-threshold)**2-positive/400),
                negative_squared_margin=str((threshold-negative)**2-negative/400),
                floating_point_exponentials=0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(run(), indent=2, sort_keys=True))
