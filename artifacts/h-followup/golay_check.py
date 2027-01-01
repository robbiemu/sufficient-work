"""Exhaustive, standard-library tests for the reflected-pair obstruction."""

from collections import Counter
from itertools import product


def check(k):
    # Coordinate zero is the common pair difference. Delete it to get
    # representatives 0 and the k-1 standard basis vectors.
    d = 1 << k
    v = [0] + [1 << i for i in range(1, k)]
    active = [u + bit for u in v for bit in (0, 1)]
    phase = [(-1) ** j for j in range(1, k + 1)]
    x = [weight for e in phase for weight in (1, e)]
    rows = [[(-1) ** ((r & u).bit_count() % 2) for u in active] for r in range(d)]

    linked, free = Counter(), Counter()
    for signs in product((-1, 1), repeat=2*k):
        signed = [a * b for a, b in zip(signs, x)]
        peak = max(abs(sum(a * b for a, b in zip(signed, row))) for row in rows)
        free[peak] += 1
        if all(signs[2*i+1] == phase[i] * signs[2*i] for i in range(k)):
            linked[peak] += 1
    assert linked == {2*k: 1 << k}
    assert free == {4: {4: 96, 6: 128, 8: 32}, 5: {6: 640, 8: 320, 10: 64}}[k]
    # Bound ln 2 by 0.69 and 0.70. Compare squared peaks.
    assert 100 * min(free)**2 < 4 * k * (k + 2) * 69
    if k == 4:
        assert 100 * (2*k)**2 < 4 * k * (k + 2) * 69
    else:
        assert 100 * (2*k)**2 > 4 * k * (k + 2) * 70
    print(f"d={d}, linked {dict(linked)}, unrestricted {dict(sorted(free.items()))}")


if __name__ == "__main__":
    check(4)
    check(5)
