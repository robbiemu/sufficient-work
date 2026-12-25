"""Separate additional rank tests on the original priority draws."""
from itertools import combinations
from night_metrics import earlier, subset_for_cross


def discordant(h, f, pairs):
    return sum(earlier(h, i, j) != earlier(f, i, j) for i, j in pairs)


def uniform(h, f, draws):
    ids = draws["order"][:32]
    assert len(ids) == 32 and set(ids) == set(h) == set(f)
    n = discordant(h, f, combinations(ids, 2))
    return dict(probes=32, discordant=n, approve=n <= 48)


def weighted(head, pilot_full, draws):
    p, q = subset_for_cross(head, draws)
    assert set(p+q) == set(pilot_full)
    x = discordant(head, pilot_full, combinations(p, 2))
    y = discordant(head, pilot_full, combinations(q, 2))
    z = discordant(head, pilot_full, ((i, j) for i in p for j in q))
    value = 646*x + 905*y + 764*z
    return dict(probes=32, components=[x, y, z], statistic=value, approve=value <= 26000)


def checks(h, f, draws):
    ids = draws["order"][:32]
    p, q = subset_for_cross(h, draws)
    return dict(uniform=uniform({i:h[i] for i in ids}, {i:f[i] for i in ids}, draws),
                weighted=weighted(h, {i:f[i] for i in p+q}, draws))


def constants():
    from fractions import Fraction
    from math import comb
    from theory.pilot_kendall import hinge_table
    upper = hinge_table(64, 505, 32, 61)[61]
    risk = Fraction(upper, (61-48)*comb(64,32))
    assert upper == 1185067062696872321 and risk < Fraction(1, 20)
    print("uniform32", upper, comb(64,32), risk, f"{float(risk):.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    constants()
