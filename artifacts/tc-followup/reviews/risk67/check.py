"""Audit cap 61 via ordered tails and a fixed prior on one-exchange failures."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, perm


def tails(size, central, improper):
    """Count ordered final triples in which all improper rows are hidden."""
    ordinary = size - len(central) - improper
    result = {}
    for keys in product(central + ".!", repeat=3):
        if keys.count("!") != improper or any(keys.count(c) > 1 for c in central):
            continue
        result[keys] = factorial(improper) * perm(ordinary, keys.count("."))
    assert sum(result.values()) == perm(3, improper) * perm(size-improper, 3-improper)
    return result


def reject(seen):
    return "!" in seen or any(x in seen and y in seen for x, y in ("Ab", "Ac", "Bc"))


def schedules(seen):
    if "A" in seen:
        return [("OOO", F(1))]
    if "c" in seen:
        return [("III", F(1))]
    if not seen:
        return [("IOI", F(1, 2)), ("OIO", F(1, 2))]
    if seen == "a":
        return [("IIO", F(2, 3)), ("III", F(1, 3))]
    p = {"C": F(1), "B": F(1123, 4914), "b": F(3791, 17010),
         "aB": F(163, 630), "aC": F(7, 34), "bC": F(9025, 44226),
         "BC": F(1, 4), "ab": F(1, 4), "aBC": F(1, 4), "abC": F(1, 4)}[seen]
    return [("OOO", p), ("III", 1-p)]


def passes(seen, ins, outs, plan):
    deck = {"I": iter(ins), "O": iter(outs)}
    for step in range(3):
        side = "O" if "A" in seen else "I" if "c" in seen else plan[step]
        key = next(deck[side])
        seen += key
        if reject(seen):
            return False
        if step == 0 and (plan, key) == ("IOI", "C"):
            plan = "IOO"
        if step == 0 and (plan, key) == ("OIO", "a"):
            plan = "OII"
    return True


def enumerate_profiles():
    risks = {}
    perfect = forced = 0
    for letters in product("Aa-", "Bb-", "Cc-"):
        middle = "".join(letters).replace("-", "")
        ic = "".join(c for c in middle if c.isupper())
        oc = "".join(c for c in middle if c.islower())
        # Every remaining I is high or improper low. O has the opposite choices.
        for lo, hi in product(range(17-len(ic)), range(49-len(oc))):
            if 48-len(oc)-hi+lo > 48 or 16-len(ic)-lo+hi > 16:
                continue
            if max(lo, hi) > 3:
                forced += 1
                continue
            total = F()
            left = tails(16, ic, lo)
            right = tails(48, oc, hi)
            for (ins, a), (outs, b) in product(left.items(), right.items()):
                seen = "".join(c for c in middle if c not in ins+outs)
                if reject(seen):
                    continue
                for plan, weight in schedules(seen):
                    if passes(seen, ins, outs, plan):
                        total += a*b*weight
            prob = total / (perm(16, 3) * perm(48, 3))
            if lo == hi == 0 and middle == oc+ic:
                assert prob == 1
                perfect += 1
            else:
                risks[middle + "L"*lo + "h"*hi] = prob
    assert perfect == 20 and len(risks) == 232
    print("Profiles with forced rejection", forced)
    print("Other profiles", perfect, "perfect,", len(risks), "failing")
    return risks


def witness():
    """Form the actual 64-level assignments in both orientations."""
    base = list(range(52, 68)) + list(range(1, 49))
    ins, outs = range(16), range(16, 64)
    support = Counter()
    panels = set()
    for first, second, level in ((ins, outs, 51), (outs, ins, 49)):
        for r, j in product(first, second):
            scores = base.copy()
            scores[r], scores[j] = level, 50
            assert min(scores[:16]) > max(scores[16:])
            for x in range(64):
                if x == j:
                    continue
                old = scores[x]
                scores[x] = 100-level if x in first else base[r]
                panels.add(bytes(scores))
                i, o = set(scores[:16]), set(scores[16:])
                assert len(i | o) == 64
                assert len(o.intersection(sorted(i | o)[-16:])) == 1
                middle = "".join(c if v in i else c.lower() if v in o else ""
                                 for v, c in enumerate("ABC", 49))
                support[middle + "L"*sum(v < 49 for v in i)
                        + "h"*sum(v > 51 for v in o)] += 1
                scores[x] = old
    assert len(panels) == sum(support.values()) == 96768
    print("One-exchange failures by profile", dict(sorted(support.items())))
    return support


def guaranteed(k, n, base_omissions):
    """Minimize the charge over feasible opposite omissions after each first move."""
    def moved(v):
        ranks = range(1, k-3+v+1)
        return 3*n-v + sum(max(0, rank-(k-3)) for rank in ranks)

    total = (3-base_omissions)*moved(base_omissions)
    for rank in range(1, k-3+base_omissions+1):
        total += min(moved(v) for v in range(4) if k-3+v >= rank)
    return total


if __name__ == "__main__":
    assert __debug__
    risk = enumerate_profiles()
    prior = witness()
    floors = [guaranteed(16, 48, v) + guaranteed(48, 16, 3-v) for v in range(4)]
    lower = F(min(floors), sum(prior.values()))
    upper = max(risk.values())
    assert lower == upper == F(2305, 48384) < F(1, 20)
    assert prior.keys() == {t for t in risk if risk[t] == upper}
    print("Forced assurances by base outsider omissions", floors)
    print("Lower", lower, "upper", upper, "all six prior profiles tight")
