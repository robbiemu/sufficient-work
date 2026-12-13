"""Exact deferred-decision identity for a finite external mark array."""
from fractions import Fraction as F
from itertools import product
import json


def check(policy, n=4, p=F(1, 4)):
    expected_read = expected_union = expected_missed = F(0)
    expected_output = probability_sum = F(0)
    for bits in product((0, 1), repeat=n):
        probability = p**sum(bits)*(1-p)**(n-sum(bits))
        read, output = set(), set()

        def inspect(i):
            read.add(i)
            return bits[i]

        output.update(policy(n, inspect))
        missed = sum(bit and i not in output for i, bit in enumerate(bits))/p
        probability_sum += probability
        expected_read += probability*len(read)
        expected_output += probability*len(output)
        expected_union += probability*len(read | output)
        expected_missed += probability*missed
    assert probability_sum == 1
    assert expected_missed >= n-expected_union
    return dict(inspected=str(expected_read), reported=str(expected_output),
                union=str(expected_union), missed_ht=str(expected_missed),
                unread_unreported_bound=str(n-expected_union))


def until_hit(n, inspect):
    for i in range(n):
        if inspect(i):
            return [i]
    return []


def two_probes(n, inspect):
    result = []
    first = inspect(0)
    if first:
        result.append(0)
    second = 1 if first else n-1
    if inspect(second):
        result.append(second)
    return result


def all_hits(n, inspect):
    return [i for i in range(n) if inspect(i)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    results = {"stop_at_first_hit": check(until_hit),
               "adaptive_two_probes": check(two_probes),
               "read_all": check(all_hits),
               "report_all_without_reading": check(lambda n, inspect: range(n)),
               "report_nothing": check(lambda n, inspect: [])}
    assert results["stop_at_first_hit"]["inspected"] == "175/64"
    assert results["stop_at_first_hit"]["missed_ht"] == "81/64"
    print(json.dumps(results, indent=2, sort_keys=True))
