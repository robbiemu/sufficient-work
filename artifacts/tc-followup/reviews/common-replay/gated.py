"""Exercise the submitted policy with fixed integer units and gated row access."""
from collections import Counter
from unittest.mock import patch
import sys

from receipt import ROOT, panels, reference

sys.path.insert(0, str(ROOT/"information"))
import common


def packed(pair):
    a, b = pair
    assert (1 << 64) % b == 0
    return a*((1 << 64)//b)


def exercise(gram, rows, stats):
    diag = [packed(gram[i][i]) for i in range(64)]
    columns = [[packed(x) for x in row[64:]] for row in gram]
    paid = common.Paid(diag, columns)
    for row in rows:
        seen = []

        def access(i, prev):
            assert 0 <= i < 64 and i not in seen and tuple(seen) == prev
            seen.append(i)
            return [packed(gram[i][j]) for j in prev]

        a, b = row["a"], row["b"]
        reply = common.policy(paid, a, b, access, stats)
        assert reply["chain"] == row["chain"] and reply["order"] == row["order"]
        switched = [i for i in range(64) if (a ^ b) >> i & 1]
        assert seen == switched + row["order"][:len(row["chain"])-1]
        assert len(seen) == row["charged"]
    # This diagnostic runs after all calls on the panel.
    full = max(y for r in gram for _, y in r)
    first = max(y for i, r in enumerate(gram) for j, (_, y) in enumerate(r)
                if i == j or j >= 64)
    return full.bit_length()-first.bit_length()


def main():
    gaps = Counter()
    stats = Counter()
    visits = Counter()
    original = common.annulus.query

    def counted(*args, **kwargs):
        before = stats["nodes"]
        reply = original(*args, **kwargs)
        visits[stats["nodes"]-before] += 1
        return reply

    n = 0
    with patch.object(common.annulus, "query", counted):
        for source, rows in panels():
            if rows:
                n += len(rows)
                gaps[exercise(reference(source), rows, stats)] += 1
    assert 0 < min(visits) <= max(visits) < 512
    print("full minus paid denominator bits", sorted(gaps.items()))
    print("fixed 2^64 matched", n, "chains and row orders", dict(stats))
    print("queries", visits.total(), "maximum visits", max(visits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
