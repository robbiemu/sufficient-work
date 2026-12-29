"""Read fibers --central output, including lists too short for --sweep."""
from collections import Counter
import sys

from degrees import core
from separated import Field, check
from whole import root_signs


def sizes(edges):
    active = edges
    result = []
    for threshold in range(1, len(edges)+1):
        keep = core(active, threshold)
        if not keep:
            break
        result.append(len(keep))
        active = {p: active[p] for p in keep}
    return result


def main(stream):
    fields, nonempty, unsigned, signed = (Counter() for _ in range(4))
    seen = set()
    total = 0
    for line in stream:
        tag, *data = line.split()
        q, count, *pairs = map(int, data)
        check(tag == "central" and q % 16 == 15 and q not in seen and
              len(pairs) % 2 == 0, "invalid central row")
        fields[q % 32] += 1
        seen.add(q)
        if not pairs:
            continue
        field = Field(q)
        key = ((q-7)//8,)*4 + (-1,)
        plain, split = {}, {}
        for a, z in zip(pairs[::2], pairs[1::2]):
            check(1 < a < z < q and (a, z) not in plain and field.key(a, z) == key,
                  "central histogram")
            for u, v in ((a, z), (z, a)):
                plain[u, v] = u
                split[u, v] = u, root_signs(q, u, v)
        nonempty[q % 32] += 1
        total += len(plain)
        left, right = sizes(plain), sizes(split)
        unsigned.update(range(1, len(left)+1))
        signed.update(range(1, len(right)+1))
        print("core", q, count, left, right)
    check(seen, "empty input")
    for name, counts in (("eligible", fields), ("nonempty", nonempty),
                         ("unsigned", unsigned), ("signed", signed)):
        print(name, sorted(counts.items()))
    print("incidences", total)


if __name__ == "__main__":
    main(sys.stdin)
