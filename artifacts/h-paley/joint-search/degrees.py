"""Minimum-degree tests on normalized four-row histories, before modular filters."""
from collections import Counter
import sys

from separated import Field, check
from whole import root_signs


def core(edges, threshold):
    # An ordered pair's group id includes its history. Its right vertex is
    # the left vertex of the reversed pair in the reversed history.
    active = {p for p in edges if p[::-1] in edges}
    while active:
        degrees = Counter(edges[p] for p in active)
        new = {p for p in active
               if min(degrees[edges[p]], degrees[edges[p[::-1]]]) >= threshold}
        if len(active) == len(new):
            break
        active = new
    return active


def scan(q, fibers, threshold):
    plain, signed = {}, {}
    for index, (a, labels) in enumerate(fibers):
        if len(labels) < threshold:
            continue
        for z in labels:
            check((a, z) not in plain, "repeated extension")
            plain[a, z] = index
            signed[a, z] = index, root_signs(q, a, z)
    sizes = []
    t = threshold
    active = core(plain, t)
    if active:
        field = Field(q)
        keys = {field.key(a, z) for a, z in active}
        print("history", q, sorted(keys))
        while active:
            sizes.append(len(active))
            t += 1
            active = core({p: plain[p] for p in active}, t)
    signed_size = len(core(signed, threshold))
    return tuple(sizes), signed_size


def main(stream, threshold):
    entries = []
    tested, unsigned, signed = set(), Counter(), 0
    for line in stream:
        tag, p, *rest = line.split()
        q = int(p)
        if tag == "fiber":
            entries.append((int(rest[0]), list(map(int, rest[1:]))))
            continue
        check(tag == "summary" and q not in tested, "bad input")
        tested.add(q)
        counts, sig = scan(q, entries, threshold)
        if counts or sig:
            print("survivors", q, counts, sig)
        signed += int(sig > 0)
        unsigned.update(range(threshold, threshold+len(counts)))
        entries.clear()
    check(tested and not entries, "incomplete")
    print("degrees", len(tested), threshold, sorted(unsigned.items()), signed)


if __name__ == "__main__":
    main(sys.stdin, 4 if "--sweep" in sys.argv else 3)
