"""Incidence bound only. Standard library, no field enumeration."""
from itertools import combinations_with_replacement

# Active left labels, maximum number of rights per representative,
# maximum total number of rights in one orbit.
TYPES = ((2, 1, 1), (3, 1, 2), (3, 3, 3), (4, 2, 4), (5, 2, 6), (6, 3, 9))

def loop(t):
    return t[0] == t[1]

def bound(types, i):
    a = types[i]
    available = sum(min(a[1], b[1]) for j,b in enumerate(types)
                    if i != j and not (loop(a) and loop(b)))
    return min(a[2], available)

for m in range(3, 9):
    for types in combinations_with_replacement(TYPES, m):
        size = sum(t[0] for t in types)
        if size > 16 or size % 2:
            continue
        total = sum(bound(types, i) for i in range(m))
        if total >= size:
            print(''.join('L' if loop(t) else str(t[0]) for t in types), total - size)
