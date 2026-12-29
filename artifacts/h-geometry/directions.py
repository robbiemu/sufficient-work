"""Finite check of directions.md outside its asymptotic width regime.

Run python3 -B artifacts/h-geometry/directions.py. Bit y of a column
records the exponent at row y.
"""

from itertools import combinations

from twins import U, V, dot, functions, span


N = 10
D = 1 << N
POINTS = range(D)
UNITS = [1 << i for i in range(N)]
W = span([U, V])


def graph(t):
    # The images of 1 and X under multiplication by t in F2[X]/(X²+X+1).
    xt = (t << 1) ^ (7 if t & 2 else 0)
    return span([U, V, 64 ^ (t << 8), 128 ^ (xt << 8)])


def perp(space):
    return {a for a in POINTS if all(not dot(a, h) for h in space)}


def pack(rows):
    return sum(1 << y for y in rows)


def check_spaces(table, slots, walsh, space):
    lists = [[] for _ in POINTS]
    for col, slot in zip(table, slots):
        label = sum(e for e in UNITS if col >> e & 1)
        assert (label, col >> V & 1) == slot
        lists[label].append(col ^ walsh[label])
    assert all(len(lists[a]) == 2 * (1 - dot(a, U)) for a in POINTS)

    # The list at label zero is exceptional. Its fiber bounds the periods.
    for group in lists:
        group.sort()
    exceptional = {a for a in POINTS if lists[a] == lists[0]}
    assert len(exceptional) == 64 and exceptional == perp(space)
    periods = {a for a in exceptional if all(lists[b ^ a] == lists[b] for b in POINTS)}
    assert periods == exceptional and perp(periods) == space

    # Intersect constant-derivative spaces over distinct observed corrections.
    common = set(POINTS)
    for correction in {c for group in lists for c in group}:
        f = [correction >> y & 1 for y in POINTS]
        common = {h for h in common if all(f[y ^ h] ^ f[y] == f[h] ^ f[0] for y in POINTS)}
    assert common == space


def check():
    spaces = [graph(t) for t in range(4)]
    assert all(len(s) == 16 for s in spaces)
    assert all(a & b == W for a, b in combinations(spaces, 2))
    cosets = [{y ^ offset for y in s} for s, offset in zip(spaces, (18, 20, 22, 34))]
    lines = {0, *UNITS}
    chosen = set().union(*cosets)
    assert chosen.isdisjoint(lines)
    probes = [(1 << D) - 1 if x in lines else pack(lines | {x, x ^ U}) for x in POINTS]

    # Reserve every potentially changed slot before filling the other columns.
    labels = sorted(perp({U}))
    reserved = [(a, 1) for a in labels if not dot(a, V)]
    chosen_mask = pack(chosen)
    eligible = [x for x in POINTS if x not in lines and not probes[x] & chosen_mask]
    placement = dict(zip(eligible, reserved))
    assert len(placement) == len(reserved) == 256
    remaining = iter(sorted({(a, k) for a in labels for k in (0, 1)} - set(reserved)))
    slots = [placement[x] if x in placement else next(remaining) for x in POINTS]
    assert slots[0] == (0, 0)

    walsh = {a: pack(y for y in POINTS if dot(a, y)) for a in labels}
    f1, f2 = [pack(y for y in POINTS if functions(y, None)[j]) for j in (0, 1)]
    base = [walsh[a] ^ (dot(a, V) * f1) ^ (k * f2) for a, k in slots]
    for space, coset in zip(spaces, cosets):
        affected = perp(space)
        flip = pack(coset)
        table = [col ^ flip if k and a in affected else col
                 for col, (a, k) in zip(base, slots)]
        assert table[0] == 0 and all(not col & 1 for col in table)
        assert all((a ^ b).bit_count() == D // 2 for a, b in combinations(table, 2))
        assert all(not (a ^ b) & mask for a, b, mask in zip(table, base, probes))
        check_spaces(table, slots, walsh, space)
    print("tables", len(spaces), "common probes", sum(mask.bit_count() for mask in probes),
          "reserved slots", len(reserved), "eligible columns", len(eligible))
    print("K = S = V_t, sizes", list(map(len, spaces)), "pairwise intersection", sorted(W),
          "decoding row", V)


if __name__ == "__main__":
    check()
