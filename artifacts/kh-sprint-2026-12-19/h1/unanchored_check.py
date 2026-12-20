"""Exact small replays of unanchored.md. The sample lists are fixture-specific."""

from itertools import combinations

from anchored_rows_check import chi, recover, span, transform
from disperser_check import mul
from overlap_two_check import dot, sample_table


G = range(64)
BITS = [1 << i for i in range(6)]


def sparse(f, lifts):
    """Decode integer multiples of characters by maximizing occupied buckets."""
    panels = [transform([f(y) for y in lift]) for lift in lifts]
    sizes = [sum(c != 0 for c in row) for row in panels]
    best = sizes.index(max(sizes))
    lift = lifts[best]
    shifts = [transform([f(y ^ t) for y in lift]) for t in BITS]
    out = {}
    for j, c in enumerate(panels[best]):
        if c:
            assert c % len(lift) == 0 and all(abs(r[j]) == abs(c) for r in shifts)
            v = sum(t for t, r in zip(BITS, shifts) if r[j] == -c)
            assert v not in out
            out[v] = c // len(lift)
    return out, sizes


def skew():
    u = sample_table()  # 4U, so 8Q = 4I - 4U
    rows = [transform(r) for r in u]  # 4B
    assert all(abs(c) == 4 for row in rows for c in row)
    assert all(not dot(r, s) for r, s in combinations(rows, 2))
    assert all(u[x][z] == -u[z][x] for x, z in combinations(G, 2))
    flats = [{z for z in G if r[z]} for r in u]
    assert max(len(a & b) for a, b in combinations(flats, 2)) == 2
    assert all(sum(rows[x][y] != 4 * chi(x, y) for x in G) == 8 for y in G)

    # Exercise the scale-8 branch with b=1, h=2 (initial cutoff 4).
    # For b=1, T needs only zero and the bits. Use the high-bit subspace
    # and its three one-bit extensions as complements for these graph flats.
    sampled = {
        d ^ t ^ i for d in range(0, 64, 8) for t in [0] + BITS for i in (0, 1, 2, 4)
    }
    hidden = set(G) - sampled
    assert len(hidden) == 8
    incoming = {x: {} for x in hidden}
    for z in sampled:
        indicator = [int(rows[z][y] != 4 * chi(z, y)) for y in G]
        decoded = recover(indicator, 3)  # 8Q_zx at frequency v = x + z
        assert len(span(decoded)) == 8 and sum(indicator) == 8
        for v, c in decoded.items():
            if z ^ v in hidden:
                incoming[z ^ v][z] = -c
    for x, entries in incoming.items():
        space = span(x ^ z for z in entries)
        assert len(space) == 8 and {x ^ v for v in space} == flats[x]
        proj = {v & 7: v for v in space}
        assert len(proj) == 8
        coeff, _ = sparse(lambda t: entries[x ^ proj[(t ^ x) & 7]], [[0]])
        (rep,) = coeff
        assert coeff[rep] == chi(x, rep)
        for y in G:
            changed = all(chi(v, rep ^ y) == 1 for v in space)
            assert changed == (rows[x][y] != 4 * chi(x, y))
    print("order 64, 56 sampled, 8 hidden spans and rows recovered")


def lift_at(a):
    # Transpose of polynomial evaluation in GF(256), as 2*4^2*7 = 224.
    powers = [1]
    for _ in BITS[1:]:
        powers.append(mul(powers[-1], a))
    return [sum(t for t, p in zip(BITS, powers) if chi(p, u) < 0) for u in range(256)]


def collisions():
    # Single-row test, with no claim that these changes extend to a Hadamard.
    reps = {0, 2, 4, 8}
    row = [int(y % 16 in reps) for y in G]
    spectrum = transform(row)
    space = span(v for v in G if spectrum[v])
    assert space == set(range(16))
    x = 38
    q = {x ^ v: spectrum[v] // 4 for v in space if spectrum[v]}  # 16Q
    assert len(q) == 10 and span(x ^ z for z in q if z != x) == space
    # Use three evaluation points, stopping at the first injective one.
    coeff, sizes = sparse(
        lambda t: q.get(x ^ ((x ^ t) & 15), 0), [lift_at(a) for a in range(3)]
    )
    assert sizes == [0, 2, 4] and coeff == {y: chi(x, y) for y in reps}

    # At s=4, bs=16 suffices for exact recovery but m=16 rejects the row.
    s = b = 4
    candidate = recover(row, (b * s).bit_length() - 1)
    assert {x ^ v: c for v, c in candidate.items()} == q
    assert s < len(span(candidate)) <= b * s

    # At s=2, m>bs. Test the safety list on every possible nonempty proposal.
    s = 2
    assert len(space) > b * s
    radius = s.bit_length() - 1 + b.bit_length()
    probes = [y for y in G if y.bit_count() <= radius]
    proposals = [(0, 1)] + [(v, sign) for v in G if v for sign in (-1, 1)]
    for v, sign in proposals:
        assert any((chi(v, y) == sign) != row[y] for y in probes)
    print(
        "four cosets, occupied buckets",
        sizes,
        "false proposals rejected",
        len(proposals),
    )


if __name__ == "__main__":
    skew()
    collisions()
