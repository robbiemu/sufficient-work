"""Small exact checks for signed-forest.md. Python 3.11, standard library only."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product


ZERO = (0, 0, 0)
E0, E1, E2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
U, V = (1, 0), (0, 1)
AXES = frozenset(range(3))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def scale(a, x):
    return tuple(a*v for v in x)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def times(matrix, word):
    return add(*(scale(a, col) for col, a in zip(matrix, word, strict=True)))


def loss(rows, matrices, words):
    answer = [0, 0]
    for (mass, first, second), matrix in zip(rows, matrices, strict=True):
        for task, targets in enumerate((first, second)):
            for c, q in targets.items():
                diff = add(times(matrix, words[c]), scale(-1, q))
                answer[task] += mass * dot(diff, diff) / len(targets)
    return tuple(answer)


def local_sources(rows, bits, second_ids=None):
    """Check exact realizations and single-valued local index maps."""
    first_ids = {c: i for i, c in enumerate(sorted(set().union(*(r[1] for r in rows))), 1)}
    if second_ids is None:
        second_ids = {c: i for i, c in enumerate(sorted(set().union(*(r[2] for r in rows))), 1)}
    assert bits == sum((len(field)-1).bit_length() for field in (rows, first_ids, second_ids))
    assert sum(r[0] for r in rows) == 1
    shared, first, second = {}, {}, {}
    for i, (_, t1, t2) in enumerate(rows):
        for a, b in product(t1, t2):
            j, l = first_ids[a], second_ids[b]
            x = (scale(F(1, j), t1[a]), scale(F(1, l), t2[b]))
            y, z = scale(j, U), scale(l, V)
            assert shared.setdefault(x, i) == i
            assert first.setdefault(y, a) == a and second.setdefault(z, b) == b
            assert times(x, y) == t1[a] and times(x, z) == t2[b]


def gram(row, task):
    mass, targets = row[0], row[task]
    return tuple(tuple(sum(mass*q[i]*q[j]/len(targets) for q in targets.values())
                       for j in range(3)) for i in range(3))


# Exact floor algorithms restricted to k=2, r=3, one coordinate per target.
# Each dictionary entry is (axis, weighted squared norm), including zero targets.
def diagonal_instance(rows):
    first, classes, small = set(), [], {}
    for mass, a, b in rows:
        first.update(a)
        block = {}
        for targets in (a, b):
            for c, q in targets.items():
                assert sum(bool(x) for x in q) <= 1
                axis = next((j for j in AXES if q[j]), 0)
                block[c] = (axis, mass*dot(q, q)/len(targets))
        if len(block) > 2:
            classes.append(block)
        else:
            for c, (_, w) in block.items():
                small[c] = small.get(c, 0) + w
    return first, classes, small


def diag(block, slots):
    weights = [0, 0, 0]
    for c in block.keys() & slots:
        axis, weight = block[c]
        weights[axis] += weight
    return weights


def top(scores, face):
    fixed, tie, n = face
    if not n:
        return sum(scores[j] for j in fixed), (fixed, set(), 0)
    cutoff = sorted((scores[j] for j in tie), reverse=True)[n-1]
    high = {j for j in tie if scores[j] > cutoff}
    new = (fixed | high, {j for j in tie if scores[j] == cutoff}, n-len(high))
    return sum(scores[j] for j in new[0]) + cutoff*new[2], new


def restrict(face, block, dead):
    fixed, tie, n = face
    drop = {block[c][0] for c in block.keys() & dead if block[c][1]}
    if fixed & drop or len(tie-drop) < n:
        return None
    return fixed, tie-drop, n


def visible(face, column):
    fixed, tie, n = face
    j, w = column
    return bool(w and (j in fixed or (n and j in tie)))


def face_entry(first, block, active, free):
    """The two modes, with unconditional projection on unshared free leaves."""
    second = block.keys() - first
    h2 = diag(block, second)
    h1 = diag(block, first & (active | free))
    for d in (1, 2):
        value, face = top(h2, (set(), AXES, d))
        if value < sum(h2)-min(h2):
            continue
        face = restrict(face, block, second-active-free)
        if face is None or (d == 2 and any(not visible(face, block[c]) for c in second & active)):
            continue
        best, finish = top(h1, face)
        yield best, d == 1 or all(visible(finish, block[c]) for c in active & block.keys())


def combine(entries):
    gain, attained = 0, True
    for entry in entries:
        if entry is None:
            return None
        gain += entry[0]
        attained &= entry[1]
    return gain, attained


def choices(items):
    seq = sorted(items)
    for bits in product((False, True), repeat=len(seq)):
        yield {c for c, bit in zip(seq, bits, strict=True) if bit}


def tree(first, classes, small):
    """Bottom-up two-entry messages. None means infeasible."""
    slots = set().union(*classes)
    owners = {c: {i for i, row in enumerate(classes) if c in row} for c in slots}
    forced = {c for c in small if small[c]}
    free = {c for c in slots-forced if len(owners[c]) == 1}
    shared = slots-free-forced
    visited = set()

    @cache
    def node(i, parent=None, bit=False):
        visited.add(i)
        row = classes[i]
        children = (row.keys() & shared) - {parent}
        result = None
        for selected in choices(children):
            active = forced | selected | ({parent} if bit else set())
            local = max(face_entry(first, row, active, free), default=None)
            if local is None:
                continue
            rest = (node(j, c, c in active) for c in children for j in owners[c]-{i})
            total = combine([local, *rest])
            if total is not None and (result is None or total > result):
                result = total
        return result

    unary = sum(small[c] for c in first & forced)
    parts = [node(i) for i in range(len(classes)) if i not in visited]
    return combine([(unary, True), *parts])


SUPPORTS = [set(s) for n in (1, 2, 3) for s in combinations(range(3), n)]


def support_entries(first, block, active):
    """Independent parameterization by the support of a line or a plane normal.

    On each open simplex of squared coordinates the two trace functions
    are affine, so their extrema and constancy reduce to the vertices.
    """
    second = block.keys() - first
    h2 = diag(block, second)
    h1 = diag(block, active & first)
    m = sum(h2)-min(h2)
    for support in SUPPORTS:
        # Line with kernel. A nonzero second target projects nontrivially
        # exactly when its axis is in the support.
        if all(h2[j] == m for j in support):
            if not any(block[c][1] and block[c][0] in support for c in second-active):
                gains = {h1[j] for j in support}
                yield max(gains), len(gains) == 1
        # Plane with normal supported here. A second output is active
        # exactly when it is nonzero, including all forced-zero tests.
        if all(sum(h2)-h2[j] == m for j in support):
            nonzero = {c for c, (j, w) in block.items() if w and support != {j}}
            if nonzero & second == active & second:
                gains = {sum(h1)-h1[j] for j in support}
                yield max(gains), len(gains) == 1 and active & first <= nonzero


def exhaustive(first, classes, small):
    slots = set(small).union(*classes)

    @cache
    def local(i, bits):
        return max(support_entries(first, classes[i], bits), default=None)

    def candidates():
        for active in choices(slots):
            if any(small[c] for c in small.keys()-first-active):
                continue
            unary = sum(small[c] for c in small.keys() & first & active)
            entries = [local(i, frozenset(active & row.keys())) for i, row in enumerate(classes)]
            result = combine([(unary, True), *entries])
            if result is not None:
                yield result

    return max(candidates(), default=None)


def propagate(first, classes, small):
    mandatory, live, dead = [], {c for c in small.keys()-first if small[c]}, set()
    for block in classes:
        second = {c: block[c] for c in block.keys()-first}
        h = diag(second, set(second))
        if sum(bool(w) for w in h) >= 2:
            mandatory.append((second, top(h, (set(), AXES, 2))[1]))
        else:
            live.update(c for c in second if second[c][1])
    rounds = []
    while True:
        new = set()
        for block, original in mandatory:
            face = restrict(original, block, dead)
            if face is None:
                return False, rounds
            new.update(c for c in block.keys()-dead if not visible(face, block[c]))
        if not new:
            return True, rounds
        rounds.append(new)
        if live & new:
            return False, rounds
        dead.update(new)


def check_floor(instance):
    value = tree(*instance)
    assert value == exhaustive(*instance)
    assert (value is not None) == propagate(*instance)[0]
    if value is None:
        return None
    first, classes, small = instance
    energy = sum(small[c] for c in small.keys() & first) + sum(sum(diag(b, first)) for b in classes)
    return energy-value[0], value[1]


def families():
    counts = {True: 0, False: 0, None: 0}
    for j, a, b, c, h, t in product(range(3), (1, 3), range(2), range(2), range(2), range(2)):
        # Two branches, one joined by a first slot and one by a second.
        rows = [
            {"a": (1, a), "c": (2, 1), "b": (1, j), "h": (0, 4), "i": (2, 1)},
            {"c": (2, c), "d": (1, 1), "r": (0, 1)},
            {"e": (1, 1), "f": (2, 1), "b": (1, b)},
        ]
        result = check_floor((set("acdef"), rows, {"i": h, "c": t}))
        counts[None if result is None else result[1]] += 1
    assert counts == {True: 29, False: 35, None: 32}
    print("diagonal trees, attained / only approached / infeasible",
          counts[True], counts[False], counts[None])

    # One inactive slot shrinks a tie and forces a second slot in a later round.
    rows = [
        {"a": (0, 1), "h": (1, 0), "j": (0, 1), "l": (1, 1)},
        {"b": (0, 1), "h": (1, 1), "q": (1, 1), "f": (0, 3), "g": (2, 2)},
        {"c": (2, 1), "d": (1, 1), "q": (2, 1)},
    ]
    instance = set("abcd"), rows, {}
    assert propagate(*instance) == (False, [{"h"}, {"q"}])
    assert check_floor(instance) is None
    # Three classes sharing a single slot. One unit lost per class.
    rows = [{a: (0, 1), b: (1, 1), "q": (2, x)} for a, b, x in
            (("a", "b", 0), ("c", "d", 1), ("e", "f", 0))]
    assert check_floor((set("abcdef"), rows, {})) == (3, True)
    print("propagation h then q, three-class shared slot checked")


HALF = F(1, 2)
DELTAS = (HALF, F(1, 5), F(1, 8), F(1, 13))
NIL = (0, 0)


def jump():
    jumps = []
    for length in (HALF, F(1), F(2)):
        rows = [(HALF, {"a": scale(length, E1)}, {"f": scale(2, E0), "b": E1, "c": E2}),
                (HALF, {"d": E1, "g": E2}, {"b": ZERO})]
        local_sources(rows, 5)
        expected = min(length**2/2, F(1, 4))
        assert check_floor(diagonal_instance(rows)) == (expected, True)
        assert gram(rows[0], 2) == ((F(2, 3), 0, 0), (0, F(1, 6), 0), (0, 0, F(1, 6)))
        inactive = dict(a=NIL, f=scale(2, U), b=NIL, c=V, d=U, g=V)
        active = dict(a=scale(length, V), f=scale(2, U), b=V, c=NIL, d=U, g=V)
        assert loss(rows, [(E0, E2), (E1, E2)], inactive) == (length**2/2, F(1, 6))
        assert loss(rows, [(E0, E1), (E1, ZERO)], active) == (F(1, 4), F(1, 6))
        swapped = [(mass, b, a) for mass, a, b in rows]
        local_sources(swapped, 5)
        assert check_floor(diagonal_instance(swapped)) == (F(1, 6), False)
        for t in DELTAS:
            matrices = [(E0, scale(1/t, E1)), (E1, E2)]
            words = dict(active, a=scale(length*t, V), b=scale(t, V))
            losses = loss(rows, matrices, words)
            assert losses == (0, F(1, 6)+t*t/2)
            assert loss(swapped, matrices, words) == losses[::-1]
        jumps.append(str(expected))
    print("at 1/6 the jumps for L = 1/2, 1, 2 are", ", ".join(jumps))
    print("swapped tasks, B = 0 gives unattained first infimum 1/6")


def boundaries():
    rows = [(HALF, {"a": E1}, {"b": ZERO, "c": E1, "f": E2}),
            (HALF, {"d": E2}, {"b": E1})]
    local_sources(rows, 4)
    assert check_floor(diagonal_instance(rows)) is None
    for t in DELTAS:
        words = dict(a=U, b=scale(t, V), c=U, f=V, d=U)
        assert loss(rows, [(E1, E2), (E2, scale(1/t, E1))], words) == (0, t*t/6)

    rows = [(HALF, {"a": E1}, {"f": scale(2, E0), "b": E1, "c": E2}),
            (HALF, {"d": E0}, {"c": E2})]
    local_sources(rows, 4)
    assert check_floor(diagonal_instance(rows)) == (0, False)
    for t in DELTAS:
        n = 1+t*t
        words = dict(a=scale(1/n, V), f=scale(2, U), b=scale(1/n, V), c=scale(t/n, V), d=U)
        matrices = [(E0, add(E1, scale(t, E2))), (E0, scale(n/t, E2))]
        assert loss(rows, matrices, words) == (t*t/(2*n), F(1, 6))
        words = dict(words, a=V, b=V, c=scale(t, V))
        assert loss(rows, [(E0, E1), (E0, scale(1/t, E2))], words) == (0, F(1, 6)+t*t/6)

    # The small row now meets the same large class twice, outside the theorem.
    rows = [(HALF, {"a": E1, "c": E2}, {"b": E1}),
            (HALF, {"a": E1}, {"b": E2})]
    local_sources(rows, 2)
    assert check_floor(diagonal_instance(rows)) == (0, True)  # invalid extrapolation
    for t in DELTAS:
        words = dict(a=(1, t), b=U, c=V)
        matrices = [(E1, E2), (E2, scale(1/t, add(E1, scale(-1, E2))))]
        assert loss(rows, matrices, words) == (t*t/4, 0)
    print("infeasible zero, unattained first infimum zero at B = 1/6, graph failure reproduced")


def interior():
    rows = [(HALF, {"f": scale(2, E0), "+": add(E1, E2), "-": (0, 1, -1), "g": E2},
             {"b": scale(HALF, E1)}),
            (F(1, 4), {"+": E0}, {"h+": E1}),
            (F(1, 4), {"-": E0}, {"h-": E1})]
    local_sources(rows, 6, {"b": 1, "h+": 3, "h-": 4})
    assert gram(rows[0], 1) == ((HALF, 0, 0), (0, F(1, 4), 0), (0, 0, F(3, 8)))
    assert gram(rows[0], 2) == ((0, 0, 0), (0, F(1, 8), 0), (0, 0, 0))
    points = {}
    for x, y in product(range(7), range(-6, 7)):
        if x == abs(y):
            continue
        n = x*x + y*y
        p = F(x*x, n)
        words = {"f": scale(2, U), "+": (0, F(x+y, n)), "-": (0, F(x-y, n)),
                 "g": (0, F(y, n)), "b": (0, F(x, 2*n)), "h+": U, "h-": U}
        matrices = [(E0, (0, x, y)), (E1, scale(F(n, x+y), E0)), (E1, scale(F(n, x-y), E0))]
        points[p] = loss(rows, matrices, words)
        assert points[p] == ((2+p)/8, (1-p)/8)
    assert HALF not in points and 0 in points and 1 in points
    # Two varying classes can avoid the two forbidden traces on the same sum.
    pair = add(points[F(1, 5)], points[F(4, 5)])
    assert scale(HALF, pair) == (F(5, 16), F(1, 16))
    for t in DELTAS:
        words = {"f": scale(2, U), "+": V, "-": (0, t), "g": (0, HALF),
                 "b": (0, F(1, 4)), "h+": U, "h-": U}
        matrices = [(E0, (0, 1, 1)), (E1, E0), (E1, scale(1/t, E0))]
        assert loss(rows, matrices, words) == (F(5, 16)+t*t/4, F(1, 16))
    # Delete the last small row and allow the killed slot to become inactive.
    rows = [rows[0], (HALF, rows[1][1], rows[1][2])]
    local_sources(rows, 4, {"b": 1, "h+": 3})
    words["-"] = NIL
    assert loss(rows, matrices[:2], words) == (F(5, 16), F(1, 16))
    print("price one,", len(points), "exact traces, B = 1/16 attained after removing one small row")


def determinant(a, b):
    return a[0]*b[1]-a[1]*b[0]


def trace_checks():
    # Interior cone at 1 for diag(0,1,2). Two hyperplanes cover the level.
    for x, y, z in product(range(-2, 3), repeat=3):
        assert (y*y+2*z*z) - (x*x+y*y+z*z) == (z-x)*(z+x)

    # Two-plane trace range from 1 to 3. Check both path certificates to Z.
    x, y, z = (E0, E1), (E1, E2), ((1, 1, 1), (1, 2, 4))
    constraints = ((1, 2, 3), (1, -1, 1))
    for start, order, endpoint in ((x, (0, 1, 2), 1), (y, (1, 2, 0), 3)):
        d, e, a = [tuple(col[i] for col in z) for i in order]
        assert determinant(a, add(scale(a[0], d), scale(a[1], e)))
        for v in constraints:
            assert determinant(tuple(dot(v, col) for col in start), tuple(dot(v, col) for col in z))
        for j in range(13):
            t = F(j, 12)
            p, q = [add(scale(1-t, old), scale(t, new)) for old, new in zip(start, z, strict=True)]
            normal = tuple(determinant((p[i], p[l]), (q[i], q[l])) for i, l in ((1, 2), (2, 0), (0, 1)))
            assert dot(normal, normal) and not dot(p, normal) and not dot(q, normal)
            assert all(dot(v, p) or dot(v, q) for v in constraints)
            gain = 3-(normal[1]**2+2*normal[2]**2)/dot(normal, normal)
            assert 1 <= gain <= 3 and (j or gain == endpoint)
    print("rank-two cone with a null coordinate, two full-rank frame segments checked")


if __name__ == "__main__":
    families()
    jump()
    boundaries()
    interior()
    trace_checks()

