"""Independent exact stopped-law check with asynchronously requested heads."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod


# All true and cap thresholds below are in sixteenths. A complete continuous
# uniform lies in atom r if (r-1)/16 < U <= r/16. Thus each atom has mass 1/16.
SIZE = 16
ROWS = 3
SPANS = ((2, 0), (1,))
PROB = (
    ((5, 1, 2), (7, 3, 6), (13, 12, 9)),
    ((1, 4, 2), (3, 8, 3), (7, 15, 8)),
    ((4, 2, 3), (5, 6, 7), (9, 10, 14)),
)
CAP = (
    ((8, 4), (8, 4), (16, 16)),
    ((4, 4), (4, 8), (8, 16)),
    ((4, 4), (8, 8), (16, 16)),
)


def selected(rows):
    return sum(1 << i for i in rows)


def next_head(trace):
    """Read only the reached head and its true hits, never the proposals."""
    step = len(trace)
    if step == 0:
        return 0
    first_hits = trace[0][1]
    if step == 1:
        return 1 if first_hits & 1 else 2
    second_head, second_hits, _ = trace[1]
    if step == 2:
        return second_head if second_hits & 2 else 0
    if step == 3:
        return 3 - second_head if trace[2][1] else None
    if step == 4:
        return 0 if first_hits and not (trace[3][1] & 4) else second_head
    if step == 5 and trace[4][1] & 1:
        if sum(h == 0 for h, _, _ in trace) < 3:
            return 0
    return None


def thresholds(head, trace, old):
    level = sum(h == head for h, _, _ in trace)
    return level, tuple(map(max, old, CAP[head][level]))


def reported(head, level, marks):
    return selected(i for i, atom in enumerate(marks)
                    if atom and atom <= PROB[head][level][i])


def full_tape(marks):
    cuts = (0, 0)
    trace = ()
    while (h := next_head(trace)) is not None:
        j, new = thresholds(h, trace, cuts)
        entered = selected(i for s, rows in enumerate(SPANS) for i in rows
                           if cuts[s] < marks[i] <= new[s])
        trace += ((h, reported(h, j, marks), entered),)
        cuts = new
    return trace


def raise_span(rows, lower, upper, marks):
    """Sum the law of each subset, then integrate its local marks by atoms."""
    if lower == upper:
        yield marks, 0, Fraction(1)
        return
    survivors = tuple(i for i in rows if marks[i] == 0)
    chance = Fraction(upper-lower, SIZE-lower)
    for k in range(len(survivors) + 1):
        pattern_mass = chance**k * (1-chance)**(len(survivors)-k)
        if not pattern_mass:
            continue
        per_assignment = pattern_mass / (upper-lower)**k
        for new_rows in combinations(survivors, k):
            for atoms in product(range(lower+1, upper+1), repeat=k):
                new_marks = list(marks)
                for i, atom in zip(new_rows, atoms):
                    new_marks[i] = atom
                yield tuple(new_marks), selected(new_rows), per_assignment


def conditional_law():
    result = Counter()

    def visit(marks, old, trace, mass):
        h = next_head(trace)
        if h is None:
            result[trace] += mass
            return
        j, new = thresholds(h, trace, old)
        for middle, entered0, weight0 in raise_span(SPANS[0], old[0], new[0], marks):
            for final, entered1, weight1 in raise_span(SPANS[1], old[1], new[1], middle):
                step = (h, reported(h, j, final), entered0 | entered1)
                visit(final, new, trace + (step,), mass * weight0 * weight1)

    visit((0,) * ROWS, (0, 0), (), Fraction(1))
    return result


def check():
    reference = Counter()
    schedules = set()
    moments = Counter()
    witness = Counter()
    total_proposals = total_hits = 0
    q = Fraction(1, 4)
    u = Fraction(4, 3)
    pairs = [(h, j) for h in range(len(PROB)) for j in range(len(PROB[h]))]
    atoms = SIZE**ROWS
    for marks in product(range(1, SIZE+1), repeat=ROWS):
        trace = full_tape(marks)
        reference[trace] += 1
        schedules.add(tuple(h for h, _, _ in trace))
        cap_counts, true_counts = {}, {}
        for h, j in pairs:
            c = sum(marks[i] <= CAP[h][j][s]
                    for s, rows in enumerate(SPANS) for i in rows)
            x = reported(h, j, marks).bit_count()
            cap_counts[h, j], true_counts[h, j] = c, x
            moments[h, j] += u**(c-8*x)
        proposal_mask = union = 0
        depth = Counter()
        for h, hits, entered in trace:
            assert not (proposal_mask & entered)
            proposal_mask |= entered
            union |= hits
            depth[h] += 1
        p, z = proposal_mask.bit_count(), union.bit_count()
        total_proposals += p
        total_hits += z
        upper = sum(cap_counts[h, depth[h]-1] for h in depth)
        d = max(0, max(cap_counts[pair]-8*true_counts[pair] for pair in pairs))
        assert p <= upper <= 8*len(depth)*z + len(depth)*d
        if z == 0:
            witness[p] += 1

    conditional = conditional_law()
    assert all(Fraction(k, atoms) == conditional[t] for t, k in reference.items())
    assert set(reference) == set(conditional) and sum(conditional.values()) == 1
    for h, j in pairs:
        factors = []
        for s, rows in enumerate(SPANS):
            c = Fraction(CAP[h][j][s], SIZE)
            for i in rows:
                p = Fraction(PROB[h][j][i], SIZE)
                assert p <= c <= 3*p+q
                factors.append(1+c*(u-1)+p*(u**-7-u))
        assert moments[h, j]/atoms == prod(factors) <= (1+q/3)**ROWS
    assert max(witness) > 0
    return dict(dense_tape_atoms=atoms, stopped_traces=len(reference),
                head_schedules=len(schedules), full_tape_moments=len(moments),
                expected_proposals=str(Fraction(total_proposals, atoms)),
                expected_union=str(Fraction(total_hits, atoms)),
                max_proposals_with_no_true_hit=max(witness),
                zero_hit_atoms_at_max_proposals=witness[max(witness)])
