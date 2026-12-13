"""Compare two entire finite stopped-transcript distributions exactly.

The dense experiment integrates independent continuous row marks over all
atoms. The addressed experiment enumerates ordered geometric gaps and fresh
uniforms conditional on the intervals at which a proposal is first installed.
Its rational inclusion probabilities exercise the sampling lemma independently
of score arithmetic, which is covered by check_geometry.py and the proof.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod
import json


# The probabilities are specified independently on each of two heads.
# Each row's probabilities rise along the three levels of its head.
NUMERATORS = (
    ((5, 6, 1), (7, 8, 2), (10, 12, 4)),
    ((1, 2, 3), (2, 3, 7), (3, 4, 11)),
)
PROB = tuple(
    tuple(tuple(Fraction(x, 16) for x in rows) for rows in head)
    for head in NUMERATORS
)
HEADS, LEVELS, ROWS = len(PROB), len(PROB[0]), len(PROB[0][0])
SPANS = ((1, 0), (2,))
CAP = (
    ((Fraction(1, 2), Fraction(1, 4)),
     (Fraction(1, 2), Fraction(1, 4)),
     (Fraction(1), Fraction(1, 4))),
    ((Fraction(1, 4), Fraction(1, 4)),
     (Fraction(1, 4), Fraction(1, 2)),
     (Fraction(1, 4), Fraction(1))),
)
INITIAL_CUTS = tuple(Fraction(0) for _ in SPANS)
INITIAL_HEADS = tuple(range(HEADS))


@cache
def atoms(row, lower, upper):
    """Integrate a uniform on (lower,upper] over all relevant cutpoints."""
    assert lower < upper
    span = next(s for s, rows in enumerate(SPANS) if row in rows)
    critical = {lower, upper}
    for h in range(HEADS):
        for j in range(LEVELS):
            for cut in (PROB[h][j][row], CAP[h][j][span]):
                if lower < cut < upper:
                    critical.add(cut)
    points = sorted(critical)
    return tuple(
        ((a + b) / 2, (b - a) / (upper - lower))
        for a, b in zip(points, points[1:])
    )


def raise_cutoffs(old, active, j):
    return tuple(
        max(old[s], max(CAP[h][j][s] for h in active))
        for s in range(len(SPANS))
    )


def record(j, active, marks, added):
    hits = []
    continuing = []
    for h in range(HEADS):
        if h not in active:
            hits.append(None)
            continue
        selected = tuple(i for i, u in enumerate(marks)
                         if u is not None and u <= PROB[h][j][i])
        hits.append(selected)
        if h == 0:
            stop = 0 in selected
        else:
            stop = 2 in selected and 0 not in selected
        if j + 1 < LEVELS and not stop:
            continuing.append(h)
    return (tuple(sorted(added)), tuple(hits)), tuple(continuing)


def full_tape_law():
    result = Counter()
    whole_rows = [atoms(i, Fraction(0), Fraction(1)) for i in range(ROWS)]
    for row_atoms in product(*whole_rows):
        marks, masses = zip(*row_atoms)
        old = INITIAL_CUTS
        active = INITIAL_HEADS
        transcript = []
        for j in range(LEVELS):
            new = raise_cutoffs(old, active, j)
            added = [i for s, rows in enumerate(SPANS) for i in rows
                     if old[s] < marks[i] <= new[s]]
            step, active = record(j, active, marks, added)
            transcript.append(step)
            old = new
            if not active:
                break
        result[tuple(transcript)] += prod(masses)
    return result


def gap_patterns(survivors, chance):
    """All distinct ordered-gaps outcomes and their rational probabilities."""
    if not survivors or chance == 0:
        yield (), Fraction(1)
        return
    if chance == 1:
        yield survivors, Fraction(1)
        return
    miss = 1 - chance
    yield (), miss ** len(survivors)
    for gap, row in enumerate(survivors):
        for later, mass in gap_patterns(survivors[gap + 1:], chance):
            yield (row,) + later, miss**gap * chance * mass


def install_span(s, lower, upper, marks):
    if lower == upper:
        yield marks, (), Fraction(1)
        return
    survivors = tuple(i for i in SPANS[s] if marks[i] is None)
    chance = (upper - lower) / (1 - lower)
    for new, pattern_mass in gap_patterns(survivors, chance):
        for new_atoms in product(*(atoms(i, lower, upper) for i in new)):
            updated = list(marks)
            for row, (u, _) in zip(new, new_atoms):
                updated[row] = u
            mark_mass = prod(mass for _, mass in new_atoms)
            yield tuple(updated), new, pattern_mass * mark_mass


def install_all(s, old, new, marks):
    if s == len(SPANS):
        yield marks, (), Fraction(1)
        return
    for mid, first, prob in install_span(s, old[s], new[s], marks):
        for final, later, conditional in install_all(s + 1, old, new, mid):
            yield final, first + later, prob * conditional


def addressed_law():
    result = Counter()

    def visit(j, active, old, marks, transcript, mass):
        new = raise_cutoffs(old, active, j)
        for updated, added, prob in install_all(0, old, new, marks):
            step, continuing = record(j, active, updated, added)
            extended = transcript + (step,)
            if continuing:
                visit(j + 1, continuing, new, updated, extended, mass * prob)
            else:
                result[extended] += mass * prob

    visit(0, INITIAL_HEADS, INITIAL_CUTS, (None,) * ROWS, (), Fraction(1))
    return result


def check():
    for h, head in enumerate(PROB):
        for j, probabilities in enumerate(head):
            for s, group in enumerate(SPANS):
                for i in group:
                    p, c = probabilities[i], CAP[h][j][s]
                    assert p <= c <= 3 * p + Fraction(1, 4)
                    if j:
                        assert head[j - 1][i] <= p and CAP[h][j - 1][s] <= c
    complete, addressed = full_tape_law(), addressed_law()
    assert complete == addressed
    assert sum(complete.values()) == 1
    ep = ez = Fraction(0)
    stops = Counter()
    for transcript, mass in complete.items():
        proposals, true_union = set(), set()
        seen = [set() for _ in range(HEADS)]
        reached = [0] * HEADS
        for added, hits in transcript:
            assert not proposals.intersection(added)
            proposals.update(added)
            for h, rows in enumerate(hits):
                if rows is not None:
                    assert seen[h] <= set(rows) <= proposals
                    seen[h].update(rows)
                    true_union.update(rows)
                    reached[h] += 1
        ep += len(proposals) * mass
        ez += len(true_union) * mass
        stops[tuple(reached)] += mass
    assert len(stops) == LEVELS**HEADS and ep > ez
    entries = sorted((json.dumps(t, separators=(",", ":")), str(p))
                     for t, p in complete.items())
    checksum = sha256(json.dumps(entries, separators=(",", ":")).encode()).hexdigest()
    return {
        "heads": HEADS,
        "levels": LEVELS,
        "rows": ROWS,
        "complete_transcripts": len(complete),
        "different_stop_depth_pairs": len(stops),
        "distinct_proposals_expectation": str(ep),
        "distinct_returned_rows_expectation": str(ez),
        "total_mass": str(sum(complete.values())),
        "joint_law_sha256": checksum,
    }


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
