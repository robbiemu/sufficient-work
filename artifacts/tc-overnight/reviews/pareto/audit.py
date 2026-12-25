"""Independent exact checks on a small finite alphabet and five stress cases."""
from ast import literal_eval
from fractions import Fraction
from itertools import product
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Assertions must stay enabled")
source = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent
sys.path.insert(0, str(source.parent))
import frontier as py


def lean_replay():
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, LEAN_PATH=tmp, LEAN_NUM_THREADS="1")

        def run(cwd, *args):
            return subprocess.check_output(args, cwd=cwd, env=env, text=True)

        assert run(source, "lean", "-V").strip() == "4.36.0"
        args = ("lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false")
        (Path(tmp) / "SharedPareto").mkdir()
        for part in ("Challenge", "Prune", "Frontier", "Proof", "Examples"):
            name = "SharedPareto/" + part
            run(source, *args, "-o", Path(tmp) / (name + ".olean"), name + ".lean")
        out = run(here, *args, "-o", Path(tmp) / "Extras.olean", "--run", "Extras.lean")
        print(run(here, "leanchecker", "--verbose", "Extras"), end="")
        reports = out.splitlines()
        assert reports[0].endswith("budget_iff' depends on axioms: [propext, Quot.sound]")
        print(reports[0])
        return reports[1:]


def up_to_two(strings):
    return [list(v) for n in range(3) for v in product(strings, repeat=n)]


def oracle(rows):
    # Keep every witness. No partial-sum pruning and no tie policy.
    totals = {}
    for w in product(*(range(len(row)) for row in rows)):
        totals[w] = tuple(sum(row[i][j] for row, i in zip(rows, w)) for j in range(2))
    costs = set(totals.values())
    best = sorted(((x, y) for x, y in costs
                   if not any((u < x and v <= y) or (u <= x and v < y) for u, v in costs)),
                  key=lambda pair: pair[1])
    return totals, best


limits = [-1, 0, Fraction(1, 2), 1, 2, Fraction(5, 2), 3, 4, 5, 6, 2**70+1, 2**71+3]
tests = [lambda y, q=q: y <= q for q in limits] + [lambda y: True, lambda y: False, lambda y: y < 3]
small = up_to_two(up_to_two(list(product(range(2), repeat=2))))
records = lean_replay()
assert len(records) == len(small) + 5 == 468
binary = mismatches = comparisons = 0
for i, record in enumerate(records):
    table, points, *answers = map(literal_eval, record.split("\t"))
    if i < len(small):
        assert table == small[i]
    totals, best = oracle(table)

    def check(p):
        x, (y, w) = p
        assert totals[tuple(w)] == (x, y)
        return x, y

    assert [check(p) for p in points] == best
    assert len(answers) == len(tests)
    for result, fits in zip(answers, tests):
        target = min((xy for xy in totals.values() if fits(xy[1])), default=None)
        assert (None if result is None else check(result)) == target
        assert result is None or result in points

    if not table or any(len(row) != 2 for row in table):
        continue
    binary += 1
    states, _ = py.deterministic(*py.reduce_choices(table))
    assert [(x, y) for y, x, mask in states] == best
    for (y, x, mask), (_, (_, w)) in zip(states, points):
        assert 0 <= mask < 2**len(table)
        witness = tuple((mask >> k) & 1 for k in range(len(table)))
        assert totals[witness] == (x, y)
        comparisons += 1
        mismatches += tuple(w) != witness
        if table == [[(0, 0), (0, 0)]]:
            assert w == [1] and mask == 0
    for q, target in zip(limits, answers):
        result = py.at(states, q)
        if result is None:
            assert target is None
        else:
            loss, ((mask, prob),) = result
            witness = tuple((mask >> k) & 1 for k in range(len(table)))
            assert prob == 1 and (loss, totals[witness][1]) == totals[witness] == check(target)
print(f"Lean: {len(records)} exact staircases and {len(records)*len(tests)} exact queries matched.")
print(f"Python: {binary} binary staircases and {binary*len(limits)} rational queries matched.")
print(f"Valid witness differences across implementations: {mismatches} of {comparisons} pairs.")
