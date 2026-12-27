"""Build Lean from a fresh copy and replay its answers against every integer world in small boxes."""

import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def bounds(tile):
    return [*tile["price"], *tile["cost"]]


def fixtures():
    named = json.loads((ROOT / "fixtures.json").read_text())
    intervals = [(0, 0), (0, 1), (1, 1)]
    tiles = [
        {"price": [p0, p1], "cost": [c0, c1]}
        for p0, p1, c0, c1 in itertools.product(intervals, repeat=4)
    ]
    exhaustive = []
    for size in (1, 2):
        for i, grid in enumerate(itertools.product(tiles, repeat=size)):
            exhaustive.append({"name": f"binary-{size}-{i}", "tiles": grid, "through": size + 1})
    return named, exhaustive


def scores(world, choices):
    prices = [sum(world[4 * i + bit] for i, bit in enumerate(bits)) for bits in choices]
    costs = [sum(world[4 * i + 2 + bit] for i, bit in enumerate(bits)) for bits in choices]
    return prices, costs


def direct_reply(prices, costs, budget):
    return min((m for m, cost in enumerate(costs) if cost <= budget),
               key=lambda m: (prices[m], m), default=None)


def reference(fixture):
    """Enumerate independent scalar values, all masks, and every relevant budget."""
    tiles = fixture["tiles"]
    cells = [cell for tile in tiles for cell in bounds(tile)]
    domains = [range(lo, hi + 1) for lo, hi in cells]
    through = fixture["through"]
    masks = range(1 << len(tiles))
    choices = [[(mask >> i) & 1 for i in range(len(tiles))] for mask in masks]
    low = scores([lo for lo, _ in cells], choices)
    high = scores([hi for _, hi in cells], choices)
    if through < max(high[1]):
        raise ValueError(f"{fixture['name']} omits the largest relevant budget")

    observed = [set() for _ in range(through + 1)]
    quotes = [set() for _ in range(through + 1)]
    sequences = set()
    possible = set()
    dominators = {(x, m) for x in masks for m in masks if x != m}
    worlds = 0
    for world in itertools.product(*domains):
        worlds += 1
        prices, costs = scores(world, choices)
        answers = [direct_reply(prices, costs, budget) for budget in range(through + 1)]
        for budget, answer in enumerate(answers):
            observed[budget].add(answer)
            quotes[budget].add(prices[answer] if answer is not None else None)
        sequence = tuple(dict.fromkeys(answer for answer in answers if answer is not None))
        possible.update(sequence)
        sequences.add(sequence)
        dominators = {(x, m) for x, m in dominators
                      if costs[x] <= costs[m] and (prices[x], x) < (prices[m], m)}

    # A common list, if present, must have the order of its thresholds in the all-low world.
    order = sorted(possible, key=lambda m: (low[1][m], low[0][m], m))
    stable = len(sequences) == 1
    if stable and sequences != {tuple(order)}:
        raise ValueError(f"{fixture['name']} has inconsistent all-low threshold order")

    favored = []
    for mask, bits in enumerate(choices):
        world = [lo if i % 2 == bits[i // 4] else hi for i, (lo, hi) in enumerate(cells)]
        price, cost = scores(world, choices)
        favored.append(direct_reply(price, cost, cost[mask]))
    if {m for m in masks if favored[m] == m} != possible:
        raise ValueError(f"{fixture['name']} has inconsistent favorable-corner answers")

    queries = []
    for budget, outcomes in enumerate(observed):
        fixed = list(outcomes) if len(outcomes) == 1 and None not in outcomes else []
        bands = [m for m in order if low[1][m] <= budget < high[1][m]] if stable else None
        if stable and bool(bands) != (len(outcomes) > 1):
            raise ValueError(f"{fixture['name']} has an incorrect variable-budget prediction at {budget}")
        # Recover both extreme prices from the whole feasible-world census.
        # None is above every integer, so any infeasible world gives an open upper end.
        values = quotes[budget]
        low_price = min(values - {None}, default=None)
        high_price = None if None in values else max(values)
        if tiles and all(lo < hi for lo, hi in tiles[-1]["price"]):
            if len(values) == 1 and None not in values:
                raise ValueError("Positive width on both options cannot force a finite quote")
        queries.append({"low": direct_reply(*low, budget), "high": direct_reply(*high, budget),
                        "lowQuote": low_price, "highQuote": high_price,
                        "fixed": fixed, "infeasible": outcomes == {None}, "bands": bands})

    return ({"name": fixture["name"], "possible": sorted(possible), "order": order,
             "stable": stable, "dominance": [list(pair) for pair in sorted(dominators)],
             "favorable": favored, "queries": queries}, worlds)


def audit(lines):
    requested = [line.removeprefix("#print axioms ") for line in
                 (ROOT / "Audit.lean").read_text().splitlines() if line.startswith("#print axioms ")]
    reported = []
    for line in lines.splitlines():
        match = re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*?)\])", line)
        if not match:
            raise ValueError(f"Unexpected axiom-audit output {line!r}")
        reported.append(match[1])
        used = set(match[2].split(", ")) if match[2] else set()
        if used - AXIOMS:
            raise ValueError(f"{match[1]} relies on unexpected axioms {used - AXIOMS}")
    if not requested or reported != requested or len(set(reported)) != len(reported):
        raise ValueError("The audited declarations do not match Audit.lean")
    return len(reported)


def verify_cases(lean, work, env):
    named, exhaustive = fixtures()
    world_count = 0
    query_count = 0
    budget_decisions = 0
    stable_count = 0
    all_cases = [*named, *exhaustive]
    # Chunk the replay to bound peak JSON memory in the Lean interpreter.
    for offset in range(0, len(all_cases), 400):
        chunk = all_cases[offset:offset + 400]
        (work / "inputs.json").write_text(json.dumps(chunk, separators=(",", ":")))
        subprocess.run([*lean, "--run", "Replay.lean", "inputs.json", "output.json"],
                       cwd=work, env=env, check=True)
        actual = json.loads((work / "output.json").read_text())
        if len(actual) != len(chunk):
            raise ValueError("Lean returned the wrong number of rectangle fixtures")
        for fixture, result in zip(chunk, actual):
            expected, worlds = reference(fixture)
            if result != expected:
                fields = {k: [expected[k], result.get(k)] for k in expected
                          if expected[k] != result.get(k)}
                raise ValueError(f"{fixture['name']} differs (Python, Lean) {fields}")
            world_count += worlds
            query_count += len(result["queries"])
            budget_decisions += worlds * len(result["queries"])
            stable_count += result["stable"]
            if offset == 0 and fixture in named:
                print(f"{fixture['name']}  worlds={worlds}  possible={result['possible']}"
                      f"  stable={result['stable']}", flush=True)
    print(f"Matched {len(named)} named and {len(exhaustive)} exhaustive boxes, {world_count} worlds, "
          f"{query_count} box budgets and {budget_decisions} realized budget decisions.")
    print(f"{stable_count} boxes had a common full list. "
          f"{len(all_cases) - stable_count} had multiple winning sequences.")


def main():
    env = dict(os.environ, LEAN_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="pr22-rectangles-") as temp:
        work = Path(temp)
        shutil.copytree(ROOT / "LossRectangles", work / "LossRectangles")
        for filename in ("lean-toolchain", "lakefile.toml", "LossRectangles.lean", "Challenge.lean",
                         "Audit.lean", "Replay.lean"):
            shutil.copy2(ROOT / filename, work / filename)
        version = subprocess.check_output(["lean", "--version"], cwd=work, env=env, text=True).strip()
        if not version.startswith("Lean (version 4.36.0,"):
            raise RuntimeError(f"Expected Lean 4.36.0, found {version}")
        print(version, flush=True)
        subprocess.run(["lake", "--wfail", "build", "LossRectangles"], cwd=work, env=env, check=True)
        lean = ["lake", "env", "lean", "-DwarningAsError=true"]
        subprocess.run([*lean, "Challenge.lean"], cwd=work, env=env, check=True)
        print("Challenge statements and boundary cases checked.", flush=True)
        output = subprocess.check_output([*lean, "Audit.lean"], cwd=work, env=env, text=True)
        print(output, end="")
        print(f"Checked {audit(output)} axiom reports.", flush=True)
        verify_cases(lean, work, env)


if __name__ == "__main__":
    main()
