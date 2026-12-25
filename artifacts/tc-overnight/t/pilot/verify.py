"""Serial Lean verification and independent finite-population checks."""

from ast import literal_eval
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parent
REPLAY = SOURCE / "ReplayPilot.lean"
MODULES = (
    "Binomial", "Samples", "Hypergeometric", "Sum", "Law", "Panel", "Rectangle",
    "Witness", "Sharp", "Calibration", "Orders", "Pick", "Relabel", "Fibers",
    "Shuffle", "Registered", "Boundary", "Examples",
)
SMALL = ((0, 0, 0, 0), (2, 2, 0, 1), (2, 2, 1, 1), (2, 3, 1, 2),
         (3, 5, 2, 3), (4, 6, 2, 4))
NUMERIC = {(8, 24, 3, 5, 11): 1, (32, 96, 9, 17, 47): 8,
           **{(16, 48, h, 10, 22): 2 for h in range(17)}}


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def replay():
    with tempfile.TemporaryDirectory(prefix="pilot-rank-") as tmp:
        project = Path(tmp)
        env = dict(os.environ, LEAN_NUM_THREADS="1")
        env.pop("LEAN_PATH", None)
        (project / "Pilot").mkdir()
        for name in ("lakefile.toml", "lean-toolchain", REPLAY.name):
            shutil.copyfile(SOURCE / name, project / name)
        for name in MODULES:
            path = Path("Pilot") / (name + ".lean")
            shutil.copyfile(SOURCE / path, project / path)

        def run(*cmd):
            try:
                return subprocess.check_output(cmd, cwd=project, env=env, text=True,
                                               stderr=subprocess.STDOUT)
            except subprocess.CalledProcessError as error:
                print(error.output, end="")
                raise

        check(run("lean", "-V").strip() == "4.36.0" and
              run("lean", "-g").strip() == "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9",
              "Use Lean 4.36.0 and its matching Lake and leanchecker")
        print(run("lean", "--version"), end="")
        lake = ("lake", "--no-cache", "--wfail", "build")
        # In dependency order, at most one new Lean module in each Lake call.
        for name in MODULES:
            run(*lake, "+Pilot." + name)
        run(*lake)
        print(f"Clean serial Lake build checked {len(MODULES)} modules.")
        env["LEAN_PATH"] = str(project / ".lake/build/lib/lean")
        for name in MODULES:
            report = run("leanchecker", "--verbose", "Pilot." + name)
            check("replaying Pilot." + name in report.splitlines(), f"Missing replay of {name}")
            print(report, end="")
        return run("lean", "-j1", "-M512", "-DwarningAsError=true", "-DautoImplicit=false",
                   "--run", REPLAY.name).splitlines()


def axioms(lines):
    names = [line.split()[-1] for line in REPLAY.read_text().splitlines()
             if line.startswith("#print axioms ")]
    declarations = []
    for module in MODULES:
        text = (SOURCE / "Pilot" / (module + ".lean")).read_text()
        namespace = re.search(r"^namespace (\S+)", text, re.M).group(1)
        declarations.extend(namespace + "." + name for name in
                            re.findall(r"^(?:@\[simp\] )?theorem (\S+)", text, re.M))
    check(names == declarations and len(lines) >= len(names), "Incomplete axiom inventory")
    for name, report in zip(names, lines):
        print(report)
        if report == f"'{name}' does not depend on any axioms":
            continue
        marker = f"'{name}' depends on axioms: ["
        check(report.startswith(marker) and report.endswith("]"), report)
        allowed = {"propext", "Quot.sound", "Classical.choice"}
        check(set(report[len(marker):-1].split(", ")) <= allowed, report)
    print(f"Checked {len(names)} public theorem reports.")
    return lines[len(names):]


def scores(u, v):
    # Cut after each rank in the merged word, including insider positions.
    area = max((sum(x <= cut for x in v) * sum(x > cut for x in u)
                for cut in (*u, *v)), default=0)
    return area, sum(y < x for x in u for y in v)


def cdf(values, bound):
    return [sum(z <= a for z in values) for a in range(bound + 1)]


def check_small(records):
    panels = pilots = shuffles = tests = 0
    for k, m, s, t in SMALL:
        ranks = range(k + m)
        maxima = [[[0] * (s*t + 1) for _ in range(2)] for _ in range(min(k, m) + 1)]
        tails = {}
        for inside in combinations(ranks, k):
            key = (k, m, s, t, inside)
            outside = tuple(i for i in ranks if i not in inside)
            h = sum(o < k for o in outside)
            pairs = list(product(combinations(inside, s), combinations(outside, t)))
            expected = [scores(u, v) for u, v in pairs]
            panels += 1
            pilots += len(pairs)
            misses, actual, ac, pc, law = records.pop(("panel", key))
            check(h == misses and sorted(actual) == sorted(expected), f"Pilot scores at {key}")
            for j, curve in enumerate((ac, pc)):
                check(curve == cdf([z[j] for z in expected], s*t), f"CDF at {key}")
                for h0 in range(h+1):
                    maxima[h0][j] = list(map(max, maxima[h0][j], curve))
            check(tails.setdefault(h, law) == law, f"Inconsistent product law at {key}")
            if k + m <= 5:
                freq = Counter()
                crossings = []
                for order in permutations(ranks):
                    u = tuple(i for i in order if i in inside)[:s]
                    v = tuple(i for i in order if i in outside)[:t]
                    freq[tuple(sorted(u)), tuple(sorted(v))] += 1
                    crossings.append(scores(u, v)[1])
                shuffles += len(crossings)
                counts, approved = records.pop(("shuffle", key))
                check(len(freq) == len(pairs) and len(set(freq.values())) == 1 and
                      sorted(counts) == sorted(freq.values()) and approved == cdf(crossings, s*t),
                      f"Shuffle law at {key}")
        for h0, (am, pm) in enumerate(maxima):
            check(am == pm == tails[h0], f"Worst tail at {(k, m, s, t, h0)}")
            tests += len(am)
    print(f"Checked {panels} panel and design combinations, {pilots} pilot draws and {shuffles} shuffles.")
    print(f"Both CDF maxima matched at {tests} combinations of design, miss bound and cutoff.")


def word_count(word, s, t, a):
    """Count subsequences directly, discarding those exceeding the area cutoff."""
    ways = [[0] * (t+1) for _ in range(s+1)]
    ways[0][0] = 1
    for row in word:
        if row == "I":
            for i in range(s, 0, -1):
                for j in range(t+1):
                    ways[i][j] += ways[i-1][j]
        else:
            for i in range(s+1):
                for j in range(t, 0, -1):
                    if j * (s-i) <= a:
                        ways[i][j] += ways[i][j-1]
    return ways[s][t]


def check_numeric(records):
    count = 0
    for key, bound in NUMERIC.items():
        k, m, h, s, t = key
        w, tail = records.pop(("law", key))
        word = "I"*(k-h) + "O"*h + "I"*h + "O"*(m-h)
        check(len(word) == k + m and word.count("I") == k, f"Wrong full word at {key}")
        check(w == comb(k, s) * comb(m, t), f"Wrong total at {key}")
        check(tail == [word_count(word, s, t, a) for a in range(bound+1)],
              f"Wrong tail at {key}")
        count += len(tail)
        if k == 16 and h == 5:
            check([Fraction(v, w) for v in tail[1:]] ==
                  [Fraction(1189, 25662), Fraction(231263, 2360904)], "Wrong registered ratios")
            for a in (1, 2):
                print(f"N=64 h=5 a={a}   {tail[a]}/{w} = {Fraction(tail[a], w)}")
    print(f"Subsequence counts matched {count} tails on {len(NUMERIC)} larger parameter sets.")


def check_ties(records):
    # Head scores all equal. The full-score groups have IDs as their secondary key.
    score = [int(i < 11 or 16 <= i < 21) for i in range(64)]
    full = sorted(range(64), key=lambda i: (-score[i], i))
    for r in (0, 1, 2, 5):
        inside = [11, *range(8, -1, -1)]
        outside = [*range(42-r, 20, -1), *range(15+r, 15, -1)]
        pairs = sum((score[o], -o) > (score[i], -i) for o in outside for i in inside)
        u, v = [full.index(i) for i in inside], [full.index(i) for i in outside]
        check(records.pop(("tie", r)) == [u, v, scores(u, v)[0], pairs] and pairs == r,
              f"Tied scores with {r} reversals")
    print("Checked four 64-row tie fixtures with 0, 1, 2 and 5 reversed pairs.")


def main():
    records = {}
    for line in axioms(replay()):
        tag, *fields = line.split("\t")
        data = [literal_eval(field) for field in fields]
        if tag in ("panel", "shuffle"):
            key = (*data[:4], tuple(data[4]))
            values = data[5:]
        elif tag == "law":
            key, values = tuple(data[:5]), data[5:]
        elif tag == "tie":
            key, values = data[0], data[1:]
        else:
            raise RuntimeError(f"Unexpected record {tag}")
        check((tag, key) not in records, f"Duplicate {(tag, key)}")
        records[tag, key] = values
    check_small(records)
    check_numeric(records)
    check_ties(records)
    check(not records, "Unexpected extra results")


if __name__ == "__main__":
    main()
