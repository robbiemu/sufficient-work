# Fixed-panel recall pilot · independent local review

**Verdict.** The sharp bound holds for two fixed orders and a fresh uniform permutation independent of the panel. Among 64-row panels with fewer than 12 shared top-16 IDs, the largest approval probability is **1189/25662** at one allowed crossing. The same panel gives **231263/2360904** at two. These fractions straddle 5%. The [registered rule](../../plans/training.md) uses the first cutoff.

## Correspondence and proof

**Accuracy.** Express each ID by its position in the full ranking after ties. [Panel](../../t/pilot/Pilot/Panel.lean) represents every head permutation by keeping the first 16 ranks and sorting the remaining 48. Exactly as many outsiders win as insiders miss. The [archived](../../t/theory/pilot_rank.md) word with 27 trailing outsiders has only 48 rows and 32 outsiders. The [correction](../../t/theory/pilot-rank-revised.md) changes just that exponent plus a correction notice. The saved [Python construction](../../t/theory/pilot_rank.py) already uses 64 − 16 − 5 = 43. [Pilot.Examples.four_blocks](../../t/pilot/Pilot/Examples.lean) gives insider ranks 0–10 and 16–20, outsider ranks 11–15 and 21–63.

| Lean declarations | What the statements establish |
| --- | --- |
| [Pilot.sharp](../../t/pilot/Pilot/Sharp.lean) | For a feasible lower bound h on misses, mark h losers and h winners before sampling. Their sampled counts X and Y satisfy XY ≤ area ≤ crossings on sorted outsiders. Every statistic between those bounds has the same worst lower tail. One four-block order with exactly h misses attains equality for all sample sizes and cutoffs. |
| [Pilot.calibrated](../../t/pilot/Pilot/Calibration.lean) | For at least h misses, the count passing the observed lower-tail test times the risk denominator is at most the risk numerator times the total count. This includes jumps and an empty pass set. Probability requires a positive denominator and feasible samples. Recall also needs positive k. |
| [Pilot.shuffle_law](../../t/pilot/Pilot/Shuffle.lean) | For disjoint duplicate-free lists and feasible sizes, each pair of canonical subsets occurs equally often. `shuffle_counts` proves positive multiplicity and transfers the pair count to unsorted prefixes. The area itself requires rank-sorted outsiders. |
| [Pilot.Registered.gate, risk, attained, shuffle_risk, shuffle_attained](../../t/pilot/Pilot/Registered.lean) | Fewer than 12 hits means at least five misses. With rank-sorted outsiders the area test is equivalent to at most one reversed pair. The subset and shuffle theorems bound and attain the stated risk. At two the shuffle witness exceeds 5%. The exact second fraction follows from the subset equality and common multiplicity. |

**Correctness.** Clean serial Lake builds with warnings as errors and all 18 kernel replays matched [verification.txt](../../t/pilot/verification.txt). All 83 public theorem reports used at most `propext`, `Classical.choice` and `Quot.sound`. No proof holes, custom axioms or native decisions were found. The [saved theory replay](../../t/theory/pilot_rank.txt) also matched.

**Elegance.** The single rectangle argument explains both statistics. The explicit relabeling proof is longer but discharges the dependence concern about one shared shuffle. With full order IOIO, picking one of each type exposes the only reversal in one of four subset pairs. Each pair occurs six times among 24 shuffles. At higher cutoffs the two statistics can differ. OIOI has area two and three reversed pairs.

## Independent executable checks

[check.py](check.py) counts reversals directly. When the next chosen row is an insider, add the number of previously chosen outsiders. Keep counts 0, 1, 2 and at least 3. This gives 10,161,049,974,090,048 passing subset pairs at one and 21,482,017,224,540,048 at two out of 219,304,343,511,437,184. The calculation uses neither hypergeometric weights nor a rectangle recurrence.

For finite scores [night_metrics.py](../../t/night_metrics.py) gives smaller IDs priority on ties. It takes the first 10 and 22 by stratum from one permutation and counts all 220 cross comparisons. Independent stable rankings, priority sorting and cuts in the merged sample agreed on all 36 marked-count combinations with ties. On the [sealed audit](../../t/authorization.json), the saved scores reproduced all 26 rectangle decisions and recall labels, including 13 approvals and zero false approvals. No final outcomes were used.

Two limits matter.

- On each of the 57 saved permutations, choosing the panel *after* the draw can give identical sampled keys and zero crossings with 16, 12 or 11 hits. Thus a saved permutation alone cannot demonstrate randomization. Even under uniform sampling, all approvals on a fixed bad panel are wrong.
- With one missed insider and two winning outsiders sampled, both outsiders win equal scores by ID. Lowering just one pilot score from 1 to its adjacent smaller float flips rejection to approval. [The live caller](../../t/night_deploy.py) checks finite values and compares observed rankings with the canonical restrictions. These checks cannot establish consistency for every possible batch. Lean begins at fixed ranks.

In the [project's framing of LESSER §6 and T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md), this gives a randomized recall diagnostic after head scoring and before selection. With pilot reuse, approval uses 32 full candidate evaluations and fallback uses 64, plus query and head work. Individual deterministic cutoff decisions, full ranking, update direction, training benefit, simultaneous risk and elapsed savings remain outside the result. No live model run, timing comparison or randomness audit was performed.

## Reproduction

Base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. [Input pins](inputs.sha256) include the [bundle manifest](../../t/pilot/SHA256SUMS) and the seal containing the audit file digests. From `artifacts/tc-overnight`, use Bash or zsh with Lean 4.36.0 at `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`, its Lake and leanchecker on PATH. This replay used Python 3.11.15. The first transcript line includes the Lean build platform.

```sh
set -e -o pipefail
export LEAN_NUM_THREADS=1
(cd reviews/pilot-lean && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c reviews/pilot-lean/inputs.sha256
(cd t/pilot && shasum -a 256 -c SHA256SUMS && python3.11 -B verify.py | diff -u verification.txt -)
(cd t/theory && python3.11 -B pilot_rank.py | diff -u pilot_rank.txt -)
python3.11 -B reviews/pilot-lean/check.py | diff -u reviews/pilot-lean/check.txt -
```

All three comparisons gave empty diffs. The [independent output](check.txt) records the exact counts.
