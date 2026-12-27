# When shifted budget thresholds change a mask

Two completed mask-only services share an ordered list of distinct winner labels. The thresholds for winner `i` are `bᵢ` in the reference and `hᵢ` in the control. Each column is a strictly increasing list of nonnegative integer ticks. At budget `B` each service returns the last label whose threshold is at most `B`, or infeasibility if none qualifies. The labels may have any order. [Service contract](../../controls.md)

The replies differ exactly on the union of the half-open intervals `[min(bᵢ,hᵢ), max(bᵢ,hᵢ))`, including the first feasibility switch. To see this, start at the last switch. If both services reach it, they return its label and have passed every earlier threshold. If exactly one reaches it, the other returns an earlier distinct label or infeasibility. If both miss it, drop it and inspect the preceding switch. The proof also covers overlapping bands and the empty list.

For a marked switch with positive reference tick, query `bᵢ−1, bᵢ, bᵢ+1` in that order. Suppose every other band misses all three probes. An early control switch gives `true, false, false`, even for a one-tick advance. A control switch delayed by at least two ticks gives `false, true, true`. In a list of marks satisfying these conditions, the number of failed probe occurrences equals the number of marks plus the number of delayed marks. Repeated occurrences carry their multiplicity.

| Claim | Lean declaration in `ThresholdBands` |
| --- | --- |
| Last affordable label and the all-budget equivalence | [`reply`, `disagree_iff`](ThresholdBands/Replies.lean) |
| Three actual comparison flags at an isolated switch | [`early_flags`, `late_flags`](ThresholdBands.lean) |
| Total across a supplied list of marks | [`marked_count`](ThresholdBands.lean) |

Applying the theorem to a service trace requires complete curves with the stated label order, thresholds in the same ticks and the local isolation and displacement checks for each counted mark. Constructing the loss cells, solving for these winners and measuring service times have separate evidence.

## Boundary fixtures

The opposite-shifts fixture has bands `[2,5)` and `[10,13)`. At budget 2 the control returns mask 42 while the reference is infeasible. At 5 both return 42. The three probes around 5 contribute one failure and those around 10 contribute two. A third switch at tick 18 agrees on both services.

The overlapping fixture has bands `[2,5)` and `[3,7)`. Both bands contain budgets 3 and 4. Their union contains five failing budgets. At the probes around 3 the flags are all true because the first band also contains 2. A separate one-tick delay gives `false, true, false`. The zero-reference fixture shows the saturated predecessor querying budget zero twice. Repeating winner 9 on a second switch can hide its entire band from the reply comparison, witnessing the role of distinct labels.

## Verify this edition

With the pinned Lean 4.36.0 toolchain and Python 3 on `PATH`, run from the repository root

```sh
cd artifacts/pr22-cost/thresholds/lean
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The verifier copies the package into a fresh temporary directory, builds with one Lean thread and fatal warnings, and typechecks a separate challenge spelling out the inclusive lookup, strict orders, distinct labels and two-tick probe statement. All four audited declarations use only `propext`, `Classical.choice` and `Quot.sound`. [Challenge](Challenge.lean), [axiom audit](Audit.lean) and [captured output](verified.txt)

Lean emits both replies, the band labels at each budget, every switch's three flags and the marked count. Python selects the maximum affordable threshold in each column independently and tests band membership by comparing the two affordability decisions. The comparison covers seven fixtures, 55 budget rows and 30 probe flags. The manifest identifies the first edition. [Fixtures](fixtures.json), [Lean replay](Replay.lean), [Python verifier](verify.py) and [edition manifest](SHA256SUMS)
