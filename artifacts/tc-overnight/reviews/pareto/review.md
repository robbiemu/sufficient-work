# Independent review of the finite deterministic frontier

**Verdict — reproduced, 2026-12-23 UTC.** I found no blocking defect. For a finite list of independent groups with any finite list of nonnegative integer loss pairs per group, `SharedPareto.solve` gives the exact staircase and certifies the first-loss minimum subject to a downward-closed decidable test on total second loss. A feasible answer includes one zero-based index per group. Failure is equivalent to infeasibility. This covers the deterministic mathematical subproblem in `plans/shared.md` after the additive tables have been supplied.

## Lean review

- **Accuracy — supports.** The reference is the deterministic subproblem in the plan. `Challenge.lean` defines `evaluate` by indexing each original group once and summing both losses from the same option. Missing, extra and out-of-range indices fail. `ExactFrontier` requires strict increase of second loss, strict decrease of first loss, valid witnesses and membership iff Pareto minimality against every attainable pair. Thus each minimal pair occurs once. No particular choice among tied witnesses is promised.
- **Correctness — reproduced.** `SharedPareto.valid_cons` relates the index specification to the actual expansion. A discarded suffix can be replaced by its covering suffix under the same head choice by `extend_noWorse`. `prune_represents` preserves valid witnesses and covers every candidate. Strict ordering then rules out any two distinct retained points covering one another. `frontier_exact` proves both directions of the Pareto claim. `query_ordered` and `Represents.certify` extend the last passing point's bound to every valid assignment, including pruned ones. This applies to `queryBudget (frontier rows) b`. Arbitrary unsorted inputs to the query lack that guarantee.
- **Elegance — supports.** The five modules separate the specification, ordered insertion, row expansion, budget proof and examples. Reuse of the soundness and coverage invariant makes the proof independent of witness tie order. The code uses Lean core list and number operations. There is no Mathlib dependency or Lake target in this package.

`solve` quantifies over every table and `Budget`, which supplies a decision procedure and a proof of downward closure. Running a custom test needs an executable decision procedure. The named `infeasible_iff` and `optimal` corollaries specialize to inclusive rational thresholds. For general budgets the two cases of `Certificate` already entail the iff. I checked this explicitly in [SharedParetoReview.budget_iff](Extras.lean) using only `solve` and case analysis. `breakpoint` recovers each retained witness at its own inclusive threshold. Empty input has one zero-cost empty assignment. Any empty group prevents a full assignment.

## Worked check and limits

For the two groups `[(2,1),(0,2)]` and `[(5,0),(0,2)]`, exhaustive addition yields the following list.

| Choices | First | Second |
| --- | ---: | ---: |
| 00 | 7 | 1 |
| 10 | 5 | 2 |
| 01 | 2 | 3 |
| 11 | 0 | 4 |

Both budgets 2 and 5/2 select `[1,0]`. For rational weights `a,b`, the gaps of its two neighbors relative to its weighted objective are `2a-b` and `b-3a`. If neither neighbor is better then `3a ≤ b ≤ 2a`, implying `a+b ≤ 0`. This checks the stronger positive-sum hypothesis of `Examples.unsupported`, including every nonzero nonnegative rational weighting. Zero weighting would tie. This is a synthetic loss table. Realizability by the planned quantizer is a separate question.

A test accepting only second loss 2 would reject the first point and stop before the feasible second point. Downward closure excludes this failure. Requiring equal choices across those two groups would also invalidate the displayed optimum. Such a constraint must be encoded within a combined group for this model.

For row or tile use, a table entry must sum the appropriate disjoint contributions in a fixed positive unit per product and encode the shared prescription for that group. The plan's 64-row grouping and the underlying exact losses require separate validation. The theorem does not establish table generation, randomization, the 168-map census, resource bounds, timings or a general solution to Open Problem 4. A capped Python run makes no feasibility decision.

## Independent checks

- The pinned verifier rebuilt five modules with warnings as errors, replayed all five with `leanchecker`, checked 16 axiom reports and matched 13 executable fixture lines. Output matched the pinned `verification.txt` byte for byte. The only reported axioms across declarations were `propext`, `Quot.sound` and `Classical.choice`. `solve` and the additional general iff use only the first two. No proof holes, custom axioms or native evaluation shortcuts were found.
- [The additional replay](audit.py) enumerated all 463 ordered tables with zero to two groups and zero to two options per group over `{0,1}²`. Five further inputs covered the conflict, the five-option tie, large naturals, unequal group sizes and an empty interior group. The oracle kept every witness and compared complete minimal pairs, order, attainment and answers. All 468 staircases and 7,020 queries matched, with 12 rational tests plus accept-all, reject-all and strict-below-three per table.
- `shared/frontier.py` uses two options per nonempty group, reverse coordinate order in states and a bit mask. On the 274 nonempty binary tables the deterministic solver matched the oracle on all staircases and 3,288 rational queries. Of 345 point comparisons, 134 had different valid witnesses. For `[[(0,0),(0,0)]]`, Lean retains index 1 and Python chooses mask 0. Compare costs and independently validate witnesses. Mask-dependent digests can disagree. These tests give finite evidence for Python, with no formal equivalence claim.

## Pins and replay

Paths below are relative to `artifacts/tc-overnight` for the first three inputs and to this review for the last three. Digests are SHA-256.

```text
d3ce106de5fc454122e0c27e7f74c37ce036f3c9602785240186614f32814724  shared/lean/SHA256SUMS
037ec0bd2a4ac6289590400a02c5db3639c01ae8eef915f1a6c683edd2b50cd6  shared/frontier.py
6ad98b56c050bf09ee627ff8c312bd50e068097593f7e560dd89cb8720d16fae  plans/shared.md
2b8d95c42582a5745e23fc7b6fffd41c192b94a57a40a832d45f4d132d75b9eb  Extras.lean
184e254f09faff72a33d699501e635819a3d383f8adeb6d6f786eaa4e57a5c1b  audit.py
d2c86f143a44967c166526a4c2576f210d8100b75b71bcf6906145f1a693a914  audit.txt
```

I used Python 3.11.15 and Lean 4.36.0 commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` on arm64 macOS. The first line of the original verifier includes the platform. From the repository root, set `REVIEW` to the absolute path of this directory and put the pinned toolchain's bin directory first on `PATH`.

```sh
set -eu
src="$PWD/artifacts/tc-overnight/shared/lean"
out=$(mktemp -d)
(
  cd "$src"
  shasum -a 256 SHA256SUMS ../frontier.py ../../plans/shared.md
  shasum -a 256 -c SHA256SUMS
  python3.11 -B verify.py > "$out/verification.txt"
  diff -u verification.txt "$out/verification.txt"
)
python3.11 -B "$REVIEW/audit.py" "$src" > "$out/audit.txt"
diff -u "$REVIEW/audit.txt" "$out/audit.txt"
```

Both diff commands should be silent on the reviewed platform. The [supplemental output](audit.txt) records the counts and the extra theorem's axiom report.
