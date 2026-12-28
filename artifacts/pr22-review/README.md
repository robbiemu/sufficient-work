# Second review of PR 22

The [AI-assisted review posted by robbiemu](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490) examined [3b75e7ed](https://github.com/robbiemu/sufficient-work/tree/3b75e7eddf18744b05c7fc6ce57867da94e1b33e). It supplied the four proposals below. We worked from the posted arguments and wrote independent checks. The companion ZIP was unavailable. [Working papers](../../docs/tc-manuscripts.md) · [Questions and outside review queue](../../docs/tc-criteria.md#resolution-queue)

## What changed

| Review proposal | Evidence in this edition | Boundary |
| --- | --- | --- |
| Require the diagnostic to accept each excellent centered update at least 10% of the time | [Theorem 2 and sign construction](direction/README.md) · [Lean](../../lean/ProbeLimits/Coverage.lean) · [Result](../../records/9f9aa35a-b848-46c5-8769-7ccdaa01594c.md) | The 64-probe minimum is for the additional coverage guarantee. The four earlier minima stay in force. |
| Count every possible sample for the fresh ranking pilot and include the reverse ablation | [Exact counts, paired comparisons and replays](pilot/README.md) | On 70M GSM8K the centered cosine is 0.765907. A random sample approves the good ranking with probability 47.33%. This is conditional on the saved orders. |
| Determine when optimal values identify tile counts | [A weaker recovery condition and a physical W4A8 collision](calibration/README.md) · [Result](../../records/f3646430-c080-45a9-9ea0-312637f9f4b4.md) | The complete curve can hide a one-tile versus two-tile optimum. The bounded bank in the calibration paper satisfies its original stronger hypotheses. |
| Determine the minimum fixed design table serving every budget | [Weighted reducing planes](designs/README.md) · [Result](../../records/7d8e9530-9a2a-4d6c-ad8b-2efd14b36ea2.md) | One plus the number of distinct active amplitude ratios, under conditional means and budget-dependent mixing. General spectra remain open. |

The coverage theorem is formalized. The calibration and design-table extensions have written proofs and exact examples. The empirical comparisons use saved data. All timings describe the original positive-norm driver. [The corrected request path](selection/README.md) handles a zero proxy norm in either sampling phase and has synthetic regression tests.

The [calibration guide](../../lean/CalibrationInformation/README.md) now prints the archived report's 64-digit checksum. The [geometry guide](../../docs/tc-manuscripts.md#shared-factor-geometry) links the later higher-rank support theorem. The [edition history](../../docs/tc-manuscripts.md#edition-history) identifies the previous pins.

## Final review of the calibration comparison

The [final review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8135116112) asks how often one mask can serve every feasible second-batch ceiling. The [written proof and replay](one-mask/README.md) separate tolerance on the first loss, exact menus and a sensitivity calculation on the saved clocks. [Result under C](../../records/e9aac4a6-6bd6-44ed-9d83-a4fb493733a1.md)

## Replay

Run from the repository root with Bash, Python 3.11 or later, assertions enabled, `shasum`, `diff` and `patch`. No models, network or accelerators are needed.

```sh
bash artifacts/pr22-review/replay.sh
```

The [script](replay.sh) first checks the archived inputs for the two cohorts. It compares the four earlier outputs and the final calibration check byte for byte and runs the seven fallback and provenance tests on a temporary copy. The [Lean build and statement checks](../../docs/tc-manuscripts.md#lean-verification) verify the mathematical results separately. The [archive instructions](../../docs/tc-manuscripts.md#archive-and-edition-checks) explain how to check the older root index in its original context.
