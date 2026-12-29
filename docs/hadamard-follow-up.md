# Hadamard follow-up

**28 December 2026 · Paused with [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) open.** Neither Christmas lead gives the missing algorithm. [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), previously H1, requires deterministic shared signs for any supplied Hadamard and a bank of $m$ real vectors of width $d$. Charge setup and every probe in $\widetilde O(md)$ time. [The scan](../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) covers large banks. The unresolved regime has $d/m$ larger than polylogarithmic factors. The separate [H2 criterion](../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) measures actual low-bit layer error.

## The two deferred readings

**1. AIRR Christmas paper 1, Golay and Fourier analysis.** The date and topic point to [Eriksson's 25 December deposit](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/). The [transfer check](../artifacts/h-followup/golay.md) separates cyclic cancellation, oscillatory estimates and general discrepancy rounding. A fixed reflection rule ties signs in pairs. At width 32, every linked assignment in the example has peak 10, above 9.851, while unrestricted signs can reach 6. Even a menu of prescribed pairings and ratios can fail. The worst loss for a single prescribed perfect matching is asymptotically a factor $\sqrt2$. This applies to a proposed transfer of the method. The preprint's ultraflatness theorem is not a premise.

**2. John Colvin's MathsMass day-two result, [Hadamard cores](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean).** For even $q\ge8$, put $d=q^2$. Colvin's `SignDistance.result` gives more than $q^{3/2}/8$ edits to every Hadamard after any one row and column deletion at his determinant threshold. [Retaining the determinant loss](../artifacts/h-followup/border.md) raises the exclusion radius to $d/6$. For the designated core of `SignMatrices.powers` the [exact minimum](../artifacts/h-followup/cores.md) is $3d/4$. Every nearest repair concentrates all edits in three rows. At width 64 a single mask gives peak 16 on all six nearest repairs and 32 on the sign core, across a 26.64 limit. This answers the question about concentration. The core fails orthogonality, which is essential to the [H1c comparison](../records/e6ba0bed-2407-4ff2-ac9c-2875237d1318.md).

The two shortest tests explain why we stopped these routes. For the Golay transfer, enumerate the linked signs on just five active pairs. One input on which all fail rules out a universal fixed reflection rule. For the core transfer, inspect the three marked rows at $q=8$. A common mask that fails on the core despite passing on every nearest repair rules out transferring the guarantee by proximity alone.

The [verification log](../artifacts/h-followup/verification.md) includes source pins, commands, review scope and the [local Lean theorem](../lean/WalshSigns/Research/CoreDistance.lean). Colvin’s source matched the hash recorded on 27 December.

## What changes when the selector reads the table?

Combine the Golay-route covering argument with the project's sparse [minimum-size switches](../artifacts/kh-sprint-2026-12-19/h1/majority.md). In a [known partition into two Walsh blocks](../artifacts/h-followup/switches.md), a single switch of $d$ cells can force a fixed mask to lose a factor approaching $\sqrt2$ on a sparse input. At width 256 all 16,384 assignments on 14 active coordinates can be defeated. But 1,792 basis probes suffice to identify any promised table in the example. With $g$ fixed blocks the sharp factor becomes $\sqrt g$, and the charged selector still works after inspection. No unrestricted probe obstruction follows.

| Other route | Cheapest check and outcome | What it rules out |
| --- | --- | --- |
| [Partial counts](../artifacts/h-followup/count.md) from Eriksson and Blackthorn | A modular test on eight rows caps extension at $8+d/2$, attained at 520 rows for width 1,024. | Leading short-prefix counts alone cannot certify square completion. The asymptotic estimates are conditional. |
| [Completable panels](../artifacts/h-followup/prefix.md) from Walsh coset switches | On the width-1,024 Walsh transcript a panel-only selector needs 4,775 probes. Exterior access recovers the promised table in at most 265. | Discarding exterior rows can remove the information that makes selection cheap. |
| [Qwen4 output replay](../artifacts/h-followup/output.md) from previously frozen W4A4 fits | Give search the best saved winner for each 12-position parent. Walsh and Paley still win six domains each. Mixed loses all six. | A crest certificate still cannot predict all three layer-error outcomes. No fresh model inference or timings were used. |

## Exact next check

Allow the **ratios** to depend on the observed table. Start with even $d$, one flat input, consecutive disjoint pairs $(j,k)$ and raw sign table $A$. Can deterministic $\widetilde O(d)$ work including probes choose $\epsilon_{jk}\in\{\pm1\}$ with
$$
\max_p \frac2d\sum_{(j,k)}\epsilon_{jk} A_{pj}A_{pk}
\le\frac{\ln 2}{2\ln(2d)}\ ?
$$
For each row the variance proxy of a random orientation of those linked pairs is exactly $d$ times one plus the displayed row statistic. The proposed bound makes the ordinary two-sided union bound at $\sqrt{2d\ln(4d)}$ strictly less than one. This only certifies existence of orientations. A full solution would also need efficient deterministic orientation and general banks.

First test any proposed rule with the flat input on the order-32 column permutation and the order-256 switched blocks above. Count every probe. Reject a rule on the first violating row. On a successful rule, compare its required row-product statistics with the [quadratic scalar reduction](../artifacts/kh-sprint-2026-12-19/h1/contrast.md). A bound requiring a full scan would leave the original gap intact.
