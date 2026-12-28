# When will one weight choice serve every feasible ceiling?

[Question C](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [Exact service](../../pr22-cost/menu/README.md) · [Replay](check.py) · [Output](check.txt)

On the refreshed inputs, **241 of 376** projections need different prescribed masks as the caller changes the second-batch ceiling. With 1% slack on first-batch squared Frobenius reconstruction error, only **19** still need a change. Every choice must still meet the second-batch ceiling, with equality allowed. The tolerance concerns a single projection. It gives no bound on downstream accuracy.

The [final PR 22 review posted by robbiemu](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8135116112) supplied the criterion, interval calculation, tolerances, grid comparisons and timing sensitivity. We reconstructed these checks from the post and the [archived data](https://github.com/robbiemu/sufficient-work/tree/7bdf19530c071c9074bd2321a31052c8b73d57b8/artifacts/pr22-cost). The companion ZIP was unavailable. All tolerances and extra comparisons are retrospective.

## Only two endpoints matter

Take a nonempty finite set of masks with nonnegative losses $A$ and $C$ on the two batches. At an inclusive ceiling $B$ minimize $(A(m),m)$ over $C(m)\le B$, breaking ties by unsigned mask. Write $A^*(B)$ for the resulting first loss. Let $r$ minimize $(C,A,m)$ and $q$ minimize $(A,m)$.

For $\epsilon\ge0$, a single mask can satisfy both $C(m)\le B$ and $A(m)\le(1+\epsilon)A^*(B)$ at **every feasible** $B$ exactly when

$$
A(r)\le(1+\epsilon)A(q).
$$

At the tightest ceiling $C(r)$, a fixed mask must minimize $C$, so its first loss is at least $A(r)$. At $C(q)$ it must compete with $A(q)$. These two requirements give necessity. Conversely $r$ always fits and $A(q)\le A^*(B)$, so $r$ works whenever the inequality holds. If $A(q)=0$, this requires $A(r)=0$.

For example, take two options with $(A,C)$ equal to $(1001,0)$ and $(1000,1)$. The first option serves every feasible ceiling at 0.1% tolerance. Changing 1001 to 1002 makes it fail at $B=1$. A fixed mask alone cannot tell a client whether an arbitrary absolute ceiling is feasible or supply an exact price.

**Exact value and exact choice can differ.** At zero tolerance a constant prescribed mask requires $r=q$. Necessity follows by inspecting both endpoints, and if they agree the globally preferred mask always fits. With $(A,C)_0=(1,1)$ and $(A,C)_1=(1,0)$ the optimal value is always 1, but the prescribed choice changes from 1 to 0. The two zero-tolerance counts agree on the saved inputs.

## Certifying the choice from intervals

In the [W4A8 problem](../../pr22-cost/plan.md#the-deployment-decision), each tile of 64 output rows picks one recipe for both batches. Disjoint output rows make the losses additive. On each tile compare the upper $(C,A,\mathrm{bit})$ tuple for one option to the lower tuple for its alternative. Strict lexicographic separation fixes that bit of $r$. Every global minimum first needs the minimum $C$ on every tile, then minimum $A$ among those choices, then the smallest mask.

Given these bits, let $x$ denote the selected first loss on a tile and $y$ the alternative. The contribution to $A(r)-(1+\epsilon)A(q)$ is

$$
x-(1+\epsilon)\min(x,y)=\max\{-\epsilon x,\ x-(1+\epsilon)y\}.
$$

Over independent closed intervals the largest contribution is $\max\{-\epsilon L_x,\ U_x-(1+\epsilon)L_y\}$. Each term can reach its own maximum at an endpoint, and each tile can reach the larger of the two independently. Thus their sum is the exact worst gap in that box. **A nonpositive sum certifies the mask.** A positive sum or an unfixed bit leaves this test inconclusive. Real products may rule out some corners.

The test is linear in the number of tiles once the intervals exist. It still costs work to construct them, retain inputs and handle refusals. No service for this approximate request was timed. This is a written proof and arithmetic replay. The [Lean checks for the exact menu](../../pr22-cost/menu/lean/README.md) concern a different request.

## Coverage on the paired inputs

Each column counts projections out of 376. “Both” means the same projection passed twice, with a separate choice allowed on each input. The first three counts use exact tables. The last column uses intervals alone.

| Extra first loss | Earlier | Refresh | Both | Certified earlier / refresh / both |
| ---: | ---: | ---: | ---: | ---: |
| 0% | 138 | 135 | 107 | 138 / 135 / 107 |
| 0.05% | 155 | 162 | 125 | 155 / 161 / 124 |
| 0.1% | 181 | 178 | 142 | 181 / 178 / 142 |
| 0.25% | 248 | 250 | 214 | 248 / 250 / 214 |
| 0.5% | 323 | 321 | 296 | 323 / 321 / 296 |
| 1% | 357 | 357 | 348 | 357 / 357 / 348 |

All 752 instances fixed $r$. The only missed positive in the table was Qwen2.5-0.5B layer 5 `down_proj` on refresh. Its actual excess of 0.0499986% just fits the 0.05% limit. The intervals allow a gap above 0.05%. At 1% on refresh, 11 of 154 small Qwen projections, 3 of 40 Pythia-160M projections and 5 of 182 Qwen2.5-7B projections failed the exact test. Small Qwen layer 11 `o_proj` had the largest excess, 7.793713%.

## Exact menus on the same losses

The [relative menu](../../pr22-cost/menu/README.md) still asks for the exact prescribed choice at each position. On refresh, 179 projections used a mask different from both endpoints at one or more of the 65 positions, accounting for 10,352 of 24,440 replies.

| Grid size | Earlier menus certified by the common-order test | Refreshed menus certified by the same test |
| ---: | ---: | ---: |
| 65 | 372 / 376 | 374 / 376 |
| 257 | 364 / 376 | 370 / 376 |

Only the refreshed 65-position job was timed. For a grid with $D+1$ positions the replay first checks for a common ordering of potential winners. It then checks that each winner first fits at the same index at both [extreme corners](../../pr22-cost/menu/menu_rules.py). Changing the grid can expose an uncertain switch.

**One refusal can be settled directly.** The earlier Qwen2.5-7B layer 6 `up_proj` fails the common-order check. The list of winners across all absolute ceilings can change inside its box. Nevertheless both relative menus are fixed. This extra check leaves the reported method and counts intact.

Take the proposed reply $m$ at each position $j$ from the lower corner. With both endpoint masks fixed by the intervals, affordability is equivalent to

$$
(D-j)(C(m)-C(r)) - j(C(q)-C(m)) \le 0.
$$

The replay checks this even at the maximum, raising $m$’s options and lowering the others. A rival that could fit when its own options are cheap and the others expensive must lose to $m$ even at its most favorable first-loss difference, with the mask tie rule. Common options cancel in both comparisons. This works for all 96 labels left by [uniform dominance pruning](../../pr22-cost/rectangle/README.md). A separate check fixed 278 of the 296 tiles by strict local dominance, then inspected all $2^{18}$ remaining masks. It confirmed the same 57 distinct answers on the coarse grid and 88 on the finer one.

## Sensitivity of the saved timings

How much of the [exact 65-mask comparison](../../pr22-cost/menu/RESULTS.md) survives if a rival can pick its cheapest certified method separately for every projection in every order? Each cell gives the range of **rival minus interval method**, in seconds over four orders. Positive favors intervals.

| Checkpoint | Four direct controls | All nine other certified methods |
| --- | ---: | ---: |
| Qwen2.5-0.5B | +0.882 to +0.898 | −0.099 to −0.078 |
| Pythia-160M | +0.098 to +0.104 | −0.024 to −0.018 |
| Qwen2.5-7B | +22.603 to +22.857 | +11.153 to +11.409 |

For a given method sum `ns.total` over every product piece in every call, including completion. Take the rival minimum after that sum. Give the rival all remaining work free. Charge intervals its full per-projection `elapsed_ns + release_ns` and per-layer `x_release_ns`. Shared acquisition and other common costs cancel. The independent audit is outside the service bill. Dropping 7B down projections on both sides still leaves +2.307 to +2.559 seconds against all nine. The full layer cache disposal stays charged because it was timed as one clear.

This calculation combines recorded pieces that can depend on incompatible cache histories. No hybrid was run. It cannot predict what an implemented selector or a new checkpoint will cost.

## Replay

From the repository root with Python 3.11 or 3.12 and assertions enabled, run

```sh
python3 -SB artifacts/pr22-review/one-mask/check.py | diff -u artifacts/pr22-review/one-mask/check.txt -
```

The [script](check.py) checks each receipt against the [study manifest](../../pr22-cost/SHA256SUMS), compares bounds with exact losses, verifies the initial interval pins and checks all ten certified methods’ saved 65-position answers in all four orders. Its two-tile test enumerates 6,561 binary boxes and 65,536 realizations. On all 1,764 boxes with a fixed endpoint, exhaustive worst gaps match the formula at all six tolerances. The output uses basis points and integer nanoseconds. The [full study replay](../../pr22-cost/REPRODUCE.md) also checks product arithmetic, decision paths and serialized replies.
