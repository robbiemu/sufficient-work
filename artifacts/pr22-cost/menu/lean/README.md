# Fractional allowances on a common winning list

For positive `D` and `0 ≤ j ≤ D`, the client returns the mask with smallest `(first loss, unsigned mask)` among masks whose second loss is at most `floor(((D−j)C(r)+jC(q))/D)`. The anchors are the first and last members of the certified list of all winners. The frozen rectangle library supplies the all-mask `reply`, independent integer cells, deterministic tie rule and check for a common order. [Menu specification](../plan.md) and [rectangle definitions and proofs](../../rectangle/lean/README.md)

| Claim | Lean declaration in `RelativeMenu` |
| --- | --- |
| Matching the two corner switch indices for every listed mask is necessary and sufficient for **all** positions to have uniform replies. The endpoint inequalities follow from the common order. | [`sameSwitches_iff_uniformMenu`](RelativeMenu.lean) |
| The first listed mask minimizes second loss and breaks ties by packed key. The last minimizes the packed key. Every menu position is feasible. Equal endpoint costs yield the last mask, including in a singleton list. | [`endpoint_optima`, `menu_feasible`, `equal_endpoint_cost`, `single_winner`](RelativeMenu/Endpoints.lean) |
| The inclusive floor gives `(D−j)(C(m)−C(r)) ≤ j(C(q)−C(m))` in signed integer arithmetic. Selecting all lower costs on `m` and all upper costs on the other options makes this easiest. Reversing these assignments makes it hardest. | [`affordable_iff_fits`, `fits_iff_signed`, `corner_bounds`](RelativeMenu/Costs.lean) |
| The Boolean test passes exactly when **every realization of the box returns the same mask at this position**. It compares the two decisions for every listed mask. The favorable corner can vary with the listed mask. | [`menu_agrees_iff`, `cornersPass_iff`, `cornerChoice_correct`](RelativeMenu/Decision.lean) |
| With the common list and realized second costs, the last affordable list member equals the all-mask answer. Agreement of two answers is equivalent to agreement of each listed affordability decision, even with different absolute budgets. | [`lastAffordable_eq_reply`, `replies_eq_iff`](RelativeMenu/Order.lean) |
| For nonnegative differences `a=C(m)−C(r)` and `b=C(q)−C(m)`, the first accepting grid index is `ceil(Da/(a+b))`, with zero for `a+b=0`. Two such indices agree exactly when their tests agree at every index. | [`fits_iff_switch`, `firstPosition_le_iff`, `firstPositions_eq_iff`](RelativeMenu/Switches.lean) |
| An answer certified uniformly at both enclosing absolute budgets also solves the interpolated query. This implication holds for any anchors and uses monotonicity within each realization. | [`reply_between`, `sandwich`](RelativeMenu/Endpoints.lean) |

The cell costs are additive nonnegative ticks. Option cells and tasks can vary independently in the stated rectangle. Cells shared by a candidate and an endpoint cancel in their difference. Necessity uses realizable mixed corners and the complete common order. Sufficiency still applies on any subset of worlds in that rectangle. The packed key has stride at least the number of masks. `lastAffordable` consumes the list, true second costs and the resulting allowance. Its output is a mask. The mathematical check covers grid decisions and integer switch arithmetic. Production Python, native products, first-loss prices, and measured costs remain outside the formalization.

## Equality and a missing witness

In `mixed-corner-at-inclusive-quarter` the two tiles have positive option costs `a ∈ [1,2]` and `b ∈ [3,6]`, with zero for each opposite option. Keys improve in the order `0,1,2,3`. The endpoint costs are zero and `a+b`. At one quarter, mask 1 fits exactly when `4a ≤ a+b`. Both global endpoints give equality and return 1. The assignment `a=2, b=3` returns 0. The two corners of mask 1 detect this difference. Fixtures also exercise cancellation of an uncertain shared option, an empty tiling, a variable first price with a single winner, skipped winners on a coarse grid, the full 65 positions, and a rejected common order. [Challenge statements](Challenge.lean) and [fixture inputs](fixtures.json)

## Edition history

The [first edition](https://github.com/robbiemu/sufficient-work/tree/8d613a253ff47536c5be739da1266a09f31ec050/artifacts/pr22-cost/menu/lean) gave the position tests and switch arithmetic separately. Its 14-entry manifest has digest `1c58ef2c8bb8814c765735f93427151cdd55a2274d1d8741ddeb4989c4b74976`. The reviewer using GPT-6.2 Astra combined those lemmas into the whole-menu statement. The [second edition](https://github.com/robbiemu/sufficient-work/tree/5b3952f367385f3e5cc7c14b543a27af7cec6a2b/artifacts/pr22-cost/menu/lean) includes this corollary in the root module and checks its exact hypotheses and a mixed-corner example in the challenge. The earlier proof modules and fixture set are unchanged.

The second edition’s 14-entry manifest has digest `ef0998ac418e8e5b500ff1ae930daa0a2b59de7352d606d781e86609a55c8141`. This edition updates only the verifier’s pin to the expanded rectangle library and this history. The relative-menu proofs and their inputs are identical.

## Reproduce this edition

With Lean 4.36.0, Lake and Python 3.9 or later on `PATH`, run from this directory

```sh
python3 -B verify.py
```

The command checks the [local edition manifest](SHA256SUMS), the [frozen 17-file rectangle manifest](../../rectangle/lean/SHA256SUMS) and the client plan digest before compiling. It copies the formalizations to a fresh temporary Lake package, uses one Lean thread and the bundled libraries, treats warnings as errors, checks a separate challenge file and audits each cited theorem. The Python oracle enumerates all worlds of each named box, enumerates all masks to determine both endpoints, and directly minimizes at each inclusive floor. It compares the order decision, the Boolean certainty test, every certified choice and both realized replies with Lean. The failing-order fixture checks rejection only. [Clean verification transcript](verified.txt), [axiom declarations](Audit.lean), [Lean replay](MenuReplay.lean) and [independent integer oracle](verify.py)
