# The price of sharing an activation across consumers

On the measured model, encoding each activation pair once instead of once per projection saved **4,137,984 bytes**. This raised the optimal first squared error by **at least 20.964459 at every second budget feasible for both designs**. At the specified midpoint the exact increase was about 34.993496. The all-budget comparison holds for deterministic delivery and for expected loss. It survives two incomplete searches for the full deterministic curves.

[Plan](../plans/fused.md) · [Point follow-up](../plans/fused-midpoint.md) · [Exact results](fusion.json) · [Bank tables](../shared/fused/stack.json) · [Independent bank and price checks](../reviews/fusion/review.md) · [Independent point proofs](../reviews/stack-point/review.md)

## What is being shared

Queries, keys and values in one attention layer see the same input. The gate and up projections of the feed-forward block also have a common input. With 24 layers, these give 48 banks with several consumers and 48 banks with one, the output and down projections. This grouping is visible before calibration. The two batches, stored model and isolated product losses come from the [fixed W4A8 census](shared.md). This comparison was designed **after** the individual projection results. Its objective sums those isolated squared errors. It has no quantization feedback into later layers.

Use the [two activation choices](private.md) on each batch and the two weight choices on each 64-output tile. The separate design allows independent activation pairs and transforms for each projection. The fused design requires **one pair and one transform** per bank. Both designs use each weight choice on both batches. A draw under the expected contract selects one complete encoding before use. Only the second loss in expectation need respect the budget. Both designs pay for all physical words on each draw.

| Fixed fields in bytes | Separate | Fused |
|---|---:|---:|
| W4 codes and row scales | 179,521,536 | 179,521,536 |
| A8 codes and column scales | 15,750,144 | 11,612,160 |
| Sum | 195,271,680 | 191,133,696 |

The activation reduction is $72\cdot64(896+2)$ bytes, about 26.27% of activation fields, or 2.12% overall. This comparison charges every copy to the separate design, even when two copies happen to coincide. The two policies have different payloads. No claim about throughput, equal-rate superiority, cache traffic or downstream model quality follows. The additional [variable-length delivery check](transfer.md) passed for all 2,241 retained masks in 666 permitted arms, enough to preserve the optima at 3.50 weight bits per scalar plus scales.

## A check before solving

Stack all weight rows within a bank. Apply the [private-word test](../shared/theory/private-words.md) and [column-count test](../shared/theory/activation-counts.md) **to the stack**. Individual linear independence for separate consumers would be insufficient. A duplicate consumer with the same proposals would force the same comparison. In the measured geometry a width of 896 leaves room to annihilate the 64 input columns on a suffix of 65 coordinates while using 18 or 152 left coordinates to control the tile comparisons. The [rank checks](../shared/fused_rank.py) passed for all 48 multi-consumer stacks. The singletons inherit their individual certificates, with the later [exact rank-ten basis](../shared/shears/deficiency.json) on projection 87. The first query/key/value bank allows only 00 and 11 because all columns there agree. This gives a constructive nearest-word interpretation of the menu solutions under the unrestricted inner transform. It gives no bound on the transform's magnitude.

Within one activation choice pair, add the two losses over projections and prune dominated pairs. Then take the union over common choices and prune again. For separate delivery use the product of the individual unions. A discarded point can never improve an extension with the same remaining choices. Pruning across modes **before** matching can destroy that property. These finite comparisons prove every break and every infeasibility threshold. The independent verifier checked the 14,928 remaining combinations within arms and 36,414 bank combinations before pruning. All 96 deterministic and expected curves are available. For example, from this directory run

```sh
python3.11 -B ../shared/bank_query.py list
python3.11 -B ../shared/bank_query.py b00_qkv middle
python3.11 -B ../shared/bank_query.py b00_qkv middle --policy separate
python3.11 -B ../shared/bank_query.py b00_gate_up 1000 --mean
```

Supply an exact decimal or rational second squared loss, or use `middle` for the midpoint of the separate bank's efficient endpoints. A successful answer contains the projection IDs, activation pairs and tile masks for each component. The hard certificate gives the next budget break. A mean certificate gives a supporting price and priced lower bound. [Query tests](../shared/test_bank_query.txt) cover every knot, every intervening midpoint, both ends and a synthetic unsupported optimum.

The first query/key/value bank illustrates a strict feasibility loss. Separate activation choices 00, 00, 11 achieve about 68.193056 on each batch. The best common choice 00 gives 68.193201 with the very same tile masks. A budget between those values admits only separate delivery. Of the 48 multi-consumer banks, 10 agree everywhere, 25 lose some feasible budgets, and 37 incur a strict deterministic loss somewhere both are feasible. The last two counts overlap. At each bank's separate midpoint, 17 become infeasible, 15 pay more and 16 tie. All 48 singletons agree.

## What holds globally at every budget

Use integer ticks of $2^{-160}$ in the tables and order pairs as (second, first). Let $P_i$ denote a local deterministic staircase. Each expected sum curve has 222 exposed vertices. Summing endpoint minima proves the separate and fused feasibility floors, approximately 102594.338454 and 102620.553495. For every edge from $(b,a)$ to $(d,c)$ put $u=a-c$ and $v=d-b$. Direct scans establish
$$
 ub+va=ud+vc=\sum_i\min_{(x,y)\in P_i}(ux+vy).
$$
Thus a chord gives a lower bound on every distribution. Mixing the two witnessed encodings attains that bound. This verifies all 442 edges. The fixed fields above count the transmitted draw. Retaining two schedules and an exact mixing probability is extra offline metadata as in the [solver contract](../shared/solver.md).

For a policy $p$ let $H_p$ be this interpolated optimum, $U_p$ the last affordable exposed vertex's first loss, and $D_p$ the unknown deterministic optimum. Then $H_p\le D_p\le U_p$. The largest vertical fall proves that taking the last exposed point loses less than 9.903166 or 0.009638% in the separate design, and less than 9.959577 or 0.009691% in the fused design. These are upper bounds. A nonexposed integer encoding can improve this approximation.

Merge the two lists of breaks on the common domain. For each consecutive $b,e$ and every $b\le t<e$, monotonicity gives
$$
 H_f(e)-U_s(b) \le D_f(t)-D_s(t)\le U_f(b)-H_s(e).
$$
The same enclosure holds for $H_f(t)-H_s(t)$. All **367** bounded cells and the constant tail have a positive lower bound. Outward rounding gives **20.964459 to 178.826084** in either contract. The lower endpoint before rounding is attained on the tail. We claim no attaining pair for the upper estimate. Crossing a feasibility floor or a breakpoint uses the new left-closed cell.

## An exact hard point between exposed vertices

The budget fixed in the follow-up was the separate midpoint, about 102703.3704791922. The full deterministic runs had already stopped before bank 91. They were not resumed. The new problem was to certify one budget with the complete local tables.

| Policy | Expected optimum | Hard optimum | Last exposed point | Proof boxes | Leaves |
|---|---:|---:|---:|---:|---:|
| Separate | 102668.073081 | 102668.129377 | 102668.368047 | 679 | 340 |
| Fused | 102703.109224 | 102703.122873 | 102703.845355 | 1,193 | 597 |

The hard difference is $5288067579325553863235897/151115727451828646838272$, about 0.03408% of the separate value. A tree partitions the Cartesian product by splitting consecutive index ranges. Each leaf with nonnegative price $p/q$ has
$$
 M=\sum_i\min_{\text{allowed }(b,a)}(pb+qa)>p t+q(C-1)
$$
in ticks for the attained first integer cost $C$. Improvement would contradict this inequality. The two witnesses stay feasible from their own second costs. The first positive-price equality ends validity of these particular strict tests. The common interval is approximately $[102703.367834627,102703.370531343)$. Use the [exact fractions](../reviews/stack-point/check.txt) for comparisons. This interval need not be the full plateau.

```sh
python3.11 -B ../shared/fusion.py middle --mean --policy fused
python3.11 -B ../shared/stack_point.py --policy fused
python3.11 -B ../shared/stack_point.py --policy separate
```

The first interface answers arbitrary expected budgets. In hard mode it reports brackets when the original run lacks a proof. The point verifier reads the later certificates and outputs all 168 actions.

## Additional cost and limits

The [earlier acquisitions](private.md) and [packing work](transfer.md) remain dependencies. New rank checks including 4,080 code checks took 17.308 s. Bank reading and combination took 0.825 and 0.227 s within 2.685 s for the stack driver. Separate and fused searches generated 2,354,807 and 2,648,508 candidates. Their next reservations would be 1,070,680 and 1,371,755 list slots against one million. The full hard curves remain unresolved. Both expected solves together took about 0.0025 s after input preparation, plus verification and encoding.

Point solving and checking took about 0.185 + 0.023 s and 0.340 + 0.049 s respectively, plus input and setup. The [report](../shared/fusion_report.py) adds two scans of 96 choices missed by the original counters, giving bounds of 375,015 and 775,367 inspected entries. The [resource ledger](resources.md) includes a failed setup and all guarded worker spans. These are single-run calibration costs. The savings established here are field bytes.
