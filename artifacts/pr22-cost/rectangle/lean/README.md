# Winning masks from loss rectangles

Each tile has two bit-labelled options. Each option gives a closed interval of nonnegative integer ticks for its first loss and another for its second loss. A realization independently chooses one integer in every cell. A mask sums the cells of its selected options. At an inclusive second-loss budget, the answer is the affordable mask with least first loss, with ties going to the smallest unsigned mask. The first tile is the low bit. When no mask fits, the answer is infeasibility. [Decision contract](../../plan.md) and [tie rule](../../controls.md)

## Proof in service order

The packed key is `2^g × first loss + unsigned mask`. The library accepts a fixed stride so the same key formula can be used throughout a prefix computation. The service uses `2^g` at every stage. The direct Lean reference enumerates all masks, filters by the inclusive budget and minimizes the key. [Encoding and key order](LossRectangles/Box.lean) and [direct reply specification](LossRectangles/Reply.lean)

| Claim | Checked declarations in `LossRectangles` |
| --- | --- |
| The corner selecting both lower endpoints for the distinguished mask and both upper endpoints on opposite options simultaneously maximizes each rival’s cost and key differences against that mask. A shared tile cancels on both sides. | [`tilt_differences`](LossRectangles/Box.lean#L155), [`favorable_key_difference`](LossRectangles/Corner.lean#L28), [`dominates_iff_corner`](LossRectangles/Corner.lean#L48) |
| A mask wins somewhere exactly when no other mask uniformly dominates it. A witness is its favorable corner at its own cost. | [`possible_iff_nondominated`, `possible_iff_corner_wins`](LossRectangles/Corner.lean) |
| Append both bits to each retained prefix and prune against the other candidates in that batch. The result lists every possible mask exactly once. A dominator extends with the same bit. Following dominators strictly decreases the key in the all-low world. | [`dominates_append`, `possible_cover`, `survivors_iff_possible`, `survivors_nodup`](LossRectangles/Pruning.lean) |
| At a fixed budget, a mask always wins exactly when its upper cost fits and it wins with all costs low, selected first losses high and opposite first losses low. Uniform infeasibility is equivalent to infeasibility at all-low. | [`always_wins_iff`, `always_infeasible_iff`](LossRectangles/Corner.lean) |
| It suffices to screen the possible rivals for a strictly lower adverse key and an affordable lower cost. This gives an exact Boolean certainty test even when the winning sequence varies. | [`always_wins_iff_possible_rivals`, `certain_iff`](LossRectangles/Pruning.lean) |
| A proposed list is the full sequence of winners in every realization exactly when it contains the possible masks and each adjacent pair passes the two strict corner tests. The later mask must cost more, and its packed key must be smaller, throughout the box. | [`common_order_iff`, `before_iff_corners`, `common_order_iff_checks`](LossRectangles/Order.lean) |
| With that common list, replies can differ at budget `B` exactly when some possible mask satisfies `lower cost ≤ B < upper cost`. The two global endpoints witness every such disagreement, including transitions from infeasibility. | [`replies_agree_iff`, `extremes_differ_iff_band`, `varies_iff_band`](LossRectangles/Bands.lean) |
| At a fixed budget the optimum first loss, including infeasibility as a separate reply, is forced exactly when the all-low and all-high tables give the same price reply. No finite price is forced if every mask costs strictly more in first loss at all-high. Positive width for both prices on the last tile suffices. | [`quote_none_iff`, `quote_some_iff`, `uniform_quote_iff`, `no_constant_price`, `last_tile_varies`](LossRectangles/Quote.lean) |

For the fixed-budget criterion, each rival with a strictly better adverse key rules out all budgets at or above its lower cost. Together with the candidate’s own upper-cost requirement, this gives a single certainty interval, possibly empty or unbounded. The equivalence quantifies over every integer cell realization in the stated box. A physical constraint coupling cells may exclude a corner witness. The price theorem concerns the exact minimum first loss after forgetting the mask. The trained-input replay checks the cell widths. Packet serialization, native execution costs and timings have separate evidence. [Calibration receipt replay](../check.py)

## Small examples

In `overlap-from-shared-tile`, both possible masks select the same second tile. Its uncertain cost is `t ∈ [0,3]`. Mask 0 costs `t`, while mask 1 costs `t+1` and has a smaller key. Mask 0 always precedes mask 1. Their uncertainty bands are `[0,3)` and `[1,4)`. For example, at budget 2 the all-low reply is mask 1 and the all-high reply is infeasibility. At budget 4 every realization returns mask 1. [Fixture inputs](fixtures.json)

In `global-corners-agree`, both options cost zero and each first loss can take any value from 0 to 2. Both global endpoints tie on first loss and choose mask 0. The mixed prices 2 and 0 choose mask 1. The separate Lean challenge also checks a mask that wins at the adverse all-costs-low corner and exceeds the budget in another realization. [Challenge statements and boundary cases](Challenge.lean)

The two zero-cost, one-tile cases separate these questions at budget zero. With prices in `[2,3]` and `[2,2]`, the price stays at 2. The lower tie selects mask 0 and the upper table selects mask 1. With prices in `[1,2]` and `[4,5]`, mask 0 is certain while its price varies. The empty tiling always has price zero.

## Edition history

The [first edition](https://github.com/robbiemu/sufficient-work/tree/3dbfe21909f436f7e5a0467aa334a794c726e809/artifacts/pr22-cost/rectangle/lean) checked masks and bands. Its 16-entry manifest has digest `0a110285e06db15743ed5d8367ee36417f60273d87d716daf47924e3479bce9b`. This edition adds the price criterion, two contrasting fixtures and a check of both extreme prices against the census of realizations. The mask and band proofs are unchanged.

## Verify this edition

With Lean 4.36.0 and Python 3 on `PATH`, run from this directory

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The verifier builds a fresh temporary Lake package using Lean’s bundled library, treats warnings as errors, checks the separate challenge and audits 27 declarations. The audited dependencies are drawn from `propext`, `Classical.choice` and `Quot.sound`. [Axiom list](Audit.lean), [verification transcript](verified.txt) and [edition manifest](SHA256SUMS)

The Python oracle enumerates the independent scalar assignments and directly chooses by first loss and unsigned mask. Lean runs the prefix DP, favorable corners, fixed-budget certainty test, adjacent-order test and endpoint queries on the same fixtures. The replay compares uniform dominance pairs, possible masks, favorable-corner replies, winning orders, per-budget certainty, infeasibility, bands and extreme prices. It covers eleven named cases and all 6,642 one- and two-tile boxes with interval endpoints in `{0,1}`. The 6,653 boxes give 65,940 worlds, 26,539 box budgets and 263,669 realized decisions. [Lean replay](Replay.lean) and [independent integer enumeration](verify.py)
