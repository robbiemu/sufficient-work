# Re-scoring every remaining page under RefineKV Eq. 4

If expansion continues until **no remaining page exceeds the per-page threshold on any sharing head**, every page must open on all 96 tested Qwen groups at both raw thresholds 0.01 and 0.1. A lower bound computed from the original BF16 inputs establishes this for every opening order with exact centroids and the coordinate box. The smallest lower bound across groups exceeds 0.10585036 in value units. A separate replay tests the cost of choosing the next pages. A compact index of coordinate maxima reduces selection traffic in a 32-round ranking and increases it at the stricter threshold.

This experiment addresses the [mixed-state question in RefineKV §7](https://arxiv.org/html/2611.28171v1#S7). The paper's [one-shot rule](https://arxiv.org/html/2611.28171v1#S4) scores the prompt once. Once any pages open, other risks can cross the threshold. The [earlier matched replay](../../../records/78e6b93f-ef22-410c-b229-067e2866f381.md) and [count audit](../../../records/3adaabe6-1af9-4d0d-a9cd-a1767006e45e.md) studied passing a **sum** of risks at 5% of the largest value norm. Here we test the **maximum** individual risk in [Eq. 4](https://arxiv.org/html/2611.28171v1#S3.E4), without dividing by the value cap or doubling the risk. The threshold runs terminate at the per-page threshold. The lower bound applies to this score and threshold.

## Lower bound for any shared opening budget

For a fixed head and prompt page $i$, let $a_i$ be the centroid mass, $o_i$ the original row mass and $t_i=a_i\cosh\delta_i$, for the fixed coordinate-box logit radius $\delta_i$ about the true mean. Jensen and the exponential chord about the mean give $a_i\le o_i\le t_i$. Write $f$ for the exact suffix mass. For opened pages $S$, the mixed mass $Z$ and the upper mass $T$ are
$$
Z(S)=f+\sum_{i\in S}o_i+\sum_{i\notin S}a_i,\qquad
T(S)=f+\sum_{i\in S}o_i+\sum_{i\notin S}t_i.
$$
The risk of a surviving page is
$$
R_i(S)=A_i/T(S)+B_i/Z(S),\quad
A_i=V_{\max}(t_i-a_i),\quad B_i=V_i a_i\tanh(\delta_i/2).
$$
Here $V_i$ and $V_{\max}$ are maximum original value norms. Opening pages decreases or preserves $T$ and increases or preserves $Z$. Individual risks can move in either direction. Since $Z\le T$, each risk is at least $(A_i+B_i)/T$. This lower bound can only rise while the page remains closed.

For each head $h$, take a nonnegative lower bound $n_{hi}$ on $A_{hi}+B_{hi}$ and a positive nonincreasing upper bound $T_h^+(S)$ on $T_h(S)$. Define
$$
L(S)=\max_{i\notin S,h} n_{hi}/T_h^+(S)
$$
and set $L=0$ when all pages are open. Start with $S_0=\varnothing$, add one maximizing page to get $S_1$, and repeat to obtain a chain of prefixes $S_j$. Charge positive page prices once per shared opening. For every budget $b\ge0$,
$$
\min_{\mathrm{cost}(S)\le b} L(S)
=\min_{j:\,\mathrm{cost}(S_j)\le b} L(S_j).
$$
Indeed any proper set $S$ misses a first page of the chain. It contains the preceding prefix $S_j$, so this prefix is affordable whenever $S$ is. The missing page still has lower risk at least $L(S_j)$ on its maximizing head. The reverse inequality follows because each affordable prefix is itself feasible. The full-set case gives zero.

In particular $\alpha=\min_{j<P} L(S_j)$ lower-bounds the largest surviving raw risk at **every proper set**. If $\tau<\alpha$, no proper set can meet the inclusive stop $R_{hi}\le\tau$. More generally the first prefix with $L\le\tau$ is contained in every set satisfying the actual threshold. Passing the lower bound alone need not pass Eq. 4. The equality above concerns the surrogate $L$.

With $T^+$ given by additive caps and opened masses, sort each head's fixed numerators once. In each round skip deleted IDs at the front of each head's list, compare the head winners with their own denominators, and update every head. This costs $O(HP\log(2+P))$ unit-cost operations and $O(HP)$ storage for all prefixes. Computing the whole diagnostic here uses all original page masses offline.

### Arithmetic scope

[The floor implementation](threshold_floor.py) uses the project's [outward interval routines](../../../scripts/kv_cert_intervals.py) and [centroid and row enclosures](../../../scripts/kv_refinekv_rescore.py). Enclose the minimizing and maximizing box corner logits and the exact centroid logit, including the FP32 key-mean error. Differences of these intervals bound the box radius both ways. Bound the two exponential terms in $\cosh$ with a common power-of-two scale and check the neighbors of $\log 2$ using Decimal. Lower-bound $A$ and $B$ separately, with the prompt maximum as a lower norm cap. Upper-bound $t_i$ and use $\min(t_i^+,o_i^+)$ as the opened upper endpoint. The chord bound makes this clipping valid. Adding the suffix upper mass then gives a nonincreasing $T^+$. The denominator bound also covers states omitting the suffix from the score, and the norm lower bound covers prompt-only or full value caps.

The two recorded paths use $n=A^-$ and $n=A^-+B^-$. Even the first suffices on every group. Each path uses exact integers and rational comparisons after enclosing the coefficients. The guarantee assumes the project's binary64 reduction bounds, directed scalar rounding and gradual underflow, and correctly rounded Decimal transcendentals. It applies to the specified coordinate box. Choosing a smaller deviation cap changes the individual risks. The thresholds are raw. The smallest normalized floor is only about 0.00759.

## How the selectors work

The [existing planar maximum reduction](../../../records/5a96fce4-672d-4b6d-9f38-6c8ec5a86be0.md) motivates two concrete indexes. Partition chronological page IDs into blocks of $b$ pages. For each head and block retain one of the following.

- **Hull** stores the upper envelope of $A_i x+B_i$ for $x\ge0$. Sort by slope and discard inferior equal slopes. Pop a middle line when adjacent intersection points fail to increase. Give the intercept a secondary coordinate $-i$, compared lexicographically in the cross products. This preserves a smaller ID that wins only at a multiple intersection. Binary search with adjacent comparisons gives the winner at $x=Z/T$. Use the actual head risk, including the divisor $Z$, for shared comparisons.
- **Box** stores the largest $A_i$ and largest $B_i$, possibly from different pages. Their joint score bounds every page score in that block. Use the block's first global ID as an optimistic tie key. The same bound works for any componentwise monotone evaluation of the two coefficients, including the tested positive binary64 division and addition sequence.

Keep the directions fixed in a batch. Queue every nonempty head/block upper key and repeatedly pop the best key, resolving score ties by ascending global ID. Popping a block stages its remaining pairs and replaces the block key by individual scores. Popping a page emits it only on its first appearance. The best available head score for that ID cannot be hidden behind a worse upper key. Thus the resulting order is the exact order of the per-page maxima across heads. Stop at the desired count, or once the best score is at most the strict selection threshold. Delete the selected IDs in all heads and then update the masses. Index summaries from earlier live sets remain upper bounds and are repaired when their block is staged again.

For a single maximum an eager hull variant can query all blocks in $O(H\lceil P/b\rceil\log(2+b))$ and rebuild the deleted page's block in $O(Hb\log(2+b))$. Taking $b$ near $\sqrt P$ gives sublinear work per opening. The measured implementation uses a shared queue, lazy repairs and batch staging. A popped box can be loose, and one round can stage the entire live table. These tests price this implementation's accesses.

## Pinned replay

The [continuation manifest](../../kv_decoder_fresh_continuation_manifest.json) fixes the checkpoint, token IDs, and BF16 files for four PG-19/RULER prompts. Layers 0, 13 and 27, two KV groups, and generated offsets 0, 1, 3 and 7 give 96 groups with six query heads each. Each group has 1,001 or 1,023 prompt pages of up to 32 rows. The mixed ranking includes the exact suffix from the first pass. The rank schedule requests cumulative counts $\lceil jP/32\rceil$ and includes the ordering of the last batch. Each threshold run repeatedly opens **all** pages selected under a single frozen mixed state.

The [replay](replay.py) tests the ordered picks against an exhaustive exact-rational scan of the represented nominal coefficients, the existing binary64 reader and its independently recomputed Eq. 4 order and masks. The box also runs directly on binary64 coefficient pairs and rounded totals. The exact-rational index and the rounded box match on these inputs. Rounding guarantees for rearranged arithmetic or a hull built on floats remain open. Block sizes 8, 16 and 32 are tested for ranking. Threshold runs use 16. The 1,022-page synthetic input has 32-row symmetric logits and rationally evaluable coefficients. Small fixtures check arbitrary active heads, coincidences, multiple intersections, changes of direction, deletions and strict threshold equality.

### Selection traffic

The table gives totals for 16-page blocks across all 96 groups. Each cell gives logical bytes followed by bytes under a 128-byte line model. These are **selection-only** accesses. All three selectors open the same pages and have identical KV reads.

| Schedule | Scan | Hull | Box |
| --- | ---: | ---: | ---: |
| 32 ranked batches | 153,745,920 / 219,406,080 | 87,825,792 / 262,856,448 | 63,990,544 / 112,467,968 |
| $\tau=0.01$, 2–8 rounds | 19,502,880 / 24,542,208 | 26,784,464 / 50,041,344 | 24,091,936 / 33,463,936 |
| $\tau=0.1$, 4–42 rounds | 65,048,448 / 83,526,912 | 49,655,536 / 123,657,856 | 40,736,960 / 67,989,504 |

The common starting point is a head-major tape with two adjacent binary64 coefficients per page. The script verifies that conversion of the stored scaled numerator to one binary64 scalar is reversible here. Each index pays a full initial read and a metadata write. A box occupies 16 bytes per head and block. A hull occupies $b$ byte offsets, with unused slots marked by an end sentinel. At $b=16$ either index needs at most 6,144 persistent metadata bytes per group. Each selection round charges every metadata slot, all pairs probed by hull search, staged live pairs, and repaired metadata writes. The scan charges every live pair once per round.

The line model aligns each head's tapes to 128 bytes. It coalesces duplicate lines inside one binary search, one block staging, or one full scan. It charges a line afresh between probes and staging, across head/blocks, and at every repair. Both models assume resident live masks, block counts, queue, local sorting, arithmetic and staged coefficients. The build includes staging the pairs for the first hull sort. Sort comparisons, scratch traffic and spills are unpriced. The largest box queue at size 16 has 2,387 entries for ranking and 4,153 for threshold selection. A hypothetical 16-byte entry would take up to 66,448 bytes just for that queue. Exact rational keys can be much wider.

The costs exclude preparing the common coefficient tape, opening the KV pages, attention, acceptance checks and the offline floor. The table uses modeled transfers. Scattered hull probes can erase logical savings under line pricing. Building the box does not pay for itself at 0.01. Decoder latency and output quality require separate measurements.

## Reproduction

Run from the repository root with Python 3.9+ and NumPy for the decoder replay. The recorded run used Python 3.9.6 and NumPy 2.0.2. Obtain the BF16 inputs following the [pinned capture instructions](../../../records/78e6b93f-ef22-410c-b229-067e2866f381.md). Set `FRESH` to the capture directory. The first command checks standard-library fixtures and the saved receipts. The second rebuilds all groups and compares the full uncompressed receipt. To write another receipt use `--output` with a new directory.

```sh
p=artifacts/rekv-solve/mixed-selection
rtk proxy python3 -B "$p/replay.py" --check "$p"
rtk proxy python3 -B "$p/replay.py" --captures "$FRESH" --check "$p"
```

[Summary and source hashes](summary.json) · [Per-group results](groups.jsonl.gz)

The summary pins the manifest, replay code, imported arithmetic sources and uncompressed group log. The group log contains each queried position and offset, batch sizes, SHA-256 of the ordered ID batches, floor path hashes, exact minimizing fractions and transfer counters. The first row records the independent small tests and the synthetic replay.
