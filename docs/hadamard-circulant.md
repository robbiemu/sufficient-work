# Hadamard checkpoint · circulant construction

**28 December 2026. [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) remains open.** The strongest direct [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) result keeps the supplied sign table. It works under two different structural promises. The strongest consequence of the paper prepares a new orthogonal transform for all future small banks. On [H2](../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md), one engineered class meets the stated checklist. A separate archived projection test fails every absolute tail gate for a fixed mask in the tested menus.

This work takes [Eriksson v1, Theorem 1](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf#page=1) as a **conditional premise**. It uses the bound on the whole unit circle to construct a matrix from cyclic shifts. The [earlier reflection tests](hadamard-follow-up.md) imposed relations between input signs. Here the Fourier signs choose the matrix and a different sign vector controls the input bank.

## Keeping the supplied table

For $H=A/\sqrt d$, $A$ a sign Hadamard, the goal is a common sign vector $s$ with
$$
 \|A D_s x_i\|_\infty\le\lambda\|x_i\|_2,\qquad
 \lambda=\sqrt{2\ln(4md)} .
$$
The following two cases give this exact bound for arbitrary real banks with deterministic $\widetilde O(md)$ arithmetic work, charging setup and scalar probes. Neither needs the conditional premise.

1. [Known cyclic orders, unknown signs](../artifacts/h-circulant/recover.md). The whole table or a core with one border row and column agrees with $r_pc_j f(j-p)$ except for a supplied polylogarithmic error bound per row. Recover a word from rows indexed by powers of two. Several starting points keep a single early error from spoiling every reconstruction.
2. [Unknown column order](../artifacts/h-circulant/permuted-core.md). Given the row order of a fast sign template within a polylogarithmic row error after a hidden column permutation, split candidate columns with degree-two queries. For an exact cyclic core after dephasing, one column supplies the template. This case needs a known correspondence on one axis.

Both recover an approximate sign circuit. They then read whole columns for each input's largest entries, where an unknown error is most expensive. The selector has slack $1/(4\lambda)$, enough to cover all remaining errors regardless of the mask. At order 16,384, swapping two columns and hiding both sets of signs left 8,191 word errors from the first start and two in the chosen reconstruction. The [replay](../artifacts/h-circulant/recover.py) checks recovery only. At that size the conservative column correction can still read the full table. Neither theorem identifies a suitable structure for arbitrary Hadamards.

## Choosing the matrix

Write $\epsilon$ for the maximum radial error of the normalized Fourier multipliers of a supplied sign word of length $d$. [Lifting the multipliers](../artifacts/h-circulant/phase.md) to unit modulus gives a real orthogonal circulant with operator error and scaled maximum entry error $O(\sqrt\epsilon)$ when $\epsilon\le1/2$. Conjugate pairs have two possible endpoints. [Balancing the lateral displacement](../artifacts/h-circulant/balance.md) controls all entries at once. Ordinary polar normalization alone can leave a relative entry tending to zero.

The conditional premise supplies suitable words for every sufficiently large width. For even $d$ pad the length $d-1$ polynomial by one coefficient and sample at the new roots. The whole-circle hypothesis justifies changing grids. This gives the property asked for by [Jaming and Matolcsi, Problem 1.4](https://math.bme.hu/~matolcsi/45onflatorthogonalmatrices.pdf#page=2), conditionally. No efficient generation of the input words is assumed or established.

For $\epsilon\ln\ln d=o(1)$, sufficiently large $d$ and $1\le m\le d$, there are two ways to get the exact peak target in the original input order with relative entry error $O(\sqrt{\epsilon\ln\ln d})$.

| When the matrix is chosen | Guarantee |
| --- | --- |
| [After receiving the bank](../artifacts/h-circulant/joint.md) | Choose the orthogonal circulant and common mask deterministically in $\widetilde O(md)$. |
| [Before any bank](../artifacts/h-circulant/uniform.md) | Spend $\widetilde O(d)$ randomized preparation. With failure probability at most $\exp(-\Omega(\ln^2 d))$, the **same matrix** supports every later bank. Deterministically choose a new mask for each bank in $\widetilde O(md)$. |

The random preparation has no efficient universal success certificate here. The [variance test](../artifacts/h-circulant/selector.md#a-second-data-dependent-criterion) is cheap for a particular bank. All complexity bounds use the [project's exact-real model](../drafts/shared-signs-from-a-table-or-circuit-v3.tex), with large registers and very high logarithmic powers. None estimates calibration seconds.

## What happened after quantization

The [first planted bank](../artifacts/h-circulant/bench.md) was built for a sign circulant with a distinct inverse-transpose weight transform. A shared mask solved all 5,500 held-out parity tests. [Replacing the matrix by its polar factor](../artifacts/h-circulant/transfer.md) left at least 4,158 severe errors even if each row could choose its signs independently. An asymptotic transfer theorem has much tighter entry hypotheses.

A different [width-128 W1A4 class](../artifacts/h-circulant/edge-proof.md) is built for the **orthogonal polar factor**. It uses one-bit weights and four-bit activations with step $9/70$ of absmax. The quantized output determines whether a pair of signs has the required product. A calibration forest fixes those products on every test edge for every consistent labeling. The held-out pair $(4,77)$ is predicted by multiplying the edge labels along $4,49,1,77$. Reversing just its label makes the four constraints inconsistent.

For every real normalized sign Hadamard the raw activation peak is 33. Four equally frequent patterns give codes $7,-7,r,-r$, so the output is zero against a target of one, whatever the mask. [Lean checks the code cancellation](../lean/WalshSigns/Research/CirculantLayer.lean). An integer enclosure checks the polar factor and the [limits under perturbations](../artifacts/h-circulant/edge-proof.md#dense-perturbations). Both transform types meet the peak bound. It cannot distinguish these errors.

| [Measured comparison](../artifacts/h-circulant/edges.md) on a supplied bank | Median calibration | Severe outputs among 284 |
| --- | ---: | ---: |
| Polar, 123-edge fit | 0.279 ms | 0 |
| Polar, plain | 0.199 ms | 143 |
| Polar, plain plus one random draw | 0.260 ms | 133–152 |
| Walsh, plain plus two random draws | 0.285 ms | 284 |

The fit had p99 squared relative error **0.4893%**, below the 0.5% target. Generating and screening this common bank took **61.85 ms** separately. Supports were chosen for the polar factor, and the disjoint test edges share one hidden rule. The result meets the revised H2 checklist **on this engineered class**. The successful selector uses a polar circulant. Nothing here establishes reliability on unscreened layers or a way to make a sign Hadamard work on this class.

On [archived Qwen3 projections](../artifacts/h-circulant/projection.md), eight of nine W4A4 comparisons improved aggregate error over plain and one tied. All failed both tail gates. Even granting a separate choice from [24,771 combinations](../artifacts/h-circulant/products.md) per key and fitting the best scalar after rounding leaves at least 41 layer-zero keys above 2% and five above 3%. The allowances were 20 and two. This last check uses hindsight on an exposed subset.

## Route ledger

| Route and prior work | Cheapest decisive check | Failure condition or result |
| --- | --- | --- |
| [Phase lift](../artifacts/h-circulant/phase.md) from the AIRR bound and discrepancy | Compare the Gram matrix and scaled entries at $d=4$, then flip a skew pair in the polar argument. | Polar normalization alone fails. The two-endpoint proof needs uniform control of the lateral sum. |
| [Shift lists](../artifacts/h-circulant/obstruction.md) from Golay cancellation | Padded length-15 shifts give peak 16 against 11.536. | Even two entire well-conditioned lists fixed before the supplied table can fail on one flat input. |
| [Fixed order](../artifacts/h-circulant/endpoints.md) from entry flatness | Try one sparse window against every local orientation. | [Adverse endpoints](../artifacts/h-circulant/skew.md) can cover all signs. A [shared permutation](../artifacts/h-circulant/permutation.md) restores the target under the stated entry bound, but changes the allowed action. |
| [Joint phases](../artifacts/h-circulant/joint.md) from the selector's fourth-order margin | Check the signed block energies in [five coordinates](../artifacts/h-circulant/joint_check.py). | A missing diagonal cancellation or an explicit array of $md^2$ gradients would invalidate this route. Both checks passed. |
| [Frozen phases](../artifacts/h-circulant/uniform.md) from the joint walk | Bound the gradient averaged over shifts, then compare conditional tails with the size of the rounded grid. | Single-row estimates are too weak. The full orbit gives the required operator bound. |
| [Table recovery](../artifacts/h-circulant/recover.md) from differences and [block queries](../artifacts/h-circulant/permuted-core.md) | Corrupt an early step and compare the first start with a majority of starts. | The recovered circuit needs a polylogarithmic row error. A hidden order on both axes escapes both guarantees. |
| [Parity tests](../artifacts/h-circulant/layer.md) from the [earlier Walsh fit](../artifacts/h-geometry/bank.md) | Exhaust the local signs, check disjoint support ranks and reverse a cycle label. | Inconsistent labels defeat the fit. Transferring the original bank by orthogonalization fails. |
| [Real-data test](../artifacts/h-circulant/projection-plan.md) from archived BF16 keys | Check the worst key under [every shift](../artifacts/h-circulant/oracle.md), then allow products and a scalar. | Five severe keys already rule out this larger menu in layer zero. |

## Exact next step

Start with an **exact dephased cyclic core with both orders hidden**. Supply the word to isolate the labeling problem. Three rows need not identify their relative offsets even up to symmetry. [The order-32 witness](../artifacts/h-circulant/permuted-core.md#a-failure-with-both-orders-hidden) gives the same column histogram for two inequivalent triples. Their numbers of distinct fourth-row extensions differ, 22 versus 19.

[The replay](../artifacts/h-circulant/panels.py) shows that comparing each extra row separately can leave these two triples ambiguous for 16 more rows. Keeping their full joint pattern counts reduces that to four.

The [full order-32 check](../artifacts/h-circulant/permuted-core.md#eight-rows-determine-the-observed-labels-at-order-32) covers all 58 standardized triples. It shows that **eight** distinct observed core rows determine their own labels up to a common affine change with square multiplier. Seven can be ambiguous. This does not identify unseen rows or automatically distinguish every column.

**Next experiment.** On the 127-by-127 quadratic-residue core of the order-128 Paley Hadamard, first supply the word, retaining the two hidden orders. Replace the fixed-width enumeration by a bound on how many extra rows two inequivalent starting triples can match. Start by intersecting their multisets of extension histograms. For surviving pairs, use joint counts to prune the search. Keep a witness for each lower bound and a checked bound on the unexplored possibilities. A method needing linearly many whole rows loses the small-bank budget. Even a short identifying panel needs an efficient procedure to label it and exploit it without scanning the rest of the table. Unrestricted HS also needs an argument beyond cyclic cores.

## Resume and verify

[Commands, assumptions and independent checks](../artifacts/h-circulant/verification.md) · [Earlier geometry checkpoint](hadamard-geometry.md). The following records pin the evidence.

| Topic | Result | Review |
| --- | --- | --- |
| Orthogonal lift and Lean | [Result](../records/26b5e4a9-ad7c-4da3-b91c-06b49c22da29.md) | [Review](../records/0cb44f61-96d0-4981-bc35-b0bd87e61eec.md) |
| Joint signs and permutation | [Result](../records/791f28d8-fa4b-4109-ab3a-23b1f8178609.md) | [Review](../records/188e3618-f434-42be-a319-6704dfa0ff4d.md) |
| Frozen transform | [Result](../records/e0f1fcd3-55fb-45ec-b658-2b6a4721743f.md) | [Review](../records/17c4fd81-804f-4a55-b03c-c52ca23ddaef.md) |
| Bad endpoints | [Result](../records/e0038dd4-6a1b-4e59-a31b-665a496c8737.md) | [Review](../records/a892aef3-7e59-4c3a-98d7-7ec8f89d8274.md) |
| Shift lists | [Result](../records/6bab3df5-36da-4ef1-91c7-adb09ac2059d.md) | [Review](../records/c9e670bc-3b34-4449-becc-d8832857f307.md) |
| Supplied tables | [Result](../records/38ee6c02-90aa-46f9-95fd-350fdd06d714.md) | [Review](../records/1e86376c-407b-421c-81b0-5849ec45fb9d.md) |
| Planted triples and transfer | [Result](../records/ec537f0d-586e-4dd1-98ae-bf95355e33d4.md) | [Review](../records/25b14804-6717-41d0-9059-8565b4ac5585.md) |
| Polar edges | [Result](../records/df5c4645-b282-4648-a699-2fed3685cea1.md) | [Review](../records/f1f865cf-3d7a-4a46-be29-e4005a2a0102.md) |
| Archived projections | [Result](../records/4e469b36-da7c-4d0d-9abe-e13136f64169.md) | [Review](../records/7b72fa22-5c8c-4b85-9231-3846cc4080e0.md) |
