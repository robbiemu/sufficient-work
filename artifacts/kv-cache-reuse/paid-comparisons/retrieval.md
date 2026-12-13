# Which rows must an attention index return?

[K5](../../../investigation/def232a0-6d5d-41b4-a0d8-bb09ecb33890.md) asks for the actual sampled row IDs. [K](../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) permits a different answer, a weighted sum computed without returning any of those IDs. [K3](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) asks about the ordinary attention mass of unopened regions. These contracts have different costs.

## The strongest retrieval result

Take a nonempty cache of $n$ rational keys of width 128 and a fixed number $H$ of query heads. Fix the queries, an explicitly addressed window $R$, and at most $G$ positive nonincreasing thresholds per head before drawing fresh randomness. The retrieval bound assumes a supplied grid. Add the work of computing it, including any search of the inputs, to obtain a total cost. Each row in the remaining pool has an independent uniform mark $U_i$ on $(0,1]$. All heads and levels reuse **that row’s** mark. A controller can choose whether to ask for the next level after seeing earlier replies.

Write $w_{hi}$ for the exponential of the real scaled score shifted by the head maximum. At every reached threshold $\tau_{hj}$ the [shallow construction](../li-k-search/shallow-sampling/proof.md) recovers exactly the original pool IDs satisfying $U_i \le \min(1,w_{hi}/\tau_{hj})$ and their rational dot products, almost surely. On this common tape the missed sampled Horvitz–Thompson weight in [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) is zero. No conclusion about ordinary unsampled mass follows.

Let $Z$ count distinct reported IDs across all **reached** levels and heads. For any fixed rational $63/64<\beta<1$ the expected bit work and number of aligned 128-byte backing accesses are each bounded by

$$
 O\!\left((n^\beta+|R|+\mathbb E Z)
             \operatorname{poly}(b+\log(n+1)+HG)\right).
$$

Here $b$ bounds the encoded rational inputs and the thresholds. The threshold class must admit polynomial-cost directed logarithm enclosures. Exact heavy labels and finite atoms need their own comparisons. The [finite-mark supplement](../li-k-search/rational-inputs/finite-marks.md) covers independent discrete marks under the specified conditions. An arbitrary prescribed hash seed remains outside this result.

The index charges the maximum search, directory and geometric probes, mark generation, tests and reporting. Construction through $n$ fixed appends costs expected $n\operatorname{poly}(b_K+\log(n+1))$ bit work. The current index adds $O(n(b_K+\log(n+1)))$ bits. A carry can rebuild a large block. [Adaptive appends](../li-k-search/adaptive-history/proof.md) require the input row to be committed before fresh construction coins. Caller work for values, an empirical stopping rule and dense recovery must be counted separately before claiming an end-to-end bound.

## Why both terms matter

Suppose coordinate and threshold widths and the number of levels grow at most polylogarithmically. The finite-mark variant needs this bound on mark width too. With a grid computed in sublinear work, a sufficient condition for sublinear retrieval is $|R|+\mathbb E Z=O(n^{1-\epsilon})$ for some fixed $\epsilon>0$. An unspecified little-oh saving in the number of hits can disappear in the precision factors.

Take eight keys, a zero query and a first threshold of one. All weights are one.

| Window | Reported pool IDs | Explicit window entries |
| --- | ---: | ---: |
| Empty | 8 | 0 |
| First seven rows | 1 | 7 |

In general a flat first level at threshold one requires $n-|R|$ IDs. This is a linear **reporting** obstruction when the pool has linear size. Taking $|R|=n-1$ leaves only one ID to report, yet reading the addressed window still costs linear work. The [independent check](li-math/independent.py) tests both the window boundary and a failure of cross-row mark reuse. The original [ordinary partition proof](../li-k-search/rational-inputs/proof.md) and the [shallow proof](../li-k-search/shallow-sampling/proof.md) include the window term.

A useful positive case uses the distinct keys $k_i=e_1/i$. At $n=65{,}536$ one query gives fewer than 1.000062 expected distinct hits over all 161 default levels. Negating that query, with the same keys and norm, requires more than 96.02% of all IDs in expectation even allowing 2.5% expected missed sampled weight on the first level. [Derivation and arithmetic](../li-k-search/review/round-integration/review.md#opposite-queries-on-one-growing-cache)

## What the stronger theorem replaces

The ordinary partition bound permits $\beta>127/128$. The shallow version improves the geometric term by allowing coarser per-row caps and controlling their sum. The older construction still supplies the checked partition, the rational predicates and the finite-mark argument. Its exponent is historical context. The [independent review](li-math-review.md) distinguishes the proven geometry from the finite examples.

For an **output only** with finite BF16 values, the [relative-count issuer](../li-k-search/shallow-sampling/relative-issuer.md) gives a deterministic bound below 1.9% of original weighted value RMS for positive RMS, with exact zero at zero RMS and actual FP32 rounding. The earlier [3.6% construction](../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) remains the simpler executable reference for signed aggregates, rounding and dictionary controls. Neither construction demonstrates a serving speedup. The [native reader comparison](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) measures a separate, finite workload.
