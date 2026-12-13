# Independent review of the Li/K synthesis

**Verdict on the named scientific synthesis.** I support the Li, K, prior-work and native-panel claims in the author’s README at SHA-256 15a1fcd5e467459a0b96b1d9c26de45fae76deffc48b2d4b33fc783ee832c3d0. It reports an output-sensitive mathematical candidate index, an original-RMS deterministic output guarantee with predecessors, and complete-certificate losses to a matched packed reader on both native texts. The original pinned-trace K3 criterion remains open. The checked local repository HEAD for this text was 719fcff4e7889e21700e70dd5c1fad51b7db061a. [Reviewed synthesis snapshot](synthesis-reviewed-15a1fcd5e467.md) · [Frozen inputs](inputs.sha256)

I first read and archived the earlier text at SHA-256 3c3388c2349ccb8418da1ac9107228af739ad7a3e83fb7c6fc3685e8660eedbf on base d0ee19fe761afba33594d3567371422bc7e84fbe. The revised text names the two attention predecessors up front, specifies the label-comparison requirement, separates missed HT mass from ordinary mass and stopped unbiasedness, limits its word-width statement to its actual clamp, and discloses the held-out reviewer’s prior exposure to the headline. I compared both texts and checked the 204 entries in 17 underlying manifests. This verdict attaches to the named revision. Subsequent directions require their own evidence and synthesis check. Links inside the two byte-for-byte snapshots have their original study-root context. [First synthesis snapshot](synthesis-initial-3c3388c2349c.md)

## What reaches Li’s interface

Li v1 §4.1 generates sets with shared per-row marks. Proposition 2 in Appendix A.9 prices missing *sampled* rows by their Horvitz–Thompson (HT) mass. An index that returns each exact reached set misses zero such mass on each reached test. This remains true at a data-dependent stop. Joint equality matters because a controller may choose its next test from the IDs and dots it has already seen. Evaluating a particular confidence rule requires its arithmetic, values, exact window and eventual dense fallback. [Li, §§4.1, 7, A.9 and F.3](https://arxiv.org/html/2610.24991v1#A1.SS9) · [Shallow theorem](../../shallow-sampling/proof.md) · [Independent core audit](../shallow-core/review.md)

The theorem fixes a nonempty prefix, its window, the rational queries of a fixed number of heads, and a finite grid before drawing the call’s marks. Choosing a data-dependent grid carries its own preparation cost. For any fixed rational $63/64<\beta<1$, the expected bit operations and charged aligned 128-byte accesses each have order
\[
  (n^\beta+|R|+\mathbb E Z)\operatorname{poly}(b+\log(n+1)+HG).
\]
Here $Z$ counts distinct pool IDs actually reached, $G$ bounds levels per head and $b$ covers the specified key, query and threshold widths. A true geometric witness pays for the all-row maximum. A false positive can have cap one and arbitrarily small physical inclusion probability. The bound uses the sum of caps plus a simultaneous excess bound over the predetermined grid, which remains valid for the realized stopping schedule. Its proof does not charge the true hits of an unvisited terminal level. [Addressable halfspace geometry](../../shallow-sampling/geometry.md) · [Independent geometry audit](../shallow-lemma/review.md)

Construction has expected near-linear total cost at polylogarithmic widths through a *fixed* append history. A binary carry can rebuild a large block on a single append. Every published tree passes a deterministic check and answers all future rational queries, including wider ones. To obtain a sublinear total candidate cost, the whole display must be $o(n)$. Sufficient conditions include polylogarithmic widths and grid size, a bounded window and $\mathbb E Z=O(n^{1-\epsilon})$ for fixed $\epsilon>0$. For equal scores and Li’s default first threshold one, every pool ID must be emitted. The 129-dimensional partition compiler and its very large constants were analyzed mathematically. The finite fixtures exercise components. [Construction audit](../shallow-lemma/review.md) · [Dense output boundary](../../scope/stopping-boundary.md)

Continuous iid marks give almost-sure exact decisions under the specified uniform log-enclosure hypothesis. Finite iid marks on $2^B\ge n$ atoms give probabilities $\lfloor2^Bp_i\rfloor/2^B$, with $B$ charged and an exact comparison at atoms for the stated encodings. Shared marks coordinate all reached tests in each law. A specified 53-bit hash seed or supplied external array selects a particular realization. The external-array inspection bound assumes precomputation independent of those marks. A seeded hash has its own computational model. [Finite-mark theorem](../../rational-inputs/finite-marks.md) · [External-array model](../../scope/fixed-tape.md)

## A stopped sample can leave ordinary mass unread

Take four equal pool weights, an empty window, and independent uniform marks on four atoms. Query threshold four and proceed to threshold two only when the first test returns no rows. Direct enumeration of all 256 tapes gives $\mathbb E Z=91/64$. Always issuing the second test would give expected union size two. Drawing a fresh independent tape for that second test under the same stop would give $209/128$. The exact stopped set is empty on $1/16$ of tapes, in which case all ordinary attention mass is outside the returned IDs. The HT denominator at this stop averages $155/32$ against the physical denominator four. Returning exactly the right sampled rows preserves Li’s observations. Fixed-level unbiasedness by itself does not pass to arbitrary stops. [Independent enumeration](check.py) · [Exact receipt](receipt.json)

The ordinary-mass separation also fits a 128-row pool and a 64-row exact window. With equal logits, an eight-bit iid grid and a preassigned raised threshold 128, the expected number of pool hits is one. With probability $(127/128)^{128}>1/4$, no pool row is returned and the window accounts for only one third of ordinary mass. If all the values are identical, the exact window value alone already gives zero output error. K3 requires sound ordinary-mass bounds on disjoint unopened regions for every group head, an exact-scan fallback when necessary, a charged p95 key-side comparison on the pinned decoder traces, and separate index space and append work. [K3’s disjoint-region and pinned-trace criterion](../../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

## The output theorem and its predecessors

For finite BF16 values, the separately reviewed deterministic issuer bounds the error of its actual FP32 vector strictly below $0.019M_h$ whenever the original softmax-weighted value RMS $M_h$ is positive. It emits numerical zero when $M_h=0$. Rational values of width $b_V$ have the same decoded-error guarantee on a grid of spacing $2^{-b_V-20}$ with signed output fields of $2b_V+22$ bits. A single row of value $2^{-200}e_1$ illustrates why growing values require a different word-format statement. At that magnitude, zero is the closest binary32 output. The $2b_V+22$ width includes the actual positive endpoint of the specified symmetric clamp. The input numerator has magnitude at most $2^{b_V}-1$, so every true output coordinate has this upper bound, too. An upper clamp of $2^{b_V}-s$ still contains every true coordinate and fits the adjacent narrower signed field at the same scale. The fixture thus identifies a format choice rather than a universal width lower bound. A third issuer uses a paid pre-mark threshold and an a priori 5%-RMS, 5%-group-failure guarantee. Its expected pool-hit budget of $H2^{18}$ per head is large. These results give explicit instances of the written K criterion with original physical inputs, aligned reads, metadata costs and tolerances. [K criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [BF16 issuer review](../shallow-issuer/review.md) · [Growing-value issuer review](../rational-values/review.md)

Gupta, Huang, Saha, Xu and Ye’s ICLR 2026 Lemmas 3.5 and A.4 already preprocess value-weighted key monomials and support fixed-dimensional sublinear per-query arithmetic for additive outputs within the prescribed bounds. The finite input coordinate gap lets sufficiently accurate additive outputs meet an original-RMS word target. Huang and Chen give a rational bit-complexity *batch* theorem with a separate additive $n$ term at $m=1$. Both papers establish prior fixed-dimensional attention results. Afshani and Phillips’ Lemma 3 already assumes a constant-cardinality-factor range superset and sampling from it. The independent sparse-range calculation shows why a norm prefix alone fails to provide this premise on arbitrary inputs. These sources limit priority claims to the documented charged composition and its output interface. [ICLR proceedings, pp. 9 and 19](https://proceedings.iclr.cc/paper_files/paper/2026/file/8a01099096c85890b1d1aff3c6b4ea56-Paper-Conference.pdf) · [Huang and Chen, Theorem 1.1](https://arxiv.org/abs/2611.06055) · [Independent range-sampling scope check](range-scope/review.md) · [Earlier synthesis and subset-sampling precedents](../synthesis/review.md)

## What the native measurements support

I independently assembled the cold complete bills from the numerical source ledgers for both texts. The progressive bill charges the prefix descriptor, directory, mandatory compressed high packets, 128 bytes per acquired low line, the norm metadata where used, and original K/V. The eager bill uses its cheapest tested whole-index layout on its own wire. The full-key controls pay either raw K or the smaller of the raw and compressed K streams, then only the values needed by their criterion. I compared first-level expectations as exact rational numbers and checked the ordered per-head ID/output digests at each matched deterministic stop. The source-level replays and original-word model checks are supplied by the independent native reviewers. [Ledger reconstruction](check.py) · [Exact totals and comparisons](receipt.json) · [Development review](../local-envelope/review.md) · [Root’s material control reproductions](../root-controls/README.md)

| Comparison, each over 12 two-head calls | Development text | Separate text |
| --- | ---: | ---: |
| First-level candidate bill beats globally packed eager | 8 | 9 |
| Ordinary gate plus K beats raw full K | 12 | 11 |
| Complete ordinary-mass, mass-only RMS, or value-aware RMS bill beats globally packed eager, for each criterion | 0 | 0 |
| Complete value-aware RMS bill beats raw full K plus selected V | 6 | 4 |
| Complete value-aware RMS bill beats losslessly packed full K plus selected V | 3 | 2 |

On the second text, both RMS criteria acquire every low line in all 12 calls. The value-aware output certifies the distinct ordinary 1/40 mass criterion on only 20 of 24 heads. The frozen policy preceded evaluation on the second text, whose capture had already been collected. The detached reviewer reports seeing one headline after constructing the original independent reader and before inspecting the new arrays or receipts. The separate capture reviewer recovered all 12 native K/V prefixes and 24 queries and checked all 560 SDPA calls. Both texts use one Qwen3-0.6B model and overlapping teacher-forced prefixes. This panel measures cold bytes, with a linear high-plane scan. Native latency and original SmolLM3 pinned p95 remain unmeasured. [Frozen design and capture](../../heldout-native/README.md) · [Capture replay](../heldout-capture/review.md) · [Reader replay and disclosure](../heldout-reader/review.md)

## Publication status

The recorded publication attempt reported HTTP 403 for a Git-data write and the PR comment. This review used the local checkout and its recorded digests. Remote publication and the original missing SmolLM3 native archives are separate issues. I verified the research content independently of the delivery bundle, whose final assembly was still pending during this review.

## Reproduction

Run the following from the repository root with Python 3 and assertions enabled.

~~~sh
set -o pipefail
P=artifacts/kv-cache-reuse/li-k-search
R="$P/review/final-synthesis"
python3 -B "$R/check.py" | diff -u "$R/receipt.json" -
sha256sum -c "$R/inputs.sha256"
(cd "$R/range-scope" && sha256sum -c SHA256SUMS)
sha256sum -c "$R/SHA256SUMS"
~~~
