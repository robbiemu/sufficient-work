# Expanded search on Li's candidate index and certified KV reads

This round gives a constructive, output-sensitive answer to the **fixed-dimensional candidate-retrieval subproblem** in Li's question. It returns the original sampled row identities under one coordinated random tape, including levels selected by an adaptive stopping procedure. Growing rational coordinate widths remove the finite-key-alphabet ceiling. The full geometric construction remains impractical; the native experiments below do not show a serving improvement. [Exact integer-law proof](canonical/proof.md) · [Rational extension](rational-inputs/proof.md) · [Li, §7 and Appendix A.9](https://arxiv.org/html/2610.24991v1)

The broader search also changed the assessment of the original K result. Earlier fixed-dimensional attention algorithms already provide the qualitative sublinear output bound. Native BF16 values permit their sufficiently accurate additive outputs to meet the original weighted-RMS and actual-FP32 target. The repaired manuscript therefore presents a paid construction and numerical composition with controls. It makes no first-result claim for fixed-dimensional sublinear attention. [Prior-work correction](../rolling-pilots/length-scaled-regions/paid-query/related-work.md) · [Independent review](../rolling-pilots/length-scaled-regions/paid-query/review/revision/additive-rms.md)

## What the results establish

| Direction | Established result | Limit that matters |
| --- | --- | --- |
| Coordinated Li candidates | Exact reached hit sets, original identifiers and dots, with expected cost proportional to a geometric term plus the reached output size | Fresh independent row marks; a prescribed hash seed is a different contract; large hit sets still cost linear work |
| Growing rational inputs | Any fixed query exponent above $127/128$ in dimension 128; all maxima, cuts and comparison precision paid | Dimension-dependent compiler and partition constants are enormous |
| Independent finite-bit marks | Exact finite-grid set law when $2^B\ge n$, with a separately proved finite-grid HT output guarantee | Independence is assumed; the output issuer uses a paid pre-mark threshold, not Li's empirical stopping rule |
| Ordinary categorical samples | 18,585 draws per head suffice for four actual FP32 outputs at 5% original RMS and 5% call-wide failure | Different row law from Li; a priori probability statement rather than realized missed-mass certification |
| Paid order and projection summaries | Conditional deterministic output certificates and substantial synthetic read reductions | The new native screen rejects all 24 selected queries |
| Value-norm sampling | Lower accepted-draw budgets and explicit scalar-summary alternatives | Ordinary code-energy sampling wins most matched native comparisons |

No editorial decision resolving K or K3 is included. The result records and independent reviews preserve the distinction between the written K certificate criterion, K3's ordinary missed mass and pinned traces, and Li's particular sampled-hit interface. [K criterion](../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [K3 criterion](../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

## The exact retrieval theorem

Fix dimension 128 and a fixed number $H$ of heads. Let keys and queries have rational coordinates whose numerators and positive denominators fit in $b_K$ and $b_Q$ bits. Thresholds have descriptions of at most $b_\tau$ bits in a fixed encoding class. That class must admit a uniform polynomial-bit algorithm for absolute enclosures of $\log\tau$, including its integer part. Set $b=\max(1,b_K,b_Q,b_\tau)$. Values, when an output is issued, are finite BF16 vectors. For each head define

\[
 w_{hi}=\exp\!\left(\frac{q_h^\top k_i-\max_j q_h^\top k_j}{\sqrt{128}}\right),
 \qquad p_{hij}=\min(1,w_{hi}/\tau_{hj}).
\]

Before the call's random bits, fix the current prefix, queries, addressed window $R$, and at most $G$ positive nonincreasing thresholds per head. The thresholds may depend on the supplied data, with that computation charged. In the ideal theorem the row marks $U_i$ are iid Uniform$(0,1]$, shared across heads and levels. The target sets are $S_{hj}=\{i\notin R:U_i\le p_{hij}\}$. A controller may request later levels and stop using previously exposed results. Returning their identifiers and dots preserves the mathematical stopping inputs; numerical evaluation of an empirical stopping rule and any dense fallback have their own charged costs.

For any fixed rational $127/128<\beta<1$, the index reports exactly the reached sets and their original identifiers and exact dots, almost surely, in expected bit work and aligned 128-byte backing accesses

\[
 O\!\left((n^\beta+|R|+\mathbb E Z)
       \operatorname{poly}(b+\log(n+1)+HG)\right),
\]

where $Z$ counts distinct pool identifiers in the union of **reached** sets. The index uses $O(n(b_K+\log(n+1)))$ additional bits. For every fixed append history, expected total construction work through the prefix is $n\operatorname{poly}(b_K+\log(n+1))$, including failed trials and binary-carry rebuilds. Every published tree passes a deterministic validity check and supports all future rational queries, including wider ones. A single append may rebuild a large block. [Partition proof](partition/proof.md) · [Independent partition audit](review/partition/review.md) · [Complete rational statement](rational-inputs/proof.md)

For continuous independent marks, positive rational thresholds, rational logarithms and the default $2^{-j/4}$ grid also permit exact deterministic heavy/light labels. The log-enclosure hypothesis alone suffices for almost-sure stochastic hit decisions but can encode an undecidable deterministic equality for a separate heavy/light label. Finite $B$-bit marks require an exact polynomial-bit comparator against their atoms; the supplement explicitly proves it for ordinary rational thresholds and the default grid, or assumes it for another encoding. Finite-mark costs replace $b$ by $b+B$. The input class matters. [Threshold comparisons and counterexample](review/canonical/review.md)

One available exponent is $255/256$. At 65,536 rows the power term alone is about 95.76% of linear work, before every logarithm and dimension-dependent constant. This calculation is not a runtime prediction. An unspecified $\mathbb E Z=o(n)$ is also insufficient by itself: a polynomial logarithmic factor can consume that saving. Polylogarithmic widths and grid size, a bounded window, and $\mathbb E Z=O(n^{1-\epsilon})$ for a fixed positive $\epsilon$ suffice for sublinear expected work.

### Why the construction can skip unexamined rows

The writer stores an exact geometric index with a common ordering of source identifiers. A halfspace traversal returns disjoint spans in that ordering. A query obtains logarithmically many score cuts per head and level, then sweeps all their endpoints. Because every pass refers to the same line of source slots, refinement adds endpoints; it does not multiply the numbers of geometric cells.

Each resulting span has one constant dyadic upper inclusion probability per head and level, with $p\le c\le3p+\gamma$ and $\gamma=2^{-\lceil\log_2(n+1)\rceil}<1/n$. Geometric gaps propose addresses without scanning the span. Every proposed key is bought and tested against its exact probability using directed arithmetic and fresh random bits. Under continuous marks even an astronomically small positive weight remains eligible; it is not silently truncated. Finite-grid marks can assign zero probability below their smallest atom, and their separate theorem accounts for that change.

Sharing marks across levels requires conditioning. If a row survived cutoff $s$, it enters at a raised cutoff $t$ with probability $(t-s)/(1-s)$. A new entrant receives a mark uniform on $(s,t]$. The same mark is retained for all heads and levels. The proof bounds proposal overhead simultaneously over the preassigned grid before taking a data-dependent stop. It therefore charges the output actually reached, not the unrequested terminal grid. [Exact shared law](canonical/proof.md) · [Independent stopped-transcript check](review/canonical/review.md)

For a small example, raise a row's cutoff from $1/4$ to $1/2$. It is in both sets, only the second, or neither with probabilities $1/4,1/4,1/2$. After surviving the first cutoff, its chance of entering the second is $1/3$. Resampling independently at the two levels would permit the impossible event “in the first but absent from the second.”

### Where the output-size condition bites

With a zero query (equal logits throughout both pool and window) and Li's default first threshold $\tau=1$, every pool row is a hit. No explicit exact reporter can return those identifiers in sublinear work. A uniformly bounded logit spread likewise gives a fixed positive lower bound on each inclusion probability at a fixed bounded threshold. This is a limitation of the requested output on that regime, not a flaw in the range index. [Stopping and output boundary](scope/stopping-boundary.md)

The same obstruction applies to a fixed fractional *expected missed-HT-mass* allowance at the first default level. Each true hit then contributes one unit of HT weight. If a candidate set misses at most $\eta D_P$ in expectation, it must report at least $(1-\eta)D_P$ true hits in expectation. For unit weights $D_P=|P|$, so even an approximate explicit reporter with fixed $\eta<1$ needs linear output. Raised thresholds or a sparse-score regime are necessary to make a uniform sublinear reporting claim meaningful.

The sparse condition is nonvacuous beyond a fixed key alphabet. The rational proof gives distinct bounded keys $k_i=e_1/i$ with $O(\log n)$-bit denominators. A query of size $O(\log n)$ makes the expected union over all 161 default levels smaller than two. The proof uses only local denominator products; forming a common denominator over the whole cache would introduce an unnecessary large integer. Alternatively, a paid upper bound on the normalizer allows a raised pre-mark threshold on flat or diffuse inputs. [Examples and exact maximum search](rational-inputs/proof.md)

## From retrieved sets to actual output words

Let $o_h$ be exact real softmax attention on the original values and let

\[
 M_h^2=\frac{\sum_i w_{hi}\|v_i\|_2^2}{\sum_i w_{hi}}.
\]

The target is error relative to $M_h$, not relative to $\|o_h\|$. Signed cancellation can make the latter arbitrarily smaller. All numerical claims concern actual FP32 coordinates; zero words are canonicalized to positive zero. They do not assert bit-for-bit equality with a particular dense floating-point kernel.

The signed-bin deterministic issuer remains within $0.036M_h$. A separate one-level HT issuer pays for a normalizer bound before choosing its threshold and limits expected hit count by $H2^{18}$ per head. It returns the 5%-RMS/5%-failure target without invoking Li's empirical stopping statistic. That budget is a large constant and can exceed practical context lengths. The finite $B$-bit extension explicitly pays the downward bias caused by flooring inclusion probabilities: for $2^B\ge n$, its actual output error is at most $0.049M_h$ (strictly below when $M_h>0$) on a group-wide event with failure below 0.045. [One-level proof](scope/one-level.md) · [Finite-mark supplement](rational-inputs/finite-marks.md) · [Fresh rational and finite-mark review](review/rational-finite/review.md)

Exact categorical sampling provides a different route to an output. A five-batch median with 18,585 accepted draws per head meets the four-head 5%/5% target. Its proof includes dyadic batch weights, the median moment bound and FP32 subnormal behavior. The matched deterministic signed-prefix comparator uses far fewer query bytes on the constructed ordered families. The categorical index is smaller. [Result](../../../records/126fa389-d853-4a7a-98cb-5a57cce2df61.md) · [Independent review](review/categorical/review.md)

The value-norm study investigates probabilities proportional to $w_i S_i$, where a two-byte $S_i$ rounds $\|v_i\|$ upward. Its 4,608-draw exact-tilt issuer needs a very accurate scalar normalization. At the native prefix sizes, the explicit geometric normalization construction would require roughly 4.5–5.0 million score cuts per head; those are counts from its formula, not timings of an implemented native geometric normalizer. An 8,192-draw quantized-score version reduces the cut count to 2,368–2,496 on the new captures. It avoids score-based proposal rejection after preparation; uniform integer tickets can still require fair-bit retries. A fresh reviewer reconstructed all three statistical and FP32 bounds and reproduced the two native/checker receipts. [Proof](norm-sampling/proof.md) · [Direct tickets](norm-sampling/direct.md) · [Independent review](review/norm-sampling/review.md)

The fair comparison is essential: ordinary sampling with a paid code-energy lower bound uses 4,261–4,730 draws on the selected native heads and wins expected source bytes on 11 of 12 two-head calls. Exact tilt's remaining advantage is 24.89 expected bytes, smaller than one 128-byte backing line. A single writer min/max summary certifies 8,192 ordinary dyadic draws on all 24 heads, and an energy-clipped universal alternative uses 9,216. The draw count alone does not rank these complete methods. The occupancy figures are floating-point expectations, not measured latency or directed byte certificates. [Competing summaries and clipping proof](norm-sampling/comparisons.md) · [Native comparison](norm-sampling/screen.md)

## Synthetic success and the native negative control

Paid signed sums and residual certificates work on nontrivial full-rank constructed inputs. At 65,536 rows, a projected-prefix example buys 291,200 B and an approximate-order scale-8 group buys 1,423,232 B, versus 33,554,432 B for their matched dense shared K/V. The same approximate-order rows at scale 64 instead cost 34,288,896 B after dense completion. Complete writer histories, index sizes, global-mean alternatives and preserved failures are in the [conditional-reader result](../../../records/0b264cf7-9b57-4cca-a3f0-e8ec4210bd1b.md).

The new native capture was designed before its gate decisions were observed. It uses Qwen3-0.6B, KV group zero, its two native query heads, layers 0/13/27 and four teacher-forced steps at roughly 4K and 16K context. All 24 heads fall back under the approximate-order, previous-order and fixed-axis projection readers. The approximate-order attempt adds 1.60–2.07% to dense traffic. A fresh independent model forward and detached backing ledger reproduce the deposited words and bills. [Native result](../../../records/762fec16-e8ad-48cf-bde3-e41961b3a002.md) · [Independent review](review/native-screen/review.md)

The exact dyadic SVD diagnostic tests ranks 1, 2, 4, 8, 16, 32, 64, 96 and 127. None of the 24 heads passes the actual residual-score condition at any tested rank through 96. Rank 127 passes on nine heads, but all 216 outward-box gates reject. A later exploratory Pearson-divergence check also fails at every tested rank through 96. This gives a reason to stop treating global key-only projection as an established practical route on these inputs. It does not rule out other models, local summaries or certificates that exploit values more effectively.

This public Qwen capture is not a substitute for the authenticated SmolLM3 Metal/CUDA archives needed by the original PR's equally packed split comparison. That comparison remains unmeasured. The new capture, its license/provenance and every negative result are included so the next experiment can start from the same bytes. [Capture guide](native-screen/README.md) · [Original missing-input requirement](../rolling-pilots/length-scaled-regions/paid-query/split-packing.md)

## Boundaries and prior work

Fixed dimension is substantial. A separate reduction under randomized Orthogonal Vectors hardness rules out a dimension-uniform truly sublinear query exponent across growing dimension, in the specified preprocessing and RMS model. This is a specialization and accounting exercise, not a new attention-hardness frontier. A supplied external random-mark array also has a separate linear-inspection barrier; that does not establish a lower bound for a specified arithmetic hash family or an index that already stores the marks. [RMS boundary](scope/rms-barrier.md) · [External-tape boundary](scope/fixed-tape.md) · [Independent scope review](review/scope_prior/review.md)

The underlying ideas have close predecessors. Gupta and colleagues already reduce fixed-dimensional attention to weighted halfspaces; Huang and Chen give a later rational bit-complexity batch result; Louver retrieves all rows above a score threshold. Geometric skipping and thinning occur in probabilistic-neighborhood and subset-sampling work, and coordinated PPS uses shared item uniforms. Exact categorical attention sampling and median-of-means also predate this round. The defensible contribution is the particular charged composition, its exact output interface, growing-precision arithmetic, stopping analysis and controls. A [fresh cross-direction literature and scope audit](review/synthesis/review.md) supports this qualified statement and identifies close general sampling predecessors, including *Subset Sampling over Joins*. It also records a simpler abstract range-sampling formulation. No claim of an exhaustive novelty search is made.

## Evidence and reproduction

Each subdirectory contains its statement, commands, frozen inputs and receipts. The independent reviewers use separate derivations, enumeration or backing interfaces where they could test the claim independently. Full geometric bounds remain mathematical proofs; finite component checks are not execution of the enormous dimension-128 compiler. No new Lean formalization is claimed.

| Topic | Author evidence | Fresh review |
| --- | --- | --- |
| Addressed shared law and lazy bits | [canonical](canonical/proof.md), [prototype](prototype/README.md) | [canonical review](review/canonical/review.md) |
| Effective partition and append writer | [partition](partition/proof.md) | [partition review](review/partition/review.md) |
| HT output and stopping boundary | [one level](scope/one-level.md), [stopping](scope/stopping-boundary.md) | [issuer review](review/issuer/review.md) |
| Rational coordinates and finite marks | [rational](rational-inputs/proof.md), [finite](rational-inputs/finite-marks.md) | [rational/finite review](review/rational-finite/review.md) |
| Categorical outputs | [categorical](categorical/replay.md) | [categorical review](review/categorical/review.md) |
| Conditional deterministic readers | [order](alternatives/prefix.md), [projection](projection/README.md), [approximate order](robust-order/README.md) | [order](review/monotone/review.md), [projection](review/projection/review.md), [approximate order](review/robust-order/review.md) |
| New native controls | [native screen](native-screen/README.md) | [native review](review/native-screen/review.md) |
| Value-aware and scalar-summary sampling | [norm sampling](norm-sampling/screen.md) | [norm-sampling review](review/norm-sampling/review.md) |

The remaining useful question is whether a cheaper geometric candidate primitive, or a value-aware certificate on the same original-word native inputs, can reduce the **complete** query and writer bill. Stronger theoretical exponent and sampling-oracle variants are being investigated separately. The present conclusions do not depend on those unfinished directions.
