# Certified attention on paid monotone key orders

A paid slope header can certify a common key order for a supplied 128-coordinate query. On every passing prefix, adaptive rank intervals and exact signed value-prefix checkpoints give an actual FP32 attention vector within **0.039 times the dense attention-weighted RMS**. Query work and backing reads are polylogarithmic for polylogarithmic key/query precision, including arbitrarily large score spans. Four heads on a shuffled 65,536-row full-affine-rank synthetic BF16 path read **438,912 B** with a 527,104 B index, compared with **33,554,432 B** for dense reads of the same keys and values. The figures refer to one checkpoint every 64 ranks. [Adaptive prefix proof and comparison](prefix.md)

Two related constructions explain the tradeoffs. Fixed partitions based on both rank and value energy return deterministic FP32 outputs using only mean summaries. Ranked upper envelopes instead recover Li's explicit shared perturbed hits at requested thresholds, with a cost that depends on the expected hit count. The order check is a real restriction in all three cases. [K criterion](../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Li, §§4, 7, A.9 and F.2](https://arxiv.org/html/2610.24991v1)

## Inputs and order certificate

Use dimension 128 and a fixed number of heads. At a nonempty prefix of length $n$, the original physical queries and keys are $2^{-133}Q$ and $2^{-133}K_i$, with signed integer coordinates of unrestricted magnitude. The value vectors $v_i$ are original finite BF16 value vectors. The dot in integer units is $A_i=Q^T K_i$. Put

$$
 w_i=\exp\big((A_i-\max_j A_j)/(2^{266}\sqrt{128})\big),\quad
 D=\sum_iw_i,\quad o=\sum_iw_iv_i/D,\quad M^2=\sum_iw_i\lVert v_i\rVert^2/D .
$$

A query receives its own operands and a published prefix handle. The implementation charges distinct aligned 128 B lines from the retained source and the index, with in-call retention. Input operands, output stores, entropy where applicable, writer traffic, and verifier-only reads are identified separately.

For each immutable chronological block the writer sorts rows by the exact sum of the key coordinates, breaking ties by original row ID. An alternative public sorting direction is possible. In this ordering, for every nonzero consecutive difference $a=K_{i+1}-K_i$ let $u=a/\lVert a\rVert_\infty$. For each coordinate store the least $\lfloor4096u_j\rfloor$ and largest $\lceil4096u_j\rceil$ over these differences. A block with only equal keys stores all zeros. All 256 bounds fit signed 16-bit words. For the purchased lower and upper words $L_j,U_j$, compute exactly

$$
 L(Q)=\sum_j\min(Q_j L_j,Q_j U_j),\qquad
 U(Q)=\sum_j\max(Q_j L_j,Q_j U_j).
$$

If $L(Q)\ge0$, the original scores are nondecreasing in the published order. If $U(Q)\le0$, they are nonincreasing. This follows by multiplying the exact enclosure of $4096Q^Tu$ by $\lVert a\rVert_\infty/4096>0$. Equal keys satisfy both weak orderings. If both tests pass choose one defined orientation. The two physical orientations stored below let the reader put the greatest score first. If either direction passes in every root, the largest of their first dots is the true global maximum. The prototype selects a charged dense path for a head when a root fails both tests.

The condition admits full-dimensional, duplicate-free families with growing magnitudes. In physical coordinates choose increments

$$
 k_{i+1}-k_i=(256,\xi_i),\qquad \xi_i\in\{-1,0,1\}^{127}
$$

independently or adversarially. Start at zero. The sum of coordinates strictly increases, including across any skipped ranks. For each positive-length gap the normalized first coordinate is one and the other coordinates lie in $[-1/256,1/256]$. The grid represents both endpoints exactly. Every query satisfying $256|q_1|\ge\sum_{j>1}|q_j|$ passes in every subsequence, including a forest built after arbitrary physical shuffling. Choosing increments first with $\xi=0$ and then the 127 coordinate unit vectors ensures affine rank 128. All subsequent increments are unrestricted within the family. At fixed full-dimensional $q$ in the strict positive cone, score span grows linearly in $n$, and the largest integer key coordinate uses $O(133+\log n)$ bits in the required units. The anchor coordinate dominates the successive increments. Full affine rank therefore coexists with strongly directional geometry. The native cycling-axis fixture below has a different gate. On the complete root at each of the three reported powers of two, every individual coordinate step occurs. Its passing set is exactly the union of the nonnegative and nonpositive query orthants, including their boundaries. Every query with both a strictly positive and a strictly negative coordinate fails on that root. For independent symmetric nonzero coordinate signs the passing probability of this particular native gate is $2^{-127}$. Actual decoder incidence of these orders has not been measured here.

## Prefix counts and value energy

In one certified descending order write $E_t=\sum_{i\le t}\lVert v_i\rVert^2$, with $E_0=0$. Fix $\eta=1/64$. Starting immediately after endpoint $a$, close a block at the first rank $r>a$ for which $r-a>\eta a$ or $E_r-E_a>\eta E_a$, or at the last rank if neither occurs. A crossing row belongs at the **end** of its block. Consequently every proper prefix $a<t<r$ satisfies

$$
 t-a\le\eta a\le\eta t,\qquad E_t-E_a\le\eta E_a\le\eta E_t .
$$

The first row forms a singleton from the count test. The rule also handles a zero-energy prefix and arbitrarily large single-row energy jumps. The writer stores a positive block count, the key at the last rank, and the round-to-nearest-even FP32 representation of that block's exact arithmetic mean value. It repeats the partition in the opposite orientation.

The number of completed blocks in either direction is

$$
 O\big(1+\log_{1+\eta}(n+1)+\log_{1+\eta}(1+E_n/E_{\rm first})\big)
$$

when $E_{\rm first}$ is the first positive cumulative energy. Omit the last logarithm if all values vanish. Charge each nonfinal block to a threshold it crosses. After the initial zero-to-positive transition, each charged crossing multiplies its cumulative statistic by more than $1+\eta$, and both statistics are nondecreasing. In units $2^{-266}$ of squared value, a positive cumulative energy is at least one and the total is less than $128n2^{522}$. The bound thus costs $O(\eta^{-1}(1+\log(n+1)+529))$ blocks per root for BF16 values. This logarithmic exponent-range cost is independent of key/query magnitude. The stated finite examples have far fewer blocks than this worst-case estimate.

For the main estimate first give every row of a block its last weight $w_r$ and use exact block means. Let $\widetilde D,\widetilde N$ be the resulting sums and $Q_V=DM^2$ be the true weighted energy. Write $w_{m+1}=0$ at the end of each chain of length $m$, $d_t=w_t-w_{t+1}\ge0$, and $b(t)$ for the last completed endpoint at or before $t$, or zero. Summation by parts gives

$$
 D=\sum d_tt,\quad \widetilde D=\sum d_t b(t),\quad Q_V=\sum d_t E_t .
$$

Here and below sums run over each root's own ranks. At cutoff $t$, the true and summarized value-prefix sums differ only on $(b(t),t]$. Vector Cauchy–Schwarz bounds their difference by $\sqrt{(t-b(t))(E_t-E_{b(t)})}\le\eta\sqrt{tE_t}$. Summing against $d_t$ and applying Cauchy–Schwarz a second time gives

$$
 0\le D-\widetilde D\le\eta D,\qquad
 \lVert N-\widetilde N\rVert\le\eta\sqrt{DQ_V}=\eta DM .
$$

This is valid for every decreasing sequence of weights in each chain. It permits an arbitrarily steep score cliff, and the same published blocks work for all passing queries.

### Numeric issuance

For the actual computation put $p=\operatorname{bitlength}(n)+32$. The reader uses a nonnegative integer coefficient $c_r$ at each endpoint such that

$$
 0\le w_r-2^{-p}c_r\le 2^{1-p}.
$$

It first buys the exact maximum as above. The existing integer routine compares large deficits with a cutoff before approximating the exponential on a bounded reduced argument. Its bit work is polynomial in $b+\log(n+1)$, where $b$ is the maximum supplied key/query magnitude bit width. Maximizing endpoints receive coefficient $2^p$. Integer sums are exact. [Coefficient and nearest-word routines](../../rolling-pilots/length-scaled-regions/dyadic/terminal.py) · [Arithmetic proof](../../rolling-pilots/length-scaled-regions/dyadic/issuer-proof.md)

Let $a_i=2^{-p}c_r$ on a block, $D_*=\sum a_i$, and $E_j=\sum w_i v_{ij}^2/D$. The additional rowwise deficit $w_r-a_i$ is dominated by $w_i$ and has total at most $2n2^{-p}<\epsilon D$ with $\epsilon=2^{-31}$, since $D\ge1$. Its signed numerator has norm at most $\sqrt\epsilon DM$ by weighted Cauchy–Schwarz. In particular $D_*\ge(1-\eta-\epsilon)D>0$.

Write $m_B$ for the stored FP32 vector and $\mu_B$ for the exact block mean. Each nonzero finite BF16 coordinate has magnitude at least $2^{-133}$, hence $|\mu_{Bj}|\le 2^{133}\overline{v_j^2}_B$ and $\mu_{Bj}^2\le\overline{v_j^2}_B$. Near zero the distance to the nearest FP32 word is at most both $2^{-150}$ and $|\mu_{Bj}|$. In the normal range it is at most $2^{-24}|\mu_{Bj}|$. Thus

$$
 \lVert m_B-\mu_B\rVert \le \kappa\sqrt{\overline{\lVert v\rVert^2}_B},\qquad \kappa=2^{-17/2}.
$$

The means remain within the finite BF16 coordinate box. Cauchy–Schwarz shows replacing exact block means by stored means changes the numerator by at most $\kappa\sqrt{D_*Q_V}\le\kappa DM$. Calling the exact rational mean of stored vectors $y$, use $\lVert o\rVert\le M$ to obtain

$$
 \lVert y-o\rVert/M\le
 \frac{2\eta+\sqrt\epsilon+\epsilon+\kappa}{1-\eta-\epsilon}\quad(M>0).
$$

Finally round $y$ exactly to nearest-even FP32, returning its words $x$. Since zero is another FP32 candidate, $|m_{Bj}|\le2|\mu_{Bj}|$. Taking the weighted mean of these bounds gives both

$$
 |y_j|\le 2^{134}(D/D_*)E_j,\qquad |y_j|^2\le4(D/D_*)E_j .
$$

For subnormal rounding use $\mathrm{dist}(y_j,\mathrm{FP32})^2\le 2^{-150}|y_j|$, and for normal rounding use the relative bound. Summation yields $\lVert x-y\rVert\le 2^{-8}\sqrt{D/D_*}M$. Consequently

$$
 \lVert x-o\rVert \le
 \left(\frac{2\eta+\sqrt\epsilon+\epsilon+\kappa}{1-\eta-\epsilon}
       +\frac{2^{-8}}{\sqrt{1-\eta-\epsilon}}\right)M <0.039M .
$$

When $M=0$, all visible values are zero and the emitted vector is zero. The certificate covers every passing head simultaneously and allows the next query to depend on earlier results. At a gate failure the prototype buys all original rows for that head and applies the same lowered-weight and exact rounding procedure to singletons. Then the rank approximation error vanishes. The 0.039 bound also covers that branch.

## Rank envelopes for Li's actual hits

Give each row one fresh independent continuous $U_i$ uniformly distributed on $(0,1)$ for this call, shared over heads and levels. A row is in the mathematical sample for head $h$ iff $U_i\le f_{hi}=\min(1,w_{hi}/\tau_h)$. In a descending chain partition the one-based ranks into $[2^j,\min(2^{j+1}-1,m)]$. Buy the first weight in each rank block as an upper envelope. For any nonincreasing $f_i\in[0,1]$, let $g_i$ equal its first value on each block. At every height $t$, if the true superlevel prefix ends at rank $k\ge1$, its envelope ends no later than $2k-1$. A zero superlevel count stays zero. Integrating the counts over height proves

$$
 \sum_i g_i\le2\sum_i f_i.
$$

The constant approaches two for a step after rank $2^j$. Sorted subset sampling and geometric skips are established techniques. The additional ingredients here are the paid cone check, variable-precision score evaluation, an appendable row-ID order, and one shared mark field across differently oriented query heads. [Bringmann and Panagiotou, *Efficient Sampling Methods for Discrete Distributions*](https://people.mpi-inf.mpg.de/~kbringma/paper/J2017ALGO-2.pdf)

On each root merge the two directional sets of rank endpoints for the heads actually present. There are at most $O(\log(m+1))$ disjoint cells. For each head the score maximum in the cell is one of its two endpoints. Refining a rank block cannot increase its envelope total. The single cell mark cutoff is the maximum capped probability of the currently active heads. A nondecreasing stored cutoff suffices even when a head retires. Higher future cutoffs expose only surviving marks in that cell. Recheck earlier candidates against all active heads. A sorted rank maps through the purchased original-row-ID table to its source key and, on a hit, its source value. With a fixed deterministic window one may keep that window apart, purchase its keys/values and include its maximum in the head shifts. The executable uses an all-pool protocol with no local window.

For fixed terminal thresholds (or the deepest predeclared rates dominating a predictable stopping schedule), let

$$
 L=\sum_h \sum_{i\in P}\min(1,w_{hi}/\tau_{h,*}) .
$$

The expected number of distinct *proposals* is at most $2L+O(1)$ for a fixed head count. The union bound over heads is applied before sampling and does not require headwise independence. For the finite envelopes use an upper approximation to each endpoint weight within $2^{1-p}$, clipped to one after dividing by the threshold. With $p\ge\lceil\log_2(n/\tau_{\min})\rceil+O(1)$ the additive overhead from all rows is bounded. Outward rounding each cell cutoff to a $P\ge\lceil\log_2 n\rceil$ binary grid adds at most one in total. This is an upper bound in terms of the terminal deterministic schedule. Conditioning that expectation on a favorable random stopping level would require another argument.

For fixed $J,H$, there are $O(\log^2(n+1))$ endpoint/region purchases over the forest. The ideal exact sparse implementation takes expected $O((\log^2(n+1)+L)\operatorname{poly}(b+\log(n+1)+\log^+(1/\tau_{\min})))$ bit work and backing accesses under independent fair bits and computable threshold enclosures of the stated polynomial cost. At a fixed region rate, a fresh mark below its cap is generated by inverse geometric gaps with directed powering and conditional-uniform handles. More precision is used on ambiguous comparisons. In a nonempty entry band of width at least $2^{-P}$, a further $t$ conditional bits and score-cut error at most $2^{-P-t}$ leave probability $O(2^{-t})$ of ambiguity for each fixed external cutoff. For gap inversion with at most $n$ positions, the union of its possible boundaries has ambiguous probability $O((n+1)^2 2^{-t})$. Start with $O(\log(n+1))$ bits and refine the *same* random prefixes. These tails absorb every polynomial precision cost in the unbounded almost-sure procedure. Finite dyadic thresholds suffice for the executable. Li's fixed fourth-root-of-two grid can be enclosed by rational integer power comparisons before division. The supplied $\log^+(1/\tau_{\min})$ bound concerns thresholds used by Li here $(\tau\le1)$. A generalized input must also pay for its representation, evaluation, number of levels and any separate scheduling computation. [Conditional law and directed gap arithmetic](../../rolling-pilots/length-scaled-regions/dyadic/receipt-proof.md)

The seeded executable uses the repository's guarded codec and reports **only completed exact mask comparisons**. The cited bound for an unbounded precision refinement is an almost-sure mathematical result. A fixed-bit replay can stop with an explicit precision failure and has no sparse sample to report on that branch. Finite pseudorandom seeds alone give no independent-uniform proof. No Li stopping criterion or confidence interval is implemented in this experiment. An unchanged first level on flat weights explicitly returns every row, even on a perfectly ordered chain. A fast deterministic attention output on that example does not materialize the Li sample.

## Charged publication and work

For a prefix maintain one immutable root per occupied binary digit of $n$. On a carry rebuild from original rows. Pay to ingest the incoming K/V, write retained source, read the old directory and all participating rows, sort the new root, compute both complete prefix-energy partitions, write endpoints, means, slope metadata, sorted rank-to-raw mapping, and publish the new directory. The old published snapshot remains usable while a reader holds it. Stable per-root handles avoid moving surviving roots. Every source row participates in at most $1+\lfloor\log_2 n\rfloor$ sealings over all prefixes through $n$. Integer sort keys, differences, counts, prefix sums, square norms, aggregate means, endpoints and addresses have $O_{128}(b+\log(n+1)+1)$ bits. This gives deterministic total $O(n\operatorname{poly}(b_K+\log(n+1)))$ construction work, amortized polylogarithmic for polylogarithmic key precision. A single carry can reseal the whole prefix.

With $B_*=O(\eta^{-1}\log(n+1)(\log(n+1)+529))$ stored blocks across both orientations and all roots, the live index uses $O(n\lambda+B_*[d(b_K+32)+\lambda]+d\log(n+1))$ bits at $d=128$, where $\lambda=1+\log(n+1)+\log(b_K+1)$. This includes both a row ID and an actual source byte offset per rank for variable-width self-delimiting source keys. A raw prefix occupies $O(nd(1+b_K))$ bits when both exact key records and the native BF16 values are retained. The rank-to-original mapping accounts for the $n\log(n+1)$ term. The deterministic reader can omit that mapping if only the attention output is needed. A query buys root descriptors and slope bounds, then at most $B_*$ records, plus the input operands and output. Query arithmetic and line count are polynomial in $b+\log(n+1)$ at fixed $\eta,d,H$. Neither reader uses free score bounds, free value energies, or a free ranking supplied at query time.

The native prototype uses 32-bit counts and physical row IDs, 64-bit offsets, 256-byte keys, 512-byte FP32 mean vectors and 772 bytes per packed count/key/mean record. A raw K/V row is 512 bytes. Both directions and the rank map are resident in every reported result. The finite code accepts arbitrary integer query widths. Its stored keys are native BF16. For growing key widths the theorem uses actual self-delimiting integer arrays and their offset/header costs. No variable-width key throughput is inferred from the native implementation.

## Reproducible synthetic checks

Run from the checkout root with Python 3.12 and NumPy. `-B` suppresses bytecode files.

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/alternatives
OPENBLAS_NUM_THREADS=1 python -B "$P/chain_replay.py" --output "$P/chain-receipt.json"
OPENBLAS_NUM_THREADS=1 python -B "$P/hits.py"
OPENBLAS_NUM_THREADS=1 python -B "$P/prefix_compare.py"
~~~

The native fixture starts at the same positive BF16 word on every coordinate. Each successive key advances one coordinate to its next BF16 word, cycling the axis. The first 128 differences have an invertible diagonal matrix. All keys are distinct. The value stream includes signed coordinates, a rank-dependent mean and sparse energy spikes. A fixed permutation shuffles complete raw K/V pairs before publication. Four supplied queries include both signs of the order and two magnitudes per orientation. The dense verifier buys the whole original source **after** the paid output is frozen, builds exact integer dots with a separate decoder, and encloses every exponential by independently directed Decimal bounds. It checks the actual emitted words against real dense attention using an upper norm bound divided by a lower dense mass/energy product. The table counts cold 128-byte backing lines shared by the four heads, with all instrumentation and dense observers outside the reader. [Packed reader and writer](chain.py) · [Fixture and dense verifier](chain_replay.py) · [Numeric receipts](chain-receipt.json)

| Rows | Forward one-head reads | Reverse one-head reads | Four-head shared reads | Dense shared K/V reads | Resident index including two orders and rank map |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 237,696 B | 239,232 B | 476,288 B | 2,097,152 B | 492,672 B |
| 16,384 | 306,432 B | 309,504 B | 615,296 B | 8,388,608 B | 680,832 B |
| 65,536 | 375,168 B | 377,472 B | 752,000 B | 33,554,432 B | 1,014,144 B |

The fixed-summary reader buys zero original rows on each passing call. Across the twelve named in-cone outputs its largest directed error bound is 0.004004 times the dense weighted RMS. The adaptive checkpoint reader improves these total traffic figures. It purchases some original K/V rows in exchange for reading less stored summary data. [Matched prefix comparison](prefix.md) At 65,536 rows the stronger query has score span 233.33557. A mixed-sign 4,096-row query fails both slope tests and buys 2,097,792 B, including its 640 B of prefix and gate metadata. Both methods also receive 256 B per native query and store 512 B per output. The four-head advantage assumes the bought summary lines can be retained or staged and does not measure working-array or hardware traffic. The writer receipt separates input, retained source, all seal reads, summary outputs and directory traffic. It also prices the compact fixture export used for deterministic hashes. At 259 appends the replay actually seals 515 roots including retired roots, reads 1,182,208 B of original rows during seals, writes 3,731,712 B of summary/rank data, reads 74,112 B of old directories and publishes 74,368 B of new ones. The startup costs at that size are material. The larger panels report the cost to seal the displayed prefix roots, with full-history maintenance justified by the preceding bound.

The hit experiment uses four stronger BF16 queries on 16,384 rows. Its three dyadic levels are $1,1/2,1/4$, with the active heads declared in the receipt. The reader buys 4,096 B of metadata and rank-map lines, 244 native keys, and 152 native values. Its 105,472 B of backing reads compare with 8,388,608 B dense, plus 2,752 B of entropy purchases (2,816 B in an aligned contiguous entropy stream). It installs 217 candidate slots across 27 common rank cells. A separate completion of the same conditional tape checks all 147,456 active head/row/level decisions. The scheduled expected proposal count is at most 224.807, compared with at least 203.945 when the headwise expected terminal sample sizes are added. On a separate uniform 1,024-row input the first level buys all 1,024 keys and values, costing 529,024 B versus 524,288 B dense. These are requested-level membership experiments, without per-head Li certificate stopping or wall-clock claims. [Progressive shared-mark reader and checker](hits.py) · [Seeded mask and traffic receipts](hit-receipt.json)

## Boundaries and alternatives

* **Rank without energy.** In an 8,192-row certified descending order, the count-only rule with $\eta=1/64$ reaches $a=4148$, followed by a 65-row block. Give its first $k=64$ rows value $+1$ and all other rows zero. Give the first $a+k$ rows score zero and every remaining row score $-512/\sqrt{128}$. A single native BF16 key/query coordinate suffices. Put $t=\exp(-512/\sqrt{128})<2^{-32}$ and $n=8192$. The true output and squared RMS both equal $k/(a+k+(n-a-k)t)$. The count-only endpoint approximation outputs $kt/(a+(n-a)t)$. Its normalized error exceeds 0.12. With energy included, the first nonzero value after a zero-energy prefix closes a block. The packed count/energy reader on this same input has directed error below $3.151\times10^{-9}M$. [Control and emitted-word receipt](chain-receipt.json)
* **A cone test can reject true order.** Two consecutive normalized increments $(1,1,0),(1,0,1)$ have true dots $1/4,1/4$ under $q=(-3/4,1,1)$. Their coordinate box gives $[-3/4,5/4]$. These increments can occur in the sum-sorted path starting at zero. A paid fallback is essential for this gate.
* **Fixed-degree moments.** The repository already gives a signed binomial witness with identical key distributions and all value mixed moments through degree $r$, and opposite dense outputs of magnitude $M\tanh(\sqrt2)^{r+1}$ for native BF16. Here all value norms are one, so the same numerical obstruction applies to Li's weighted RMS. For degrees 2 and 3 its radii exceed 0.70 and 0.62. Even one uncompressed degree-3 symmetric tensor of FP32 value features at 128 dimensions occupies $512\binom{131}{3}=187,466,240$ B, more than the entire 65,536-row native cache in this comparison. These facts concern a fixed global moment table, with unrestricted scores and raw full-dimensional features. Low-dimensional or local polynomial expansions can pay on restricted inputs. Polynomial approximation in bounded-entry attention, streaming softmax summaries, and geometric stream summaries for monotone decay have extensive prior work. The present value-energy calculation uses the weighted RMS, signed value vector, and a paid query-dependent order. [Existing sharp fixed-degree construction](../../../../records/819bd48d-30a9-4dfd-8664-33089660eea4.md) · [Alman and Song](https://arxiv.org/abs/2302.13214) · [Chen et al.](https://arxiv.org/abs/2606.07205) · [Cohen and Strauss](https://www.cs.cmu.edu/~srini/15-829/readings/CS03.pdf)

These are conditional alternatives to the general fixed-dimensional halfspace index. Their stronger ordering assumption gives small measured counts on the specified synthetic input. The forcing example, failed gate, and finite writer costs preclude extrapolation to a captured decoder or the full Li stopping pipeline. A natural next test is whether a causally chosen small collection of key orders certifies a useful fraction of held-out native queries after charging every failed header and every retained permutation. [General paid-query result](../../rolling-pilots/length-scaled-regions/paid-query/precision.md)
