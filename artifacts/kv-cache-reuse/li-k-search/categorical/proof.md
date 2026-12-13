# Exact softmax row draws and an FP32 attention certificate

A paid index can draw independent **original row identifiers with replacement** from each head's exact softmax law. On arbitrary fixed-dimensional lattice keys, the geometric preparation runs once per call. After preparation, one draw takes fewer than four proposals in expectation. With finite BF16 values and four heads, **32,768 draws per head** suffice for the ordinary sample mean. A coordinatewise median of five weighted batches uses **18,585 draws per head**. Each issuer returns actual FP32 words within 5% of the original attention-weighted RMS simultaneously on the four heads with probability greater than 95%. [Median proof and finite constants](median.md)

## Inputs and guarantee

Fix a nonempty append-only prefix of \(n\) rows, its published index and the current four queries before drawing this call's fair independent bits. Queries may depend on previous calls. The original physical keys and queries have 128 coordinates on \(2^{-133}\mathbb Z\). Their integer representatives are \(K_i,Q_h\). Let \(b_K\ge1\) bound key magnitude bit lengths and \(b\ge b_K\) also bound the query coordinates. Values \(v_i\) are original finite BF16 vectors of dimension 128. Define, for each head,

\[
 A_i=Q_h^\top K_i,\qquad a=\max_i A_i,\qquad C=2^{266}\sqrt{128},
\]
\[
 w_i=\exp((A_i-a)/C),\qquad D=\sum_i w_i,\qquad
 \pi_i=w_i/D,\qquad o=\sum_i\pi_i v_i,\qquad M^2=\sum_i\pi_i\|v_i\|_2^2.
\]

The maximum and the distribution range over **the whole prefix**, including recent rows. All weights are positive and some weight equals one. The exact-row sampler reports iid identifiers with probabilities \(\pi_i\) within each head. The constructions below can use disjoint fresh randomness across heads. The simultaneous output guarantee only needs the per-head laws.

For a fixed rational \(127/128<\beta<1\), any total requested number \(S\) of draws across the four heads has expected query bit work and expected aligned 128 B backing accesses each bounded by

\[
 O\!\left((n^\beta+S)\operatorname{poly}\bigl(b+\log(n+1)+\log(S+1)\bigr)\right).
\]

The constants can depend on \(\beta\) and the dimension. One choice is \(255/256\). For each fixed append history, expected construction work through \(n\) rows is \(O(n\operatorname{poly}(b_K+\log(n+1)))\). Index space is \(O(n(b_K+\log(n+1)))\) bits in addition to the retained source. There is no value-sum requirement on this index. The sample count for an issuer includes repeated draws of a row. The query pays for its score searches, randomness, identifier and key reads, accepted values, working arithmetic and output. Huge constants in the general partition theorem preclude inferring a 64K traffic saving from this bound. [Reviewed partition theorem](../partition/proof.md) · [Canonical address spans and score cuts](../canonical/proof.md) · [Paid packed replay on an ordered family](replay.md)

## A categorical draw from the score cells

Build the partition's common source permutation, counts and address spans. For each head, binary search integer halfspace counts to obtain \(a\). A dot has \(O(b+1)\) bits at fixed dimension, giving \(O(b+1)\) count passes. Use the canonical construction with threshold one and empty excluded window. Put \(J=\lceil\log_2(n+1)\rceil\) and \(q=2^{-J}\). Its \(J+1\) integer cuts satisfy

\[
 a-Cj\log 2-C/8\ \le T_j\le a-Cj\log 2,\qquad 0\le j\le J.
\]

For each head and cut, emit the disjoint qualifying source spans. Sort the endpoints in the same block permutations and sweep their common refinement. A span carries its length, start and one cap per head. Equal keys retain every original address. The number of spans is linear in the number of emitted endpoints, including the block boundaries. Each constituent pass costs \(O(n^\beta\operatorname{poly}(b+\log(n+1)))\) and emits \(O(n^\beta)\) spans. The factors for preparing all four heads and all cuts, sorting and indexing are polynomial in \(b+\log(n+1)\). [Canonical cap construction](../canonical/proof.md#upper-probabilities-at-a-query-selected-threshold) · [Independent check of its enclosures and shared permutation](../review/canonical/review.md)

Give rows with \(A_i\ge T_0\) cap one. In \(T_{j+1}\le A_i<T_j\) give cap \(2^{-j}\). Below \(T_J\) give cap \(q\). The cap \(c_i\) is constant on every prepared span. The middle band has \(2^{-j-1}e^{-1/8}\le w_i\le2^{-j}\), the top band has \(w_i\ge e^{-1/8}\), and the bottom band has \(0<w_i\le q\). Thus

\[
 w_i\le c_i\le 3w_i+q,\qquad
 D\le B:=\sum_i c_i\le3D+nq<3D+1\le4D .
\]

The reader knows \(B\) exactly from the paid counts and dyadic caps. It needs no numerical lower bound on the smallest weight and no exact real value for \(D\).

For this head, construct an integer cumulative table over spans. A span of length \(m\) and cap \(c\) has \(m t\) tickets, where \(t=2^Jc\) is a positive integer. The total table weight \(T=2^J B\le n2^J\) has \(O(\log(n+1))\) bits. Sample a uniform integer in \([0,T)\) by rejection of out-of-range binary words of length \(\lceil\log_2 T\rceil\). At \(T=1\) take ticket zero. Otherwise this takes fewer than two words in expectation. Locate the span by binary search. If the local ticket number is \(z\), take local slot \(\lfloor z/t\rfloor\). Every original row \(i\) owns exactly \(2^Jc_i\) tickets, so it is proposed with probability \(c_i/B\). Buy its slot-to-source identifier and its original key, and compute the integer dot.

Accept the proposal with probability \(w_i/c_i\) using a fresh uniform and the directed test below. On rejection repeat independently using the same table. The chance of accepting row \(i\) on one proposal is \(w_i/B\), and the total acceptance probability is \(D/B>1/4\). Summing the geometric series gives accepted-row probability \(w_i/D\) and mean \(B/D<4\) proposals. Fresh proposal sequences after successes give independent accepted identifiers. Only successes require original values. Staging previously paid rows can reduce backing reads. The upper bound also permits buying every proposed key and every accepted value anew.

**Paying for exact acceptance.** For \(t\) uniform bits enclose \(w_i\) to absolute width at most \(2^{-J-t}\). Division by \(c_i\ge2^{-J}\) and clipping to \([0,1]\) give an enclosure of \(p=w_i/c_i\) of width at most \(2^{-t}\). To construct it, let \(z=(a-A_i)/C\ge0\). For precision \(s=J+t+O(1)\), the test \(z\ge s\) uses an exact comparison of nonnegative integer squares, since \(C^2=128\,2^{532}\). If true, use \(0\le w_i=e^{-z}\le2^{-s}\). Otherwise \(z=O(s)\). Directed rational square-root bounds enclose \(z\) to any needed absolute precision in polynomial bit work in \(b+s\). Halve the argument to magnitude at most one, enclose the alternating exponential series there and square back with outward bounds. Each subunit square amplifies its input interval width by at most two. The \(O(\log(s+1))\) squarings require \(O(\log(s+1))\) guard bits, or one can use the checked integer-coefficient routine with two additional precision bits. [Directed exponential arithmetic](../review/canonical/review.md#finite-arithmetic)

Read the uniform as a nested binary interval of length \(2^{-t}\). Return accept or reject as soon as the uniform and probability intervals establish the order. Equality has probability zero, including for a dyadic probability. At precision \(t\), ambiguity implies distance at most \(2^{1-t}\) from the fixed \(p\), with probability at most \(4\,2^{-t}\). Incremental refinements therefore terminate almost surely with expected work polynomial in \(b+J\), uniformly over proposed rows, scores and caps. The event that a further proposal is needed depends only on the preceding proposals. Summing the next proposal's conditional expected cost gives the displayed bound even though its cost can depend on its acceptance decision. Writing the requested identifiers, the sample aggregation and the FP32 output fit its \(S\)-dependent term.

**One native example.** Use two identical zero keys and one key \(-e_1\), with query \(8e_1\). Their weights are \(1,1,w\) with \(w=e^{-1/\sqrt2}<1/2\). The valid caps \(1,1,1/2\) give two, two and one tickets. The last ticket accepts with probability \(2w\). Conditional on accepting, its source row has probability \(w/(2+w)\). The two duplicate keys retain distinct source addresses, each with probability \(1/(2+w)\).

## Issuing the sample mean

Let \(L=2^{15}\) for each head and let \(V_1,\ldots,V_L\) be the original values at its independent draws. In exact arithmetic \(y=L^{-1}\sum_{\ell=1}^{L}V_\ell\) satisfies

\[
 \mathbb E y=o,\qquad
 \mathbb E\|y-o\|_2^2=(M^2-\|o\|_2^2)/L\le M^2/L .
\]

Indeed the cross inner products of independent centered draws have zero expectation. This is the trace of the known SANTA covariance identity. [Lee et al., Proposition A.3](https://arxiv.org/html/2605.01910v1#A1.SS2)

Compute integer signed sums in units \(2^{-133}\), divide by \(2^{15}\) exactly, and perform one componentwise FP32 round-to-nearest, ties-to-even. A finite BF16 coordinate has magnitude at most \(F=(2-2^{-7})2^{127}\), itself a finite FP32 number. The exact signed sum needs at most the BF16 integer width plus \(15\) magnitude bits, with a separate sign bit. Cancellation, including exact zero, is performed before rounding. Convexity gives \(|y_j|\le F\), so rounding cannot overflow. Each coordinate belongs to \(2^{-148}\mathbb Z\). In the whole FP32 subnormal range this is contained in the representable grid \(2^{-149}\mathbb Z\), for both signs. Zero and the least normal \(2^{-126}\) are representable. For any normal \(|y_j|\in[2^e,2^{e+1})\), the spacing up to \(F\) is \(2^{e-23}\). Either endpoint of a halfway tie has error at most \(2^{e-24}\le2^{-24}|y_j|\). One exact implementation binary searches ordered finite words, compares the exact dyadic target with the midpoint and uses the even low significand bit at equality. Emit canonical \(+0\) for zero.

Let \(x=\mathrm{RN}_{32}(y)\), \(u=2^{-24}\) and \(r=(1/20-u)/(1+u)\). Componentwise bounds give \(\|x-y\|_2\le u\|y\|_2\). Since \(\|o\|_2\le M\), on \(\|y-o\|_2\le rM\) one has

\[
 \|x-o\|_2\le(1+u)\|y-o\|_2+u\|o\|_2\le M/20 .
\]

For \(M>0\), Markov's inequality applied to the squared Euclidean error gives a per-head failure bound \(1/(Lr^2)\). For \(M=0\), positivity of every weight forces every value to equal zero and all outputs are exact. A union bound gives

\[
 \Pr\{\text{some head has }\|x_h-o_h\|_2>M_h/20\}
 \ \le\ \frac4{Lr^2}
 =\frac{7036875256627225}{144114844478676992}<0.048829<1/20 .
\]

The reader needs neither \(M\) nor a lower bound on its size. The median issuer uses the same source distribution and rounding argument, with a higher-moment bound on its coordinatewise median. [Median issuer](median.md)

### Optional termination on every tape for the output interface

An exact categorical draw ordinarily terminates almost surely. If the caller only needs the FP32 output, a race with a deterministic dense computation makes the complete issuer terminate on every bit tape. The dense computation buys all original keys and values, finds the maxima, then computes lower dyadic coefficients \(l_i\le w_i\) within \(2^{1-p}\) at \(p=\operatorname{bitlength}(n)+24\), using the directed routine above. A maximum has coefficient exactly one. Set \(E=\sum_i(w_i-l_i)\) and \(y_d=\sum_i l_i v_i/\sum_i l_i\). Then \(E/D<2^{-23}\). Since \((w_i-l_i)^2/w_i\le w_i-l_i\), weighted Cauchy–Schwarz on the centered vectors \(v_i-o\) gives \(\|y_d-o\|_2/M\le\sqrt{E/D}/(1-E/D)\) for \(M>0\). The nearest FP32 word vector to \(o\) has error at most \(2^{-17/2}M\) for native BF16 values, including arbitrarily small coordinates. Comparing that word vector and the nearest word vector to \(y_d\) gives actual dense error at most \((2\sqrt{2^{-23}}/(1-2^{-23})+2^{-17/2})M<M/20\). At \(M=0\) all values and outputs vanish. [BF16 rounding lemma](../../rolling-pilots/length-scaled-regions/paid-query/proof.md#actual-fp32-certificate)

In a sequential work model, express each computation as elementary bit operations and individual charged backing-line operations. Alternate one step of each on the same immutable prefix, with private working state, and return the first complete output for the entire group. Switching states and recognizing completion can be charged a fixed or polynomial-logarithmic simulation overhead. The dense side terminates deterministically. If the uncapped stochastic run takes \(A\) steps, the race uses at most \(2A+O(1)\) such steps up to that simulation overhead, regardless of which finishes. On a dense win the output is always certified. Any bad output from a stochastic win is a bad output on the same uncapped stochastic tape, so the statistical bound also survives. Equivalently, with a known charged worst-case dense budget \(B_d\), the stochastic computation can run alone until \(B_d\) steps, then pay at most \(B_d\) for dense fallback. In that case the cap and fallback cost at most \(2A\) on a fallback tape. The switching or counter costs must be included in the implementation's model. These options concern an output issuer. A dense winner returns no iid identifier transcript. The packed sampling receipts below measure the uncapped stochastic algorithm.

## Where the guarantees stop

For \(L'=2^{14}\), use \(n=2^{20}\) equal-score rows shared by four identical heads. Give precisely one row value \(e_1\) and all others zero. Then \(o=2^{-20}e_1\), \(M=2^{-10}\). Any draw of the special row makes that head's FP32 mean at least \(2^{-14}e_1\) in the first coordinate, an error of at least \(63\,2^{-20}>M/20\). Every possible sample mean is exactly representable. With independent sampling across all four heads the failure probability is \(1-(1-2^{-20})^{2^{16}}\). Its first two inclusion-exclusion terms already exceed \(0.0605\). More generally take \(n=64L'\) for any smaller dyadic \(1\le L'\le2^{14}\). One hit still causes failure because \(63/(64L')>1/(160\sqrt{L'})\). Among \(4L'\) independent draws the first two inclusion-exclusion terms give a failure probability greater than \(31/512\). Sharing draws across identical heads changes this example's group failure probability. A different estimator or a value aggregate also changes the conclusion.

A weaker lower bound applies to **any** estimator seeing only iid categorical row draws, their identifiers and values, with no value summaries and no other value probes. Use 399 flat-score rows, one specified row valued \(+e_1\) or \(-e_1\), and zero elsewhere. The two radius-\(1/(20\sqrt{399})\) balls around their means \(\pm e_1/399\) are disjoint. Conditional on missing that row in \(s\) draws, the two transcripts have the same law, so at least one input has failure probability at least \(\tfrac12(398/399)^s\). At \(s=917\) this exceeds \(0.05\). A source reader may instead inspect that address or buy a stored signed sum. The restriction to iid draws matters.

For four heads the existing one-level Horvitz–Thompson issuer permits 1,048,576 expected pool hits per head. The present budgets buy independent categorical draws with replacement over the full cache. For example, at Li's first threshold a flat pool must return every row, while any one categorical draw returns exactly one. Neither issuer here reports the missed mass of a specific realized Li sample, and a small output error can coexist with substantial ordinary unopened mass. The 5% assertion is conditional per call, with a priori statistical coverage. [Li contract](../scope/README.md) · [One-level HT issuer](../scope/one-level.md) · [Ordinary unopened-mass criterion](../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

## Relation to previous samplers

Lee and colleagues' SANTA already averages exact post-softmax draws and computes its covariance. Haris uses attention as an expectation and applies the lazy Gumbel sampler of Mussmann, Levy and Ermon. Haris's Theorems 2.2 and 2.3 give an exact categorical row in expected \(O(\sqrt n+f(n,\sqrt n))\) time under the paper's primitive costs, where \(f\) buys the top inner products. A fixed-dimensional halfspace index can buy those top scores by binary search for the kth integer dot, emitting all strictly better rows and selecting enough tied slots. Thus sublinear categorical attention with a fixed draw budget already has a direct antecedent, subject to the arithmetic and sampling model. The cap calculation here pays for the general score geometry once, then charges constant expected proposals per further draw and accounts for exact comparisons from fair bits. [Haris, Section 2.1](https://proceedings.iclr.cc/paper_files/paper/2025/file/7620e67593bb2d2ce2eb2eb079678a3d-Paper-Conference.pdf) · [Mussmann, Levy and Ermon](https://proceedings.mlr.press/r15/mussmann17a.html) · [Lee et al.](https://proceedings.mlr.press/v306/lee26j.html)

Classical weighted independent range sampling also requests repeated proportional-weight draws. In Afshani and Phillips the item weights are supplied at construction and the query selects a geometric range. Each current attention query changes the individual weights. The algorithms here use rejection sampling with a query-specific envelope. The squared-moment estimate and coordinatewise median of means have established precedents. [Afshani and Phillips](https://doi.org/10.4230/LIPIcs.SoCG.2019.4) · [Bertolotti, Russo, Schwiegelshohn and Shyam](https://proceedings.neurips.cc/paper_files/paper/2025/hash/bc5d08497a00b419cfee286c8fe812bb-Abstract-Conference.html)
