# Exact coordinated attention samples from shallow halfspace supersets

For arbitrary rational keys and queries in dimension 128, the geometric part of exact threshold-hit sampling can use any fixed rational exponent \(\beta>63/64\), \(\beta<1\). The [geometric construction](geometry.md) returns a bounded-size superset of each requested halfspace as disjoint, directly addressable spans. A span may contain rows of arbitrarily small true probability. Bounding the **sum** of proposal probabilities at each preassigned test controls the work at a data-dependent stop.

## Query and result

Write \(A_{hi}=q_h^\top k_i\), \(a_h=\max_{1\le i\le n}A_{hi}\), \(w_{hi}=\exp((A_{hi}-a_h)/\sqrt{128})\) for a nonempty chronological prefix. The addressed window \(R\subseteq[n]\) and the pool \(P=[n]\setminus R\) use original row identities. Fix \(H\ge1\) heads and at most \(G\ge1\) preassigned positive thresholds \(\tau_{hj}\) per head, nonincreasing along that head. Their encoding supplies directed approximations of \(\log\tau\) to absolute error \(2^{-s}\) in \(\operatorname{poly}(b_\tau+s)\) bit work, including its integer part. The procedure choosing the grid pays its own pre-mark cost. Let \(b=\max(1,b_K,b_Q,b_\tau)\) bound rational coordinate and threshold widths as in the [rational input model](../rational-inputs/proof.md).

At every reached pair \((h,j)\), the algorithm returns each original \(i\in P\) with
\[
             U_i\le p_{hij}=\min(1,w_{hi}/\tau_{hj})
\]
and its exact rational dot. On a coupling the \(U_i\) are fresh independent uniforms on \((0,1]\), shared across all tests of the same row. After fixing the snapshot, queries, grid, window and past calls, the expected bit work and aligned 128-byte backing accesses each satisfy
\[
    O\!\left((n^\beta+|R|+\mathbb E Z)
                \operatorname{poly}(b+\log(n+1)+HG)\right),
    \tag{1}
\]
where \(Z\) counts distinct rows in the union of the reached true-hit sets. The stopping schedule may depend on results already revealed. The index takes \(O(n(b_K+\log(n+1)))\) bits beyond retained sources. For every fixed append history the expected total writer bit work and accesses through \(n\) are \(O(n\operatorname{poly}(b_K+\log(n+1)))\). Every published tree meets its geometric bound for all future rational queries. The polynomial and constants can depend on the fixed exponent and dimension.

The finite IID and one-level native-output corollaries below use the same index. Exact dense signed sums are a separate interface. The geometric constants come from finite sample partitions, a compiled real quantifier elimination and an exceptional child. The proof gives an asymptotic bound and no measured 64K break-even.

## One paid maximum and a dyadic envelope

The [superset theorem](geometry.md) supplies exact emptiness and a true row witness, as well as span endpoints. With \(d=128,\ B=b_K+b_Q\), each physical dot has a reduced denominator at most \(2^{dB}\) and magnitude strictly below \(R_0=2^{B+\lceil\log_2d\rceil+1}\). Two distinct dots differ by at least \(2^{-2dB}\). Bisect \([-R_0,R_0]\) with closed-halfspace emptiness, keeping a feasible lower endpoint. Once the width is below this gap, obtain a true witness for the last feasible endpoint, reread its physical source key, and reconstruct \(a_h\) exactly. This costs \(O_d(B+1)\) geometric queries at polynomial width, even when all scores tie or the maximizer is in the window. An arbitrary false-positive slot of a superset would be insufficient. [Rational gap and witness argument](../rational-inputs/proof.md#recovering-the-exact-rational-maximum)

Fix a head and level for the moment. Put \(L_n=\lceil\log_2(n+1)\rceil,\ \gamma=2^{-L_n}\). For \(k=0,\ldots,L_n\), compute the rational outward cut \(T_k\) with
\[
  a_h+\sqrt d(\log\tau-k\log 2)-\sqrt d/8
       \ \le T_k\le a_h+\sqrt d(\log\tau-k\log 2).
\]
The reviewed directed logarithm, square root and arithmetic routines achieve this with polynomially many bits in \(b+\log(n+1)\). They need no separation from a transcendental equality. Let \(E_k=\{i:A_{hi}\ge T_k\}\) on the full prefix, and obtain its superset \(B_k\) with \(|B_k|\le2r|E_k|\). Set
\[
  v_k=\min(1,2^{1-k}),\qquad
  c_i=\max\bigl(\{\gamma\}\cup\{v_k:i\in B_k,\ 0\le k\le L_n\}\bigr).
\]
When \(p_i>\gamma\), take \(k=\lceil-\log_2 p_i\rceil\) for the proof. The outward cut includes \(i\in E_k\) and \(v_k\ge p_i\), also at \(p_i=1\). When \(p_i\le\gamma\) the tail covers it. Conversely \(i\in E_k\) implies \(2^{-k}\le e^{1/8}p_i\), including the saturation at one. The sum of all dyadics \(2^{-k}\) below a given positive bound is at most twice that bound. Thus with the effective integer \(A=16r\),
\[
\begin{aligned}
  p_i&\le c_i,\\
  \sum_{i=1}^n c_i
  &\le n\gamma+2r\sum_{k=0}^{L_n}v_k |E_k|\\
  &\le 1+8r e^{1/8}\sum_{i=1}^n p_i
   \le 1+A\sum_{i=1}^n p_i .
\end{aligned} \tag{2}
\]
On removing the window, \(\nu=\sum_{i\in P}c_i\le1+A(\mu+|R|)\) for \(\mu=\sum_{i\in P}p_i\). A dense node certified by window rows can propose additional pool rows, explaining the window term. An addressed window row can be removed before fetching any value. [Outward cuts and computations](../rational-inputs/proof.md#threshold-caps-and-shared-randomness)

Prepare the span descriptions for every \(B_k\) at all \(HG\) preassigned tests before sampling. Sort their endpoints together in the single permutation, including the block boundaries. Split out each window slot using its reverse address and its two singleton endpoints. Process all events at an equal endpoint before the following interval. Across the remaining disjoint pool intervals, each test has a known constant cap. There are \(O(HG(L_n+1)n^\beta+|R|+\log(n+1))\) intervals. Tracking the active labels and constructing their maxima costs polynomial work per endpoint in the displayed grid and bit widths. No individual false-positive membership query or union of materialized conflict lists is needed.

**Two small examples.** With two equal physical dots and \(\tau=4/3\), \(L_n=2\) and both rows have true probability \(3/4\). A row belongs to the exact level sets at \(1/2\) and \(1/4\), and misses the level at 1. Proposing at the two nominal probabilities and independently adding a \(1/4\) tail proposes it with probability \(1-(1/2)(3/4)(3/4)=23/32<3/4\). The shifted cap \(v_1=1\) covers that row. Taking the maximum is possible because the constructed spans refer to a common original-ID permutation.

For a second example use \(q=e_1\), the keys \(0,-u e_1\) for an integer \(u\ge2\), and \(\tau=1\). The weights are \(1,e^{-u/\sqrt{128}}\). A permissible span containing both rows for the first cut has size two and gives both rows cap one. The smaller row's proposal-to-hit ratio diverges as \(u\) grows, while two proposals cover at least one true hit on every tape. If the maximizing row is in the window, the same span costs one pool proposal and the window contributes one to (1). The finite checker also uses a three-pool-row example allowing all four stop schedules for two heads.

## Exact shared marks and the cost at stopping

On each pool interval retain the largest cap \(s\) used so far and its ordered list of previously proposed slots. At a reached request raise \(s\) to \(t=\max(s,\text{caps now requested})\). When \(t>s\), propose each untouched slot independently with probability \((t-s)/(1-s)\) and give it a fresh independent uniform mark on \((s,t]\). Compare each proposed row's retained mark to its true probabilities, including later tests on the same row. Untouched slots are independent uniforms on \((t,1]\) conditional on the preceding information and the new pattern. This proves the full-tape coupling by induction, with marks within an entry interval independent of the randomness for its gap pattern. Expose only reached answers to the stopping procedure. The construction works even if a later raw cap is smaller than an earlier one.

The paid geometric-skip implementation freezes old slots, addresses complementary ranks, and locates the next successful rank by binary search on powers of \(v=(1-t)/(1-s)\). It also prices the last, empty suffix. Directed bounded multiplication computes \(v^g,\ g\le n\), with no length-\(g\) exact denominator. At \(2L_n+O(1)+s'\) working bits, a fresh comparison uniform lies too near one of the at most \(n+1\) cutpoints with probability \(O(2^{-s'})\). Each requested gap has conditionally expected polynomial cost in \(\log(n+1)\). A cap of one selects all survivors directly. Source addresses, row and dot reads, slot searches, merging old lists and eventual emitted IDs are paid. The number of reached interval visits and terminal gap requests is at most \(HG\) per interval in addition to the proposals. No population-sized visited bitmap is initialized.

All positive continuous entry lengths are at least \(\gamma\). On installing a row, compute its exact rational dots and privately resolve its at most \(HG\) comparisons. The clipped exponential \(x\mapsto\min(1,\exp x)\) is 1-Lipschitz. Directed arithmetic truncated to the target absolute precision evaluates it in \(\operatorname{poly}(b+L_n+s')\) bit work, even at an exponentially negative argument. At \(s'\) local uniform bits the conditional ambiguity probability of all tests is at most \(O(HG\,2^{-s'})\) by a union bound, using absolute probability precision \(L_n+s'+O(1)\). This prices random bits and arbitrarily close continuous comparisons almost surely. Reused true hit lists and repeated outputs have at most a polynomial-in-\(HG\) overhead. [Geometric gaps, residual ranks and directed precision](../canonical/proof.md#sampling-one-tape-progressively) · [Rational comparison and exact labels for explicit thresholds](../rational-inputs/proof.md#exact-heavy-labels-for-explicit-thresholds)

To bound proposals, on the complete shared tape let \(C_j,X_j\) be the pool cap count and true count for any preassigned pair, with the head suppressed. Put \(x=1+1/(4A)>1\), \(a=1+4A\). At each row the cap and true indicators \(I_c,I_p\) are nested, so
\[
 \mathbb E x^{I_c-aI_p}
   =1+(x-1)c_i+(x^{1-a}-x)p_i.
\]
Independence over rows, \(1+y\le e^y\), (2), and \(x^{1-a}\le1/2\) by the first two binomial terms of \(x^{4A}\), imply
\[
  \mathbb E x^{C_j-aX_j}
    \le\exp((x-1)\nu+(1/2-x)\mu)
    \le\exp(|R|/4+1/(4A)).
\]
For \(D_*=\max_j(C_j-aX_j)_+\), a union bound gives
\(\Pr(D_*>y)\le\min(1,HG\exp(|R|/4+1/(4A))x^{-y})\).
Integrating yields \(\mathbb E D_*=O_A(1+|R|+\log(HG+1))\). Every proposal lies below a cap of a reached pair on that tape. Every reached \(X_j\le Z\). Even when the reached pairs select very atypical outcomes, pathwise the total number of distinct proposals is at most \(HG(aZ+D_*)\). This proof uses only (2), with no upper bound of the form \(c_i=O(p_i+\gamma)\) for individual rows. The conditional per-request precision bounds and deterministic preparation now give (1).

## IID finite marks

For \(M=2^B\ge n\), suppose rows instead have independent uniform integers \(J_i\in\{1,\ldots,M\}\), shared across tests, and membership means \(J_i/M\le p_i\). Use ordinary positive rational thresholds or Li's 161 default thresholds. The same argument applies to another allowed encoding if \(w_{hi}\ge (j'/M)\tau_{hj}\) is decidable in polynomial bit work for each supplied positive integer \(j'\le M\). Replace \(c_i,p_i\) in the law by \(c'_i=\lfloor Mc_i\rfloor/M,\ p'_i=\lfloor Mp_i\rfloor/M\). These are nested and
\[
    \sum_{i\in P}c'_i\le 1+A\left(\sum_{i\in P}p'_i+|R|+1\right)
\]
since \(\sum_{i\in P}(p_i-p'_i)\le n/M\le1\). The stopped moment bound merely gains a constant in its exponent. On a positive entry interval draw an exact uniform integer from \(Ms+1,\ldots,Mt\) by rejection. The reviewed threshold comparison handles atoms, also at equality. The query cost (1) now charges \(B\) inside the polynomial and counts \(Z\) in this finite IID law. A seeded deterministic hash is a separate replay model. [Integer entry sampler, comparison at atoms, and its scope](../rational-inputs/finite-marks.md)

## A paid one-level threshold and FP32 output

For finite BF16 value vectors let \(D_h=\sum_iw_{hi}\), \(o_h=D_h^{-1}\sum_iw_{hi}v_i\), \(M_h^2=D_h^{-1}\sum_iw_{hi}\|v_i\|_2^2\). Before drawing marks, prepare the envelope for a temporary threshold \(\tau=1\) on **all** rows. Sum its dyadic caps times interval lengths exactly to obtain \(V_h\). By (2), \(D_h\le V_h\le1+AD_h\le(A+1)D_h\), using a maximizing row of weight one. This computation uses the paid maximum, \(O(\log(n+1))\) superset queries and a sweep. It draws no temporary sample and uses no exact dense range count.

Put \(k_0=H2^{18}\), \(k'=(A+1)k_0\), and choose the least power of two \(\tau_h\ge V_h/k'\). Then
\[
        D_h/k'\le\tau_h<2D_h/k_0,\qquad
        \mathbb E|S_h|\le k'.
\]
The bit width of this ordinary rational threshold is \(O(\log(n+1)+\log(k'+1))\), since \(1\le V_h\le n\). Take one actual shared Li sample per head, evaluate the deterministic window, and issue the reviewed dyadic-coefficient HT ratio rounded to actual nearest-even FP32 coordinates, including its zero-denominator branch. The continuous denominator variance is at most \(\tau_hD_h\), and the centered numerator second moment at most \(\tau_hD_hM_h^2\). The reviewed scalar and vector thresholds therefore give group failure below \(2(16+4096)/2^{18}<1/20\). Its coefficient and rounding proof holds for each returned set. With \(M_h=0\) every value is zero. Thus the group satisfies \(\|x_h-o_h\|_2\le M_h/20\) on all heads with probability greater than \(19/20\). Expected bit work and aligned-line accesses are \(O_{H,\beta}((n^\beta+|R|)\operatorname{poly}(b_K+b_Q+\log(n+1)))\). The constant \(k'\) can be enormous. [HT moments and native rounding](../scope/one-level.md) · [Independent issuer audit](../review/issuer/review.md)

For the finite IID law above the bias fraction from rounding down light probabilities is at most \(n\tau_h/(MD_h)\le\tau_h/D_h<2/k_0\). This is smaller than the reviewed upper bound \(33/(16k_0)\). Its centered variance proof and the finite-word loss estimate therefore give the same 5% RMS and 5% per-call target. Its probability bound here is below \(2(16+75^2)/2^{18}<0.045\), and \(B\) is charged in the polynomial. This concerns a pre-mark one-level threshold. Li's own stopping computation and dense fallback each have their specified costs. [Finite-grid estimator and bias](../rational-inputs/finite-marks.md#biased-finite-grid-ht-and-the-native-certificate)

## Relation to prior work

Matoušek's reporting query pays an additive cost for every original matching point. Chan's Corollary 7.6 attains the halfspace *emptiness* exponent \(1-1/\lfloor d/2\rfloor\) in even dimension in its geometric model. Aronov and Sharir use shallow/deep recursion and local relative samples to estimate a numerical halfspace count. The [addressable construction](geometry.md) takes its geometric premise from the shallow partition theorem and keeps original row spans, their exact lengths and a true witness. Its compiled tests, writer and row coverage are priced even for degenerate growing-width inputs. Huang and Chen's Lemma 6.3 and Appendix B.3 give a paid strict-reporting tradeoff \(\widetilde O(ng^{\lfloor d/2\rfloor-1})\) for construction and \(\widetilde O(n/g+1+\#\text{matches})\) per admissible query. Near-linear construction in this tradeoff alone permits only polylogarithmic \(g\) for \(d=128\). Their Theorem 1.1 concerns batch attention output. [Matoušek](https://doi.org/10.1016/0925-7721(92)90006-E) · [Chan](https://tmc.web.engr.illinois.edu/optpt.pdf) · [Aronov and Sharir](https://doi.org/10.1137/080736600) · [Huang and Chen, November 2026 preprint](https://arxiv.org/abs/2611.06055)

Afshani and Wei, and Afshani and Phillips, investigate independently repeated draws from a range, with results for three-dimensional halfspaces. Esmailpour, Hu, Huang and Sintos give group upper probabilities, geometric skips and thinning for independent subset inclusion on given disjoint groups. In particular their Lemma 2.4 gives expected \(O(1+\sum_j |S_j|p_j^+)\) sample time after preparing its batched index. Here the groups and upper probabilities must be prepared for changing physical queries, exact decisions must be implemented from random bits, and a single row mark coordinates changing requested tests. The halfspace supersets and the simultaneous stopped bound supply those parts. No priority claim for geometric skipping or thinning is needed. [Afshani and Wei](https://doi.org/10.4230/LIPIcs.ESA.2017.3) · [Afshani and Phillips](https://doi.org/10.4230/LIPIcs.SoCG.2019.4) · [Esmailpour et al., Sections 2.2–2.3, Algorithms 1–3](https://cs.uwaterloo.ca/~xiaohu/papers/pods2026sublinear.pdf) · [Earlier range and subset sampling comparison](../review/scope_prior/review.md)

## Reproduction

The finite examples check sample transfer on mixed groups, boundary and repeated-row witnesses, a superset with arbitrarily loose individual caps, exact stopped laws, the deficient \(23/32\) union and the one-level threshold arithmetic. They implement small explicit geometries and do not instantiate the universal 129-dimensional compiler. [Checker](check.py) · [Receipt](receipt.json) · [Digests](SHA256SUMS)

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/shallow-sampling/check.py | diff -u artifacts/kv-cache-reuse/li-k-search/shallow-sampling/receipt.json -
sha256sum -c artifacts/kv-cache-reuse/li-k-search/shallow-sampling/SHA256SUMS
~~~
