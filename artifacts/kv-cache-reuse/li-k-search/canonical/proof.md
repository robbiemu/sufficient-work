# Exact threshold samples from a paid halfspace partition

For a fixed group of query heads, an append-only index can recover every reached perturbed-threshold sample on a single fresh row-mark tape. Its expected cost is an additive sublinear geometric search plus the cost of reporting the requested hits, up to polylogarithmic factors. The bound permits arbitrary arrangements of the keys, arbitrarily large score gaps and head-specific stopping on a preassigned grid.

## Statement

Use 128-dimensional original keys and queries on the lattice \(2^{-133}\mathbb Z^{128}\), including all finite BF16 inputs. All probabilities refer to real arithmetic on these words. For head \(h\), let \(A_{hi}=Q_h^\top K_i\), \(a_h=\max_i A_{hi}\), \(C=2^{266}\sqrt{128}\) and \(w_{hi}=\exp((A_{hi}-a_h)/C)\). A deterministic window \(R\) is supplied by address, the pool is its complement, and \(n\ge1\) counts the whole prefix. Condition on the current cache, the queries, the published checked index and any prior calls. Each current call has its own independent supply of fair bits.

Fix \(H\) heads and at most \(G\) levels per head. The nonincreasing positive thresholds \(\tau_{hj}\) are supplied before drawing the current marks. A procedure selecting those thresholds from the current inputs pays its own preparation cost. The indices of levels actually reached may depend on earlier samples. Let \(U_i\) be independent uniform marks on \((0,1]\), with the *same* mark for every head and level seeing row \(i\). Define
\[
 p_{hij}=\min(1,w_{hi}/\tau_{hj}),\qquad
 S_{hj}=\{i\notin R:U_i\le p_{hij}\}.
\]
The output at a reached level gives the original row addresses in \(S_{hj}\) and their exact integer dots, or the additions to the previous hit set. Write \(Z\) for the number of distinct pool rows in the union of the reached hit sets. A head that stops at its first level contributes that set. An unqueried head contributes the empty set.

**Theorem.** There is a coupling in which the index reports exactly these sets at every reached level, almost surely. Conditional on the fixed pre-mark inputs, expected query bit work and aligned 128-byte backing accesses are each at most
\[
  (n^\alpha+|R|+\mathbb E Z)\operatorname{poly}
        \bigl(b+\log(n+1)+HG\bigr),\qquad \alpha=1-1/500000 .
\]
Here \(b\) bounds the ordinary bit widths of the integer input coordinates and the threshold descriptions. For example, the threshold may be a positive rational, have a rational logarithm, or have the form \(2^{u/v}\) for binary integers \(u,v\), \(v>0\). The bound also holds for another encoding when \(\log\tau\) can be enclosed to absolute error \(2^{-t}\) in \(\operatorname{poly}(b+t)\) bit work, including its integer part. Sending \(b,G\) to infinity is permitted in the stated bound. At fixed \(H\), polylogarithmic widths and a polylogarithmic grid, the bound is \(O((n^\alpha+|R|+\mathbb E Z)\operatorname{polylog}(n+1))\).

In addition to original source storage, the index uses \(O(n(b_K+\log(n+1)))\) bits for maximum stored key width \(b_K\ge1\). Through \(n\) appends a fixed input history costs expected \(O(n\operatorname{poly}(b_K+\log(n+1)))\) construction work. Query correctness holds for every accepted index. The bit bound prices randomness, coordinate arithmetic, terminal empty subsets, index and native-row accesses, result addresses and growing pointers. Any time the consumer spends on a stopping rule or a dense fallback belongs to that consumer. A dense default-grid sample itself can have \(n-|R|\) members.

## Turning the range index into addressable subsets

Use the published chronological forest at one fixed prefix. Its checked tree processes an integer halfspace \(Q^\top K_i\ge T\) by classifying all children of each visited node as wholly accepted, wholly rejected or uncertain. It recurses only on uncertain children, whose total population is at most half that of the node. The fixed-dimensional branching and that checked population bound give \(O(n^\alpha)\) visited nodes across the forest per halfspace, with polynomial bit cost per visit. Its binary search finds the exact integer maximum \(a_h\) in \(O(b+1)\) count queries, including all window rows. Candidate passes only need keys, counts and address spans. Raw leaves can keep a charged exact-key copy or fetch the key words from the retained source, including any boundary rows the traversal inspects. Signed value sums can be skipped. We use this specific access to the partition underlying the counting algorithm. Scalar count answers alone do not expose the needed addresses. [Range construction](../../rolling-pilots/length-scaled-regions/paid-query/proof.md) · [Growing-precision analysis](../../rolling-pilots/length-scaled-regions/paid-query/precision.md)

On each block build, concatenate each child's original row identifiers in a fixed depth-first leaf order. A leaf with many identical keys still lists **all** its original row identifiers. A raw leaf uses an agreed order of its bounded number of rows. Every node or child summary stores the start and length of its contiguous span in the block's permutation. Build a reverse slot table indexed by original address within that chronological block. There are two identifiers per original row across the two permutation directions and \(O(1)\) extra offsets per node. Computing the order and both directions takes \(O(m\operatorname{polylog}(n+1))\) work for a rebuilt block of size \(m\). Individual slots are directly addressable. Binary carries can rebuild a large block, as in the counting index.

For each paid halfspace pass, emit the fixed-order spans of its wholly accepted nodes. Opened raw leaves can emit singleton spans, and identical-key leaves can emit their entire span even when it is long. The bounded raw cutoff and fixed fanout preserve the work bound. The two endpoints suffice to describe the whole emitted span. Add all block boundaries. The common refinement of \(D_0\) such passes has \(O(1+\log(n+1)+D_0 n^\alpha)\) spans because a sweep of all their endpoints on the same ordered line divides it that many times. During the sweep, endpoint events update the signs of each supplied halfspace in that slot interval, including the false signs in gaps. Treat slots and spans as half-open integer intervals and process all boundary events at a position before emitting the span to its right. Add the two endpoints of each window slot from the reverse table and remove those singleton slots. Sorting and carrying all \(D_0\) labels cost at most a further polynomial factor in \(D_0+\log(n+1)\). The resulting pieces are disjoint sets of pool addresses. The number of pieces grows additively across the halfspace passes.

## Upper probabilities at a query-selected threshold

Set \(L=\lceil\log_2(n+1)\rceil\), \(q=2^{-L}\) and \(\lambda=\log\tau_{hj}\). For the given head and level use \(L+1\) halfspaces. Their respective integer cuts \(T_k\), \(0\le k\le L\), obey
\[
  a_h+C(\lambda-k\log 2)- C/8\ \le T_k
                    \le a_h+C(\lambda-k\log 2).
\]
For example, compute a rational lower approximation to \(C(\lambda-k\log 2)\) with absolute error at most \(C/16\), floor it and add \(a_h\) exactly. Since \(1<C/16\), the displayed bounds follow and consecutive cuts are strictly ordered. Coarse **outward** placement is sufficient even when a real boundary is arbitrarily close to an integer. Bisection of a fixed quadratic gives \(\sqrt{128}\). For a rational threshold, extract a power of two and use the rapidly convergent logarithm series \(2\sum_{\ell\ge0}z^{2\ell+1}/(2\ell+1)\) on the remaining mantissa \(x\in[1,2]\), where \(z=(x-1)/(x+1)\le1/3\). This also encloses \(\log 2\). Directed rational arithmetic needs polynomially many bits in the stated inputs and desired accuracy.

Assign upper probabilities \(c_{hij}\) by the following rules.

| Row score | Upper probability |
| --- | --- |
| \(A_{hi}\ge T_0\) | \(1\) |
| \(T_{k+1}\le A_{hi}<T_k,\ 0\le k<L\) | \(2^{-k}\) |
| \(A_{hi}<T_L\) | \(q\) |

In the middle band \(2^{-k-1}e^{-1/8}\le p_{hij}\le2^{-k}\). In the first band \(p_{hij}\ge e^{-1/8}\). In the last band \(0<p_{hij}\le q\), which can be astronomically larger than \(p_{hij}\). Altogether,
\[
             p_{hij}\le c_{hij}\le 3p_{hij}+q,\qquad nq<1.
\]
The tail remains eligible for discovery. It costs less than one extra proposal in expectation at any fixed head and level. Replace \(c_{hij}\) by its running maximum over levels up to \(j\). Inclusion probabilities are nondecreasing as thresholds fall, so both inequalities still hold. The dyadic caps remain constant on each of the common spans from all \(D_0\le HG(L+1)\) cuts. The algorithm can prepare these spans before sampling any row. No lower bound on any normalized softmax weight enters.

## Sampling one tape progressively

At one span keep a cutoff \(s\), initially zero, and the sorted slots of rows already proposed there. When an active collection of heads requests its next preassigned levels, raise the cutoff to \(t=\max(s,\max_{\mathrm{requested}} c_{hij})\) on this span. For \(s<t\) propose each previously unproposed slot independently with conditional probability \((t-s)/(1-s)\). Give every new proposal an independent uniform mark on \((s,t]\). Keep its actual row address and its mark across subsequent levels and heads. An unchanged cutoff costs no random bits. The case \(t=1\) selects every survivor deterministically. Each revealed row can now be tested against every needed \(p_{hij}\). Values may be fetched only on the first *true* hit at a reached level.

To see the coupling, first imagine independent complete uniforms at all pool slots. Conditional on the current bands, the disclosed marks and a stopping history based on previously reported data, every untouched uniform in a span is independently uniform on \((s,1]\). Testing it at \(t\) and retaining a conditional uniform on \((s,t]\) is exactly the stated transition. Rows remaining unproposed have the same product law on \((t,1]\). This argument holds at every reachable history, including changes to the set of active heads. Private gap-inversion bits within a pattern are auxiliary and independent of the undisclosed within-interval marks. Equivalently, fill untouched rows independently from their conditional residual intervals after the last request. This produces the law of the complete original tape and every reported hit is its actual hit in this coupling. Independent resampling at each head would lose this property. [Earlier shared-mark construction and bit model](../../../../drafts/shared-mark-retrieval-fixed-bf16-v3.tex)

**Paying for gaps and rank selection.** At a raise, freeze the sorted list of old proposed slots and process the complementary ranks. For \(u\) remaining complementary ranks, write \(v=(1-t)/(1-s)\). An independent uniform \(W\le v^u\) gives an empty suffix. Otherwise binary search for the unique \(0\le g<u\) with \(v^{g+1}<W\le v^g\), skip \(g\) rows, propose the next and repeat with fresh bits. The probabilities of all ordered patterns are the product Bernoulli probabilities by multiplying the successive gap and final empty-suffix factors. An absolute complement rank can be translated by binary search for the first slot whose count after subtracting old positions reaches that rank, with an inner binary search in the frozen list. This costs \(O(\log^2(n+1))\) comparisons per reported proposal. Merge the new ordered list after the span finishes. A prior list can thus be recopied at most \(HG\) times, and the reader never initializes an \(n\)-row bitmap.

The rational \(v\) has \(O(L+1)\)-bit operands. Directed repeated squaring clipped to \([0,1]\) evaluates \(v^g\) without constructing a denominator of length proportional to \(g\). At binary working precision \(b'\), each product adds at most \(2\cdot2^{-b'}\) to the sum of input widths. For \(g\ge1\), induction on the exponent-addition tree bounds the output width by \((3g-2)2^{-b'}\) if the input width is at most \(2^{-b'}\). Include the cutpoint \(v^0=1\) exactly. All at most \(n+1\) cutpoints are fixed before a fresh \(W\) is drawn. At precision \(b'\) a search ambiguity requires \(W\) within \((3n+1)2^{-b'}\) of one of them. A union bound over those possibilities and \(b'=2L+O(1)+r\) give ambiguity probability \(O(2^{-r})\), despite adaptive binary search. Retain uniform bits while increasing precision. Thus each requested gap terminates almost surely and costs expected \(\operatorname{polylog}(n+1)\) work conditional on the history before it. There is at most one terminal-gap request per reached span and level in addition to successful proposals.

**Paying for tiny true probabilities.** For a proposed row buy the original coordinates and compute all \(A_{hi}\) exactly. The function \(f(x)=\min(1,\exp x)\) is globally 1-Lipschitz. To enclose \(p_{hij}=f((A_{hi}-a_h)/C-\lambda)\) to absolute precision \(2^{-r}\), first enclose its argument to error \(2^{-r-O(1)}\), then clip to \([-r-O(1),0]\). The clipping at the negative end changes the function by at most \(2^{-r-O(1)}\) with a suitable constant. For directed rational Taylor bounds, scale the clipped argument by a power of two at least \(r+O(1)\), use the alternating series on \([-1,0]\) and square back with \(O(\log(r+2))\) guard bits. The exponential costs polynomial bit work in \(r+1\). Since the potentially large numerator has \(O(b+1)\) bits, the initial division by \(C\) uses only \(\operatorname{poly}(b+r)\) work. This gives a uniform absolute precision guarantee for every row.

A fresh local uniform installed at a proposal is independent of earlier history and of its gap pattern. Its interval length \(t-s\) is at least \(q\). Comparing it with any deterministic \(p_{hij}\) at uniform-prefix depth \(r\) and absolute probability precision \(L+r+O(1)\) has ambiguity probability \(O(2^{-r})\), conditional on this entry interval. For cost accounting one may determine all \(HG\) tests immediately on entry, retaining enough bits of the same local uniform. A union bound gives \(O(HG\,2^{-r})\). Only reached results are exposed to the controller. This prices all future comparisons on the row without conditioning on a lucky past stop. No exact comparison with a zero-probability real equality is charged at a fixed deterministic precision. Expectation at the time of each gap or installation then bounds total expected work by a polynomial per request, times its expected number.

## Cost at a data-dependent stop

For a fixed head and level, let \(C_{hj}\) and \(X_{hj}\) count the full-tape pool rows under that level's cap and true probability, respectively. At a row, the two indicators \(I_c,I_p\) are nested. Take \(u=4/3\). Then
\[
\begin{aligned}
 \mathbb E u^{I_c-8I_p}
 &=1+c(u-1)+p(u^{-7}-u)\\
 &\le 1+q/3+p\,[1+(3/4)^7-4/3]\ \le\ 1+q/3 .
\end{aligned}
\]
Multiplication over independent rows yields \(\mathbb E u^{C_{hj}-8X_{hj}}\le e^{1/3}\). Write \(D=\max_{hj}(C_{hj}-8X_{hj})_+\). Markov's inequality and a union bound over the *preassigned* \(HG\) pairs give
\[
   \Pr(D>x)\le\min(1,HG\,e^{1/3}(3/4)^x),\qquad
                       \mathbb ED=O(1+\log(HG+1)).
\]
For each realized history, every proposed row lies below the cap of some active head at a reached level. It lies below the same head's cap at its final reached level because caps are monotone. Thus the distinct proposal count \(P\) satisfies \(P\le\sum_h C_{h,j_h}\le8HZ+HD\), with empty terms for unqueried heads. Taking expectations controls work by the *actually reached* output even when stopping strongly selects for unusual samples. Multiplying the deterministic span, window and terminal-gap counts and the expected proposal count by their respective polynomial costs proves the theorem.

## Li's interface and its limits

At every reached level the missed pool-hit set of Proposition 2 is empty in the coupling. Both the missed Horvitz–Thompson mass and its expectation are zero. The result preserves the joint inputs of the mathematical estimator, including the per-head nested samples and the shared perturbations in a head group. For a consumer evaluating Li's exact mathematical functions on these sets and its exact window, every preassigned-level probability statement over the full tape carries over, including the certified-error event under adapted stopping. The result concerns the fresh ideal randomness in the paper. Reproducing a separately supplied array of hash outputs is a different task. [Li, Sections 4.1–4.5 and Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

For the published grid \(\tau_j=2^{-j/4}\), \(j=0,\ldots,160\), deterministic heavy labels can also be attached to the returned integer dots. Precompute \(\lfloor Cj\log 2/4\rfloor\) for \(1\le j\le160\) with verified rational enclosures. At \(j=0\) the offset is exactly zero. A pool row is heavy exactly when \(a_h-A_{hi}\) is at most this integer. This finite verification requires no unproved separation bound for transcendental cutpoints at growing arbitrary thresholds. For rational *logarithms* of thresholds, the heavy comparison is an exact sign test in the quadratic field containing \(C\). Computable log thresholds suffice for the stochastic hit tests with the stated bit bounds. An efficient separate deterministic heaviness decision can require more information about their encoding. The theorem prices candidate production. A numerical implementation of a downstream stopping rule or rounded attention output has its own arithmetic requirements. [Li's estimator and stopping rule](https://arxiv.org/html/2610.24991v1#S4.SS3)

For example, if all rows and both queries have equal logits, levels with cutoffs \(1/4\) and \(1/2\) put the same row in both hits, only in the second, or in neither, with probabilities \(1/4,1/4,1/2\). The opposite event is impossible. Given survival of the first cutoff, the next-entry probability is \((1/2-1/4)/(1-1/4)=1/3\). The default grid starts at \(\tau=1\). For a zero query, every pool row has weight one and must be returned even at that first level, so explicit exact reporting already costs \(\Omega(n-|R|)\). Conversely, for equal unit weights and a preassigned \(\tau=n/k\), \(1\le k\le n\), the expected number of hits in the whole population is \(k\). The output-sensitive bound removes the unconditional candidate scan on that family. A tail row of positive weight remains a possible hit even if replacing its proposal cap by zero would almost never show up in a replay.

Subset sampling, coordinated uniforms, geometric skipping and fixed-dimensional range partitions have substantial prior literature. Afshani and Phillips target independent draws proportional to stored weights in a query range. Huang and Wang study independent subset inclusion using given record probabilities. Von Looz and Meyerhenke use spatial trees, geometric skips and probability bands for probabilistic neighborhood queries, with a sublinear theorem on planar input distributions. Matoušek gives classical fixed-dimensional partition-tree bounds. Cohen and Kaplan coordinate several weight assignments by sharing item uniforms, and Hübschle-Schneider and Sanders describe skipping under an upper probability followed by thinning. The claim here is the combination for query-dependent attention scores, paid growing-precision access and one stopped shared tape. [Afshani and Phillips](https://doi.org/10.4230/LIPIcs.SoCG.2019.4) · [Huang and Wang](https://arxiv.org/abs/2307.11585) · [Von Looz and Meyerhenke](https://arxiv.org/abs/1509.01990) · [Matoušek](https://doi.org/10.1007/BF02293051) · [Cohen and Kaplan](https://arxiv.org/abs/1206.5637) · [Hübschle-Schneider and Sanders](https://arxiv.org/abs/1903.00227)

## Finite checks

Run both scripts from the repository root with Python's standard library.

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/canonical/check_geometry.py
python3 -B artifacts/kv-cache-reuse/li-k-search/canonical/check_law.py
~~~

The geometry fixture compares 45 halfspace passes against a direct scan. It sweeps their 110 accepted spans, splits out two window addresses and obtains 10 pool spans for 11 rows, including two separately addressable equal keys. Directed rational bounds check the upper probabilities, including a log-base-two inclusion probability below \(-2^{400}\). A separate rational calculation brackets all 161 default heavy cutoffs in their respective unit intervals. The small fixture uses two-coordinate boxes to check addressing and outward cuts. The general tree complexity comes from the linked partition proof. [Geometry check](check_geometry.py)

The law fixture integrates independent complete row uniforms exactly, then separately enumerates addressed gaps and conditional local uniforms. Its two heads can stop at any of three distinct levels. The two calculations give identical probability for all 310 transcripts of proposal batches and true hit sets, including all nine pairs of stopping depths. The total mass is one, the expected number of distinct proposals is \(89/32\), and the expected number of distinct true hits is \(245/128\). These are finite rational checks of the probability law. [Stopped-transcript check](check_law.py)
