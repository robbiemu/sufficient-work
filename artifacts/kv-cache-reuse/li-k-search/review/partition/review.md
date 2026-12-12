# Independent review of bit-priced halfspace sums and address spans

**Verdict — supports.** For fixed \(d\ge2\) and rational \(1-1/d<\beta<1\), the append-only integer-key index gives worst-case \(O(n^\beta\operatorname{poly}(b+\log(n+1)))\) query bit work and aligned-line accesses, with \(O(n^\beta)\) disjoint spans. It uses \(O(n(b_K+\log(n+1)))\) published bits and expected \(O(n\operatorname{poly}(b_K+\log(n+1)))\) total construction work for a fixed history. Each writer tape terminates. Every accepted tree is valid for all future integer queries, including queries wider than the stored keys. The same traversal gives exact counts and signed sums of a fixed number of finite BF16 coordinates. [Reviewed proof](../../partition/proof.md)

The final proof has SHA-256 `bd70f06b3412030943ef5da8396f0a5eb77a052fa65fa55b61518d2f43070d5f`. The audit started at `2fea7834095b3fe0a4e64a491b28be5c3897845073bd935c9ebccd245806efd1` on base commit `e0c0c0d72ff12721ba72744eae3bac4cd69611b0`. Reversing the citation and its accompanying wording in the final paragraph recovered the original hash. The author checker has SHA-256 `d7007c5665e0b785954baae79a74db7528a1794dcda92cadb80f777a20628876`. [Pinned inputs and review files](SHA256SUMS)

## Geometry and finite integer predicates

Matoušek allows unbounded intersections of \(d+1\) halfspaces. The definition preceding Theorem 3.1 uses relatively open simplices, permits lower-dimensional faces in degenerate positions, and permits geometric overlaps. The proof even uses all of \(E^d\) for its last class. The affine hull of a face has codimension at most \(d\). Within the hull, discard identically active constraints and use strict inequalities for the relative facets. At most \(d+1\) inequalities are needed. Tautologies pad the coefficient list. A hyperplane with a positive and a negative witness in a simplex meets it by convexity and does not contain it. Thus the paper's crossing bound applies to the split test. [Matoušek, footnote 2 and Theorem 3.1](https://doi.org/10.1007/BF02293051)

For each \(r\), the sample-size inequality eventually holds because its exponential right side dominates a polynomial in \(L\). Searching multiples of \(r\) gives an admissible \(s=L/r\). The sample partition has at most \(r\) classes and each has fewer than \(2s\) members. Empty cells pad the tuple. Because \(\beta>1-1/d\), \(k/r^{1-1/d}\) grows without bound along the specified sequence. Searching the first-order sentences eventually finds true parameters without prior knowledge of the crossing constant. Each sentence quantifies over a finite sample and coefficient tuple and excludes common split witnesses for every subset of \(k+1\) labels. The capacity disjunction is finite.

A nonempty semialgebraic subset of \((-1,1)\) with missing infimum \(a\) contains an interval \((a,a+\epsilon)\), including when \(a=-1\). Its initial interval has supremum \(c>a\) and contains the midpoint. Applying this selection to successive projected fibers gives a unique full witness. The normalization, infimum, supremum and interval inclusion have ordered-field formulas. The formulas use rational constants, so effective elimination gives integer polynomial sign predicates after clearing fixed denominators. Membership and both query tests refer to the same unique tuple. It may be any tuple satisfying the capacity and split conditions, including cells from the larger allowed family. [Collins, *Quantifier Elimination for Real Closed Fields by Cylindrical Algebraic Decomposition*](https://doi.org/10.1007/3-540-07407-4_17)

The polynomial degrees, arities, coefficient widths and number of tests depend only on \(d,\beta\). For \(B\)-bit arguments, each monomial and every partial sum has \(O(B+1)\) bits. Ordinary signed integer operations consequently take \(\operatorname{poly}(B+1)\) bit work. Each node stores original sample coordinates. Descendants do not inherit constructed coordinates, and future query operands are free variables in these predicates.

## Allocation, random tapes and progress

The stated growth bound includes zero signs. Adding a hyperplane contributes at most two additional arrangement faces per old face it splits. The intersections identify distinct faces in the restricting hyperplane, including in degenerate arrangements. Taking the product over affine forms bounds all subunion complements, even after a tuple is selected from the sample. For a fixed bad range an independent sample fraction has variance at most \(1/(4L)\). Chebyshev at \(\delta/2\) gives failure probability at most \(1/(L\delta^2)\le1/2\). Independently swapping the entries of every pair and applying the sign-sum bound gives the one-pattern tail \(\exp(-L\delta^2/8)\). The specified \(L\) absorbs the \((1+4L)^D\) patterns and factor two with failure probability at most \(1/8\). Sampling is uniform over distinct-key representatives, with replacement. When \(m>4L^2\), a repeated index has probability less than \(1/8\) per sample, and repeats are rejected before invoking the set theorem.

Let \(N_J\) be the number of keys whose entire ordinary neighborhood lies in \(J\). The sample assignment bounds its empirical fraction by \(2|J|/r\). The simultaneous deviation bound gives \(N_J\le |J|\lceil2m/r\rceil+\lceil m/r\rceil\). For any set of keys \(X\), choose \(J\) to be the union of its ordinary neighborhoods. Then \(|X|\le N_J\), and every key also has access to the exceptional label. This proves the capacitated Hall condition. Grouping by type gives a fixed-size integral flow network with \(O(\log m)\)-bit capacities. Shortest-augmenting-path max flow has a capacity-independent augmentation bound. Checking membership and capacity against every assigned key makes an unrepresentative accepted sample safe.

**A covered key can require the exceptional child.** With \(r=3,m=6\), let five keys have only ordinary label 1 and the sixth only ordinary label 2. A three-key sample containing two of the former and one of the latter meets the sample capacity and every one-sided \(1/3\) inequality. All six keys are covered. Ordinary capacity four forces one of the five into the exceptional child. This small instance tests the allocation lemma.

The capped index draws are exactly independent uniform draws conditional on all completing. Summed across positions, the probability of an incomplete draw is at most \(1/8\). The repeat and deviation bounds then give round success probability greater than \(1/2\), so the expected number of random rounds is at most two. With \(H=(L+3)\lceil\log_2m\rceil\), the exhaustive path has probability at most \(m^{-(L+3)}\). Its \(m^L\) candidates cost at most \(O(mP)\) each for the stated bit polynomial \(P\). This branch contributes at most \(O(m^{-2}P)\) in expectation. Positive success probability on the finite set of tuples implies the exhaustive search finds a valid tuple on every tape.

## Recursion, addresses and attention

The shifted affine function \(2Q^\top x-2T+1\) is odd at integer keys and positive exactly at and above the inclusive threshold. Every nonempty assigned ordinary cell has a key of strict sign, even when \(Q=0\) or the cell is a point. One-sided children can be classified without recursion. At most \(k\) ordinary children and one exceptional child require recursion. Each has at most \(3m/r\) distinct keys since \(m>4L^2\). The exact choice of \(p,q,r,k\) gives

\[
\sum_{\mathrm{recursive}\ i}m_i^\beta
\ \le\ (k+1)(3/r)^\beta m^\beta\ =\ \tfrac12 m^\beta.
\]

Each visited node weighs at least one, so a geometric sum bounds the visits across depths. The fixed fanout and raw cutoff pay for child tests and emitted spans. The constant shrinkage bounds the depth, and at least two children are nonempty at each internal node. There are \(O(m)\) nodes in a static block with \(m\) distinct keys.

Multiplicity stays with original row IDs and signed BF16 sums. Assigned children are disjoint even when their geometric cells overlap. Depth-first concatenation makes every accepted child or equal-key run one interval in the same permutation. Finite BF16 values are integer multiples of \(2^{-133}\) with fixed-size coefficients, so the exact signed sum of \(n\) rows uses \(O(1+\log(n+1))\) bits. Forward and reverse permutations each use \(O(n\log(n+1))\) bits. A fixed number of original sample keys plus pointer, count and span fields per node gives the published space bound. Addresses and all aligned lines covering each field are charged in the random-access model.

Expected node-build cost is uniform conditional on its population. At every depth the total distinct-key count is at most the static block's row count. Summing conditional expectations over the bounded depth pays for that block. Each original row enters at most one build at each carry level. Occupied block sizes are distinct powers of two, whose \(\beta\)-powers sum to \(O(n^\beta)\). A carry can change the permutation of the prefix.

In dimension 128, \(\beta=255/256\) satisfies the hypothesis. Exact counts support maximum bisection in the growing-width bracket. The deterministic \(0.036M\) certificate requires exact bin counts and signed sums. The shared-mark proof needs exact maxima and endpoints in a common order, refined over all cuts and split at window slots via the reverse permutation. Both substitutions follow. The sampler retains its preassigned grid, fresh ideal tape, almost-sure query termination and expected output-size term. A dense sample can include every pool row. [Deterministic interface](../../../rolling-pilots/length-scaled-regions/paid-query/precision.md) · [Shared-mark interface](../../canonical/proof.md)

## Independent computational evidence

The checker imports no code from the construction. The symbolic fixture starts with the open fiber \(W(a)=(\sqrt a,\infty)\) for \(a\ge0\). The proposed choice selects \(u=1+2\sqrt a\), irrational for \(a=2\). For the lower-dimensional ray \(y=0,\ x<u\), membership and both strict side tests reduce to integer polynomial signs in \(a\) and the query operands. Six real-arithmetic counterexample searches returned unsatisfiable, including elimination of a quantified witness on an open interval. Separate tests use exhaustive individual assignments and an explicit multilevel interval forest. [Symbolic fixture](selected-ray.smt2) · [Independent checker](audit.py) · [Receipt](receipt.json)

| Independent check | Result |
| --- | --- |
| Admissible population/sample type multisets, \(r=3,m=6,L=3\) | 8,412 feasible full assignments, including 18 all-covered cases requiring the exceptional child |
| Four-trial bounded index sampler | 143,616 tapes with equal completed counts for every index |
| Forced finite fallback on the six-key example | 18 capped failures followed by a feasible tuple at enumeration position 12 |
| Exact potential identity | Nine exponent/parameter pairs |
| Nine append prefixes with duplicate keys, signed BF16 extrema, exact ties and 4,096-bit query directions | 1,737 queries agreed with exhaustive original-ID membership, counts and sums |
| Multilevel forest traversal | 4,971 ordinary recursions, 8,991 exceptional recursions and 11,030 whole-child acceptances |

The dimension-dependent initializer and general predicates are established by proof. The executable fixtures instantiate selected components. No practical crossover was measured. Worst-tape construction can enter exhaustive enumeration. The space statement covers the published index of the current prefix.

Matoušek's Theorem 5.1 gives the classical geometric near-\(n^{1-1/d}\) bound. Chan's Corollary 7.3 gives canonical subsets and Corollary 7.6 concerns even-dimensional halfspace emptiness. The exponent improvement here is relative to the earlier bit-priced repository construction. Gupta et al. already use weighted halfspaces for attention. The updated citation uses the ICLR proceedings numbering for Theorem 3.1 and Lemma 3.5. Huang and Chen's Lemma 6.3 charges explicit matches and \(ng^{\lfloor d/2\rfloor-1}\) construction up to polylogarithms. Their Lemma 6.7 assigns target-space envelope cells an owner and conflict lists. [Matoušek](https://doi.org/10.1007/BF02293051) · [Chan](https://tmc.web.engr.illinois.edu/optpt.pdf) · [Gupta et al., proceedings](https://proceedings.iclr.cc/paper_files/paper/2026/hash/8a01099096c85890b1d1aff3c6b4ea56-Abstract-Conference.html) · [Huang and Chen](https://arxiv.org/abs/2611.06055)

Run from the repository root. The independent Python runner uses the Z3 shared library for the SMT-LIB fixture. Recorded versions are Python 3.12.16 and Z3 4.13.3.0. The author checker returned `40095 Hall/flow cases and 405 span/sum queries passed`.

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/partition/check.py
python3 -B artifacts/kv-cache-reuse/li-k-search/review/partition/audit.py
sha256sum -c artifacts/kv-cache-reuse/li-k-search/review/partition/SHA256SUMS
~~~
