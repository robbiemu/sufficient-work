# Seven probes decide 64 gradient cutoffs

**Check before building the index.** Are the checkpoint, candidate losses and gradient metric fixed, with future query losses interpolating two fixed losses? Is the decision strict positivity of their gradient dot product, or a fixed cutoff on that dot product? A single order of candidate IDs with one orientation bit per ID then suffices for exact answers at **all** real interpolation weights. The same holds at zero for cosine whenever the norms are positive. The order stores no numerical crossing locations. An exact probe is needed only at each step of a search.

For $n$ candidates the optimal worst-case cap for a finite-bit index over unrestricted real inputs is $\lceil\log_2(n+1)\rceil$ probes. It is $n$ for probes in a single parallel round. We give the exact intermediate tradeoff, an asymptotically sharp space bound and an exact space bound at full binary tree sizes. These lower bounds allow probes returning the **entire candidate gradient** and unrestricted computation. The finite-alphabet boundary is important.

This is a constrained answer to [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md). Acquiring the index can be as expensive as scoring the whole pool twice. Its intended use is repeated validation requests. It predicts the exact sign of a specified full score. It makes no assumption that output-layer and full gradients agree. A related [pilot](query-paths.md) concerns the [LESSER ranking question](https://arxiv.org/html/2610.03702v1#S6) instead.

## What is paid and what is visible

Write $g_i$ for the gradient of candidate $i$. A validation loss $(1-t)L_0+tL_1$ gives query $q(t)=(1-t)q_0+tq_1$ when $t$ is held fixed while differentiating. For fixed symmetric metric $W$, fixed per-row cutoff $\tau_i$ and fixed positive per-row scale $s_i$, the decision is
$$
 B_i(t)=[s_i\langle g_i,Wq(t)\rangle-\tau_i>0]=[a_i+b_i t>0].
$$
Ordinary dot products take $s_i=1$. A common positive query normalizer does not affect sign. The same analysis works for any supplied affine rows, including a bank of rounded coefficients combined in exact arithmetic. A held-out objective balancing two validation sources, or giving a chosen prompt extra weight against a fixed average, has this form. A checkpoint update, query-dependent change of metric, or differentiating through the choice of $t$ can invalidate it.

The indexed array is fixed before any request $0\le t\le1$. The preprocessing may inspect all rows. It returns at most $s$ **bits** in total, including any row-specific information available without a probe. There are at most $2^s$ distinct states, counting the cost of framing and any observable length. Public information such as $n$ and the query endpoints may be free, but cannot encode the unknown candidates. The input array remains available by ID. One exact probe opens one row at the current query. The upper bound needs only the exact strict decision per probed row, except the space refinement explicitly using the orientation too. A request must return every decision by ID. No answers from earlier requests are needed. The worst case includes the first request. A finite program or packet with input-dependent real constants would not have a finite bit charge.

## Construction and ties

For $b_i<0$ complement the decision, so its oriented bit is $[t\ge -a_i/b_i]$. For $b_i>0$ leave it as $[t>-a_i/b_i]$. Positive constants go first, then finite roots sorted increasingly, then nonpositive constants. At tied roots put **complemented rows first**, then the other rows. Any remaining tie may use ID. These rules make the oriented bits a string of ones followed by zeros at every $t$, including the roots, with no assumption on signs, coincidences or spacings. The exact positives of the original score are recovered by undoing the orientation. An equivalent packet may absorb constants outside the query range at either end, with the corresponding adjustment to their orientations.

The possible prefix lengths are $0,\ldots,n$. Probing the row at one-based rank $j$ tests whether that length is at least $j$. Halving the possibilities gives depth $d=\lceil\log_2(n+1)\rceil$. This certifies all other decisions, saving at least $n-d$ exact evaluations on every request. The packet can use $n(\lceil\log_2 n\rceil+1)$ bits, or $\lceil\log_2(n!)\rceil+n$ bits with a permutation index. At $n=64$ the simple encoding takes 448 bits. The former permits direct indexing. An enumerative encoding pays for recovering the permutation.

**Example.** With $1-2t,2t-1,0$ the answers at $1/2$ are all false. The oriented bits are $(1,0,0)$ in that order. Reversing the tied roots gives a nonprefix. The two endpoint sign bits of each varying row individually leave the interior sign unresolved. Exact numerical endpoint values would determine the affine function. Binary search still suffices. A nonlinear score $(t-1/4)(3/4-t)$ would pass the nonpositive endpoint check while being positive at the middle. Using the affine guarantee there is incorrect.

## The exact number of probes for a round limit

A round chooses arbitrary rows based on the packet, $t$ and earlier rounds. It sees the current batch only after choosing the entire batch. For at most $R\ge1$ rounds and a total cap $k$, put $k=Rq+j$, $0\le j<R$. The necessary and sufficient condition is
$$
 (q+1)^{R-j}(q+2)^j\ \ge\ n+1 . \tag{1}
$$

**Upper bound.** A round of $m$ ordered rank tests can split the remaining ordered possibilities into at most $m+1$ consecutive bins of any prescribed sizes. Plan batch sizes whose $(m+1)$ factors have product at least $n+1$. At each step split into bins of size at most the product of the remaining factors, omitting tests at unnecessary empty bins. This achieves the cap. Equalizing the batch sizes up to one maximizes the product because moving a unit from a larger to a smaller integer increases it whenever their difference exceeds one.

**Lower bound.** Restrict to gradient keys $t-x_i$, $0<x_i<1$, with all $x_i$ distinct. These occur with $q(t)=(t,1)$ and $g_i=(1,-x_i)$ in dimension two. They are also genuine loss gradients. At the zero parameter of a binary logistic model with label zero, the gradient is half the input, so twice the displayed vectors as features give exactly these gradients. This realizes both query endpoints with the same fixed checkpoint. Reversing the sign of a candidate feature will also realize the orientation choices below.

Color each $n$-tuple of distinct rationals in $(0,1)$, taken in increasing order and assigned to the IDs in that order, by its packet. There are finitely many colors. There is an infinite subset on which every such tuple has the same color. For completeness, the infinite Ramsey argument is by induction on tuple size. For singletons use infinite pigeonhole. In an enumeration choose a first point and thin the tail to an infinite set homogeneous for the induced coloring of tuples one shorter with that point adjoined. Repeat on successive tails. Keep infinitely many chosen points with the same induced color. Any tuple of them has that color by its first point in the enumeration. The coloring itself always uses the numerically sorted tuple. This argument needs no continuity of the preprocessor.

Choose $2n$ retained numbers $l_1<\dots<l_n<h_1<\dots<h_n$ and fix $t$ between $l_n$ and $h_1$. For each $p=0,\ldots,n$ take $x_i=l_i$ for $i\le p$ and $x_i=h_i$ otherwise. The same packet serves all $n+1$ inputs. They require distinct outputs. Even a full row probe at index $i$ now has only two possible answers, determined by $i\le p$. A batch of $m$ such probes thus has at most $m+1$ possible replies. The maximal leaves of an $R$-round strategy with cap $k$ are bounded by the maximum product of $R$ factors $(m_j+1)$ with $\sum m_j\le k$. Indeed after any first batch of size $m$, each branch has at most the corresponding maximum for $R-1,k-m$. This proves (1) even with response-dependent batch sizes.

| Rounds | 1 | 2 | 3 | 4 | 5 | Fully sequential |
|---|---:|---:|---:|---:|---:|---:|
| Minimum cap at 64 | 64 | 15 | 10 | 8 | 7 | 7 |

The argument is deterministic. For probability-one exactness with a sure cap it also applies by fixing the random tape simultaneously on the countable class of rational instances and rational requests. Bounded-error screening has a different price.

## How small can the summary be?

For the remaining space statements allow each probe to return a row's whole pair $(a_i,b_i)$ or the corresponding gradient. With a gradient oracle all scales and cutoffs needed to recover these coefficients must be public or included in the probed row. Count all instance-dependent bits outside the raw row oracle. Take worst cases over unrestricted affine rows, or use the fixed public family $q(t)=(t,1)$ with zero cutoff and unit scales realizing the hard subclass above. A given degenerate family such as a constant query can be easier. Write $S(n,k)$ for the minimum number of packet bits at adaptive cap $k$. Below $d$ it is infinite. At $n$ it is zero.

**Exact full-tree result.** If $n=2^d-1$ and $k=d$ then
$$
 S(n,d)=\lceil\log_2(n!)\rceil+n-d. \tag{2}
$$
For the upper bound use a perfect median search tree of the ordered rows. Every search visits exactly one row at every depth. At each depth choose a reference orientation bit and store all the other bits there XOR that bit. Every probe also supplies its row's orientation, so all bits at that depth are known. The search compares using the probed row, requiring no other orientations until output. The $d$ missing bits need never be stored.

For necessity color a rational $n$-subset by the **vector** of packets for all $n!$ assignments of its ordered values to the IDs and all $2^n$ choices of slope signs, using $g_i=\pm(1,-x_i)$. Thin once as above. Each permutation and orientation vector then has a packet independent of the choice of sorted values. Again split $2n$ numbers and choose one $t$ as above. On a particular permutation give the ID of rank $i$ the lower value $l_i$ on prefix lengths $p\ge i$, and $h_i$ otherwise. For fixed signs and permutation the $2^d$ outputs force a full binary decision tree. At the root **only the median rank** divides the outputs equally. Inductively every probe on every path has the median rank of its remaining interval.

Consider two permutations with the same signs and packet. At the root the queried ID is the same, and has the same median rank. Its two numerical replies coincide for the two permutations on the corresponding branches. Induct down both branches. All ranks get probed somewhere in this tree, so the permutations must coincide. Finally fix the branch path for $p=0$ with one packet and allow the signs to vary. A queried rank is still forced by the previous splits. Its value is $h_i$ for that rank, so the response at a fixed history reveals at most one further bit, the sign. The $p=0$ output specifies **all** signs. Thus at most $2^d$ sign vectors, each with a unique permutation, can share a packet. Counting packets proves (2).

**All caps.** Uniformly for $d\le k<n$,
$$
 S(n,k)=\Theta\big(n\log_2(n/k)\big).
$$
Moreover its ratio to $n\log_2(n/k)$ tends to one as $n/k\to\infty$.

*Lower bound.* Use $m\ge2$ possible distinct thresholds, fixed positive slopes and $m-1$ query values separating consecutive thresholds. Across these queries the output labels identify the whole $m$-ary word of length $n$. In each query at most $k$ answers take values in an $m$-element set, even for the full gradient oracle on these inputs. Pad a shorter path with dummy responses. Given a packet and query, its deterministic rule reconstructs all addresses from the answers. Hence
$$
 S(n,k)\ge \max_{m\ge2}\ (n-k(m-1))\log_2 m.
$$
Taking $m=2$ handles $n/k\le2$ since $n-k$ and $n\log(n/k)$ are comparable there. For $r=n/k\ge2$ take $m=1+\lfloor r/2\rfloor$. To get the leading constant as $r\to\infty$ instead take $m=1+\lfloor r/\log_2 r\rfloor$.

*Upper bound.* If $n-k\le n/3$, packetize $n-k$ disjoint triples using (2), spending four bits and two probes per triple. Read every other row. Otherwise $r>3/2$. When $k<2d$ use the whole sorted order. This costs $n(\log_2 r+O(1+\log\log(n+2)))$ bits, with $\log r$ of order $\log n$ as $n$ grows in this case. When $k\ge2d$ split the sorted order into $g=\lceil n/\lfloor k/2\rfloor\rceil$ contiguous buckets. For every ID store its bucket, its orientation and whether it is the last member in sorted order of its bucket. Binary search the $g$ final rows for the first bucket whose last bit is zero, spending at most $d$ probes. Earlier buckets are all ones and later buckets all zeros. Open every remaining row of that one bucket if it exists. This costs at most $k$ probes and $n(\lceil\log_2 g\rceil+2)=n(\log_2 r+O(1))$ bits. These arguments prove both bounds.

For binary or other finite representations zero probes may instead be possible. With $m$ possible internal threshold locations in $(0,1)$ and arbitrary signs, no row access and all real requests, the $\lceil n\log_2(2m)\rceil$ bits for the exact threshold labels and signs are also necessary by counting distinct decision functions. A lower bound for unrestricted real thresholds is not a lower bound on a compressed floating-point cache.

## Nonzero cosine cutoffs

Suppose $q(t)$ never vanishes and each $g_i\ne0$. Check the former by minimizing a scalar quadratic over $[0,1]$. At positive cosine cutoff $\rho$, row $i$ is true exactly where
$$
 g_i^\top q(t) - \rho\|g_i\|\,\|q(t)\|>0.
$$
This is a superlevel of a concave function and hence an interval, possibly empty. At negative cutoff the **false** set is the closed interval given by the non-strict positive-cutoff test on $-g_i$ with threshold $-\rho$. Use endpoint values and roots of the squared equation, retaining the sign of the unsquared inner product. If the polynomial vanishes identically the fixed sign on the segment decides the constant case, since $\rho\ne0$ and both norms stay positive.

There are at most $2n$ changes across all rows. Sort them with changes that apply **at** a coordinate before those that apply **after** it. A singleton false interval uses both changes at the same point in that order. Store the initial bits and the sequence of row IDs and event types. An event can be tested by probing its row and recovering its two endpoints, including which change is meant. Thus finding the number of changes that have taken effect needs at most $\lceil\log_2(2n+1)\rceil$ probes, and applying their toggles gives every answer. This upper bound uses full geometric probes, with exact degree-two comparisons. It makes no optimality claim at nonzero cosine cutoff. In particular the zero-cutoff orientation-only encoding need not suffice.

## Setup, verification, and use

Count one exact score when a row is opened for the current request. With $n$ gradients of width $D$ already available, setup of the dot-product case costs two endpoint contractions per row, or $O(nD)$ multiply-adds after preparing the two query vectors. If the gradients are absent, all forward and reverse work needed to get them is additional. Sort in $O(n\log n)$ exact comparisons. Verify a supplied permutation, all orientations and consecutive adjusted root order in $O(n)$ row checks, including duplicate-ID detection. Denominator sign normalization permits cross multiplication. A query uses at most $d$ probes, plus the cost of returning the answer. Materializing an unsorted answer costs $O(n)$ writes in a simple implementation. Without a trusted offline check, repeat the verification and pay those reads. The model assumes immutable rows and a checked packet, not silently altered values.

If raw rows store affine coefficients, a probe can be one multiply, one add and one comparison. The separate return work can then dominate the saving. If a direct system stores numeric transitions it may perform **no** full dot products either. Compare against that alternative as well as direct rescoring. If the raw bank instead serves genuine on-demand gradient probes, count the construction and verification gradients before claiming any saving. No reduction in total work for a first request follows.

See [the predeclared comparison](../../plans/cut-order.md) and [exact small checks](test_cut_order.py). The full-tree bit result and lower bounds are written arguments. The condition for the theorem is visible from the checkpoint and query interface. Coverage on the measured stored features is separate from feasibility on fresh models or across optimization steps.
