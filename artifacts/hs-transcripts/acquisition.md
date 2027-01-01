# What acquiring a hierarchical certificate would imply

A compact description of the differences between possible rows can help [construct a mask](projection.md). What would it take to **obtain** such a description? This note gives a necessary condition for acquiring one particular type of certificate. We charge scalar reads and leave computation unrestricted. All trees are deterministic.

Use raw sign Hadamards of order $d$, with any initial promise $\mathcal A$. Write $\widetilde O$ for hiding fixed powers of $\ln(2d)$. Bounds on all description sizes and ranks below are uniform. A list is short here if its **logarithm** is polylogarithmic. In particular a short list can be far too large to enumerate in near-linear time.

## Two acquisition tasks

1. Given a bank of at most polylogarithmically many unit vectors $u_i$, reach a transcript admitting one matrix $W$ as in the [hierarchical construction](projection.md#guarantee) with row norms at most one, rank bound $r=\mathrm{polylog}(2d)$ at dyadic cuts and padded size $D=\widetilde O(d)$. For each $i$ there is a short list of centers. For **every** possible raw row $a$ and input $i$, one center $c$ in its list satisfies
$$
               u_i\odot a=c+W f+e,\qquad
               \|f\|_1,\|e\|_1\le K,\quad K=\mathrm{polylog}(2d).     \tag{1}
$$
Only $W$ and the lists must be common. The witnesses may depend on the actual row. This weakens the charged certificate in several ways, including the allowance of arbitrary real centers, large lists and a large budget. The hypothesis concerns every fixed polylogarithmic bank size, with $r,D$ bounded **independently** of the size used in the argument below.
2. Given a nonempty set $S$ of $s$ physical columns, reach a transcript on which the union of all physical rows restricted to $S$ admits a short list of sign representatives at Hamming radius $\widetilde O(\sqrt s)$.

Up to polylogarithmic factors in probes, **these tasks are equivalent**. If either costs $q$ probes, then
$$
                \log_2|\mathcal A|\le\widetilde O(q+d).                \tag{2}
$$
In particular, universal near-linear acquisition of the stronger [charged certificate](projection.md#guarantee) would imply a near-linear logarithmic count of **all labelled sign Hadamards**. One can drop the arithmetic requirement, the fast circuit, and the precise slack in the threshold for this implication. The same count follows directly for a [full approximate table](directions.md#statement-and-costs) at polylogarithmic weighted radius on one constant positive input. The latter remains true with $\widetilde O(\sqrt d)$ completely arbitrary exceptional physical rows in each table.

## From approximate restricted rows to (1)

Partition the coordinates of each unit vector into magnitude levels $(2^{-j-1},2^{-j}]$ for $0\le j<\lceil\log_2(2d)\rceil$. The smaller tail has $\ell_1$ norm at most $1/2$. Request the second task separately on each nonempty level of each input. Earlier guarantees persist. In a level of size $s$ the upper magnitude is at most $2/\sqrt s$. Multiply the corresponding sign list by the true input coordinates. A Hamming error of $\widetilde O(\sqrt s)$ thus costs $\widetilde O(1)$ in $\ell_1$. Concatenate all list choices for that input with zero on its tail. This is still short. Equation (1) holds with $W=0$. Even if the rank bound for this direction must be fixed before the number of inputs, the zero matrix suffices.

## Removing the auxiliary directions by several inputs

Conversely let $r_*,D_*$ be uniform upper bounds from task 1. Set
$$
 b=\lceil32(1+r_*)(1+\log_2 D_*)^2\rceil .
$$
Use $m=O(b^2\ln(2d))$ sign vectors $\xi_i$ of length $d$ with every empirical correlation between two distinct positions at most $1/(16b)$ in absolute value. Independent fair signs work with positive probability by the exponential tail bound and a union over pairs. The list can be fixed in advance by search. The hypothesis need only hold for these modulations of normalized indicators.

Start on the requested $S$. Whenever $s=|S|>b$, call task 1 on the bank $u_i=\xi_i 1_S/\sqrt s$. Choose valid common lists and hierarchy at this transcript. They can depend on every answer so far.

Stop descending the dyadic tree whenever a node has at most $b$ active coordinates in $S$. There are at most $s\log_2 D_*/b$ internal nodes by summing the active counts level by level. The terminal nodes number at most one more. On the active coordinates in a terminal node $I$ take the span of the restrictions of all $W$ columns whose auxiliary position is **outside** $I$. Its dimension is at most $r_*\log_2 D_*$ by summing the ranks over the ancestor siblings. Write $P$ for the orthogonal projection onto the direct sum of these spaces in $\mathbb R^S$. It has blocks of size at most $b$ and rank at most $s/4$. Each column of $W$ restricted to $S$ is the sum of a vector in $\operatorname{ran}P$ and a remainder supported in its own terminal node. Indeed keep that node's original entries as the remainder. Its $\ell_1$ norm is at most $b$ by the Euclidean row bound.

Put $S'=\{j\in S:P_{jj}>1/2\}$. It has size at most $s/2$. Recurse on $S'$ until the size is at most $b$. The occupied positions and their order can change completely from one call to the next. The recursion depends only on the current transcript, never on any unknown list assignment.

Fix a final transcript. For each possible row choose its center label for every sign modulation at every stage. Group **individual rows** by these labels. There are only $\exp(\mathrm{polylog}(2d))$ groups. Consider two rows in the same group, put $z=(a-a')_S/\sqrt s$ and $D_i=\operatorname{diag}(\xi_i|_S)$. Subtracting (1) on this stage gives
$$
 D_i z=v_i+e'_i,\qquad v_i\in\operatorname{ran}P,\qquad
             \|e'_i\|_1\le 2K(b+1).
$$
The absolute row sums of $I-P$ are at most $\sqrt b$ by Cauchy and contraction on each block. Consequently
$$
 \|(I-P)D_i z\|_2^2
 =\langle e'_i,(I-P)D_i z\rangle
 \le4K(b+1)\sqrt{b/s}.                                                \tag{3}
$$
The empirical mean of $D_i P D_i$ differs from the diagonal of $P$ in operator norm by at most $1/16$, by the correlation bound and absolute row sums. This works even though $P$ is chosen after seeing the bank. Averaging the left side of (3) therefore gives at least
$$
               \tfrac12\|z_{S\setminus S'}\|_2^2-\tfrac1{16}\|z\|_2^2.
$$
If $h(S)$ counts the differing coordinates, multiplication by $s/4$ gives
$$
              h(S)\le\tfrac87 h(S')+\tfrac{16}7 K(b+1)\sqrt{bs}.
$$
The iteration converges in units of $\sqrt s$ since $8/(7\sqrt2)<1$. At size at most $b$ use the trivial bound $h(S)\le\sqrt{bs}$. Thus any one representative per nonempty group works on the original request, at radius $O((1+K)(b+1)\sqrt{bs})$. Taking the worst $K$ over the stages is harmless. The argument is existential in the probe model. It needs no procedure to produce $P$ cheaply. If desired one can search finite trees for task 2 with valid terminal Hamming covers directly.

## Counting and signing have different costs

Use task 2 only at $S=[d]$. Encode the transcript in $\widetilde O(q)$ bits. For each physical row encode the index of its representative, costing $\widetilde O(d)$ bits in total. The resulting sign table can be an arbitrary center. Every source table with these bits lies within $\widetilde O(d^{3/2})$ differing cells of it. Even a set of $\widetilde O(\sqrt d)$ exceptional rows can be replaced by a fixed default with this same radius and one extra label. By the [cofactor bound](../kh-sprint-2026-12-19/h1/cofactors.md#bounds) with all $d^2$ cells allowed, the logarithm of the number of completions inside this ball is $\widetilde O(d)$. Adding the bit counts proves (2). The approximate table case uses signed centers at Hamming radius $b_0\sqrt d/2$ for a weighted $\ell_1$ radius $b_0$. A product of polylogarithmically many short group lists at this total radius works too.

There is a direct positive implication for **probes**. Assume task 2 costs $q$ and exact bounded integer products cost $Q$. For an arbitrary bank of $m\le d$ inputs the magnitude decomposition above constructs, after $\widetilde O(mq)$ probes, short lists of tests up to $\ell_1$ errors $\widetilde O(1)$. Pick one actual normalized test per occupied list cell. All its neighbors have distance $\widetilde O(1)$ in $\ell_1$ by the triangle inequality. By the exponential bound on fair signs the expected maximum on these unit representatives is at most the square root of twice the logarithm of twice their total count. The residuals cost at most their $\ell_1$ norms. Thus the [mean-peak argument](converse.md) gives the sharp guarantee with $\widetilde O(m(q+Q))$ probes in all. Turning a list into a fast circuit is a separate matter. Nor does (2) give a near-linear identification tree by itself. The unrestricted [local bound](templates.md#consequences-for-the-mask-and-the-number-of-templates) depends on counts at smaller radii.

## Why one bank may miss the ambiguity

Take $d=G^2$ for dyadic $G$ and the [independent block signs](atoms.md) on the flat input. In raw notation use
$$
        A[(y,a),(b,j)]= W_G[a,b]\varepsilon_{yb} W_G[y,j].
$$
Fix one possible row $y=a=0$ and allow every $\varepsilon_{0b}$ independently. Its differences after normalization are constant on each block and have magnitude at most $2/G$. The block indicator columns have row norm one, and ordering each auxiliary with its own block allows rank one across a cut. The sum of the absolute coefficients is at most two. The same example works for the whole family if the only free signs have $y=0$, using the known unflipped rows as centers and zero errors. There are exponentially many patterns at large Hamming distance. Indeed among $2^G$ choices a ball of radius $G/4$ in block bits has at most $2^G e^{-G/8}$ by the fair-sign tail. Greedy packing thus gives $\exp(\Omega(G))$ rows separated in at least $d/4$ entries. All completions of this promise are sign Hadamards by summing first over $j$ for distinct $y$ and over $b$ for equal $y$.

A single flat input permits this large spread **at the same transcript**. Multiple modulations and subsequent restrictions force the collapse to a short Hamming list. The count obstruction applies to strategies acquiring such data for all requested banks. It imposes no such requirement on a procedure that tests only one mask, or on a strategy using only [partial projections](partial.md).
