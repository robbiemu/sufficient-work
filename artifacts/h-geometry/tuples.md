# Finding the second rows without searching through tables

In the [one-cut problem](scattered.md) with unit-label multiplicity at most $b=\mathrm{poly}(n+1)$, one can choose the second probes using $2^{O((n+1)^2)}$ elementary operations. This saves the enumeration of all compatible tables. It still exceeds the near-linear target. The first batch is generated in near-linear time, the overall probe count is near-linear, and both address lists are deterministic.

The [stability proof](scattered.md#stability-for-an-entire-set-of-possible-replies) matches whole functions across completions. We can get by with less. If the first batch actually **shows $m$ distinct patterns** on one row list among the columns of a coset with $m$ slots, that list necessarily distinguishes them. The learner can count distinct patterns without knowing the slot assignments.

## Many lists to choose from

Use the anchor and unit reads. For each possible cut $0\le c<n$ use $s=c+1$ and $C=2^c$. At $c=n$ labels are distinct. Give each physical column a list of $s$-bit words by the [disperser construction](scattered.md#a-first-panel-that-works-before-the-labels-are-known) with threshold $K=C$, stopping just before applying the rank maps. Thus any $C$ columns cover more than $15/16$ of the words.

Take a multiset $B$ of bias at most $\epsilon=1/(4b)$ on $s$ bits. This means every nonconstant Walsh character has absolute mean at most $\epsilon$ on it. The [field construction](../kh-sprint-2026-12-19/h1/polynomial.md#an-upper-tail-bound-for-small-bias-translates) costs $\mathrm{poly}(n+1)$ including generation. For each word $t$ define a row list
$$
 L_t=(H^\top(t+f))_{H,\,f\in B}
$$
using all rank maps with $s$ outputs. In batch one, at each column with assigned word $z$, read the lists $L_{z+e}$ for **all** $e\in B$. Take every assigned word. The number of reads per column beyond the anchors remains polynomial in $n+1$.

For any real function $h$ on words, Walsh expansion and orthogonality give
$$
 \mathbb E_t\left(\mathbb E_{e\in B} h(t+e)-\mathbb E h\right)^2
 \le\epsilon^2\operatorname{Var}(h).
$$
Indeed averaging on $B$ multiplies each nonconstant coefficient by a number of magnitude at most $\epsilon$. Here and below $t$ is uniform on all words.

1. **Coverage.** Each true slot appears at $C$ physical columns. Put $h$ equal to the indicator of the union of their assigned words. If no copy supplies $L_t$, the inner average is zero. Since $\mathbb E h>15/16$, the fraction of missed $t$ is at most $(16/15)^2\epsilon^2<2\epsilon^2$.
2. **Separation.** For two different slots in a true coset, their product depends on $w$ and a nonzero character bit of $v$, as in [the slot formula](scattered.md#one-hidden-space-and-many-copies). Choose a rank map $H$ whose transpose followed by this projection is bijective. Their product at $H^\top t$ is a balanced sign $h(t)$. If the corrections agree on $L_t$, its inner average is one. Thus the fraction of such $t$ is at most $\epsilon^2$.

For a true coset with $m\le b$ slots, the fraction missing coverage or separation is at most $(2b+\binom b2)\epsilon^2<1/2$.

## Counting the patterns

For each $c$ enumerate the affine $c$-flats of labels by listing generators and translations. Duplicates are harmless. Keep only flats on which the observed multiplicity is a constant $m\ge2$. For each such flat record the centers $t$ for which the first batch contains exactly $m$ distinct correction patterns on the full list $L_t$ among its physical columns. Count only complete lists observed at a single column. Keep the flat's set of centers if at least half the centers qualify.

Every true coset needing separation survives, and every recorded center for it separates all its slots. False flats impose no correctness requirement. For each $c$ greedily choose a center hitting at least half the remaining sets, possible by averaging, and remove the sets it hits. There are at most $2^{n^2+n}$ sets per $c$, so $O((n+1)^2)$ lists suffice per guess. Each enumeration or greedy pass costs at most polynomial work in $d$ per flat, giving the claimed time bound.

In batch two read the selected lists on all columns along with the [dense decoder's second request](dense.md#second-batch-and-recovery-with-a-given-cut-bound). This identifies every physical assignment to the recovered lists. No further probes are needed.

For example, at multiplicity two the presence of just one pattern at a center might reflect sampling the same slot twice. Two distinct patterns certify the distinction for a true coset. The test does not certify that a proposed flat **is** a true coset. Replacing enumeration by just inspecting the span of the label multiplicities can leave many candidate flats, as in [the examples with two copies](directions.md).
