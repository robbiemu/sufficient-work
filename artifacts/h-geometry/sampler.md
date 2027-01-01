# Recovering orthogonal row patterns with unknown repetitions

We are given scalar sign access to $K h$ physical rows of length $t=2^r$. There are $K\le t$ mutually orthogonal sign patterns, each repeated exactly $h$ times in any order, with independent whole-row sign changes allowed. The numbers $t,h$ are known. Find the partition into types up to sign.

**Claim.** Deterministic discovery, including the pattern values up to sign if desired, costs $\widetilde O(Kh+Kt)$ probes and time. The [flat application](blocks.md) takes $h=K=t$, with no Walsh hypothesis on the factors. The guarantee presumes the repetition and orthogonality hypotheses. It does not certify them.

Normalize each physical row by its first entry and cache this anchor. All copies of a type now agree. At a node of the recursion the physical rows are a union of $k$ whole types. The number $k$ is the size divided by $h$. Stop if $k=1$. Otherwise denote the normalized distinct rows by $u_y$ and put $b_j=k^{-1}\sum_y u_{yj}$. Then
$$
 \sum_{j=1}^t b_j^2=t/k.
$$
This identity is the squared norm of the mean of orthogonal rows. We need just **one column** with small absolute bias. Finding it determines a split even though the types themselves are unknown.

## A short list of candidate columns

Start with the first $s=\min(t,2^{\lceil\log_2(8t/k)\rceil})$ columns. The average of $b_j^2$ on this list is at most $1/k$ if $s=t$, and at most $1/8$ otherwise. Thus $B(S)=s^{-1}\sum_{j\in S}|b_j|$ starts at most $1/\sqrt 2$. The size bound $s\le16t/k$ will pay for discovery. At each step halve the current list $S$ and keep one half. Use fresh estimates on the new list. The original index set of physical rows stays unchanged until there is only one column left.

## A deterministic schedule of probes

Use the explicit averaging sampler of [Xun and Zuckerman, Section 2.1, Theorem 11](https://drops.dagstuhl.de/storage/00lipics/lipics-vol339-ccc2025/LIPIcs.CCC.2025.6/LIPIcs.CCC.2025.6.pdf#page=9) with constant $\alpha=1/2$. See also [Goldreich, Theorem 6.1 and footnote 7](https://www.wisdom.weizmann.ac.il/~/oded/COL/samplers.pdf#page=17) on the use of [Guruswami, Umans and Vadhan](https://salil.seas.harvard.edu/sites/g/files/omnuum4266/files/salil/files/acm2009.pdf#page=22). The [original Corollary 7.3](https://www.math.ias.edu/~avi/PUBLICATIONS/ReingoldVaWi2000.pdf#page=29) imposed an additional restriction on the accuracy. We use the later statement.

Write $\epsilon=1/(256r)$ and $\delta=\epsilon/(2k)$, with $r\ge1$ at any nontrivial node. Rounding these parameters down to dyadic powers within a factor of two has no effect on the bounds. For a power-of-two list of length $s>1$ the sampler takes
$$
 R\le\log_2 s+\tfrac32\log_2(1/\delta)+O(1)
$$
bits. It returns a list of $\mathrm{poly}(1/\epsilon,\log(1/\delta))$ slots in time polynomial in the input and output lengths. For every fixed subset of slots, the frequency it sees differs from the true fraction by at most $\epsilon$ except on a $\delta$ fraction of the $2^R$ seeds.

Index the physical rows of the node from zero in $n=\lceil\log_2(kh)\rceil$ bits. If $R\le n$, use the first $R$ bits of each index. If $R>n$, append **every** suffix of length $R-n$ to each index. Read the sampler's slots from the corresponding physical row, counting repeated slots with multiplicity. Neither the assignment of seeds nor the halving rule uses random coins.

To prove the guarantee, consider the complete cube of length $\max(n,R)$ including unused indices. A given type takes up at least $1/(2k)$ of this cube. For any fixed subset of slots, at most $2k\delta=\epsilon$ of the strings in that type can be bad for the indicator of that subset. On averaging, the distribution $p_y$ of slots across all the strings for type $y$ differs from uniform by at most $2\epsilon$ on the subset. This holds for every subset, hence in total variation. There is no claim that a single seed works simultaneously for all subsets. Reapplying the bound after an adaptive halving is legitimate because it concerns the entire deterministic schedule on the new list.

## Selecting a half

Let $e_j$ be the sum of observed signs at slot $j$ divided by the total number of probes in this schedule. Each type contributes equally. Therefore
$$
 e_j=\frac1k\sum_y u_{yj}p_y(j),\qquad
 \sum_{j\in S}\left|e_j-\frac{b_j}{s}\right|
 \le\frac1k\sum_y\|p_y-\mathbf1/s\|_1\le4\epsilon .
$$
Keep the half $D$ with smaller sum of $|e_j|$, choosing the first on ties. The rise $B(D)-B(S)$ equals the sum of $|b_j|/s$ on $D$ minus that on the other half. Its estimate is nonpositive and the absolute error is at most $4\epsilon$. After at most $r$ such steps the final column satisfies
$$
 |b_j|\le1/\sqrt2+1/64<3/4.
$$
Read that column on all physical rows of the node. Both children keep whole types and contain at most $7k/8$ types each. Depth is $O(1+\log K)$.

For each halving the number of strings evaluated is at most $kh+2^R=O(kh+t\sqrt k\,r^{3/2})$. A node therefore costs $\widetilde O(kh+t\sqrt k)$ including sampling, indexing, counting and partition. At any depth the sum of $k$ over nodes is at most $K$ and $\sqrt k\le k$. Reading a representative of each leaf in full adds $Kt$ if needed. This proves the claim.

## What the small checks test

At $t=4$, the usual Walsh rows have absolute column means $(1,0,0,0)$. Exact halving retains the last two columns, then the third on a tie. Each child has absolute means $(1,0,1,0)$ and splits on the second. A shortcut can fail. If every type samples uniformly except for omitting one constant column, total variation is $1/t$ yet that column appears to have zero bias. A one-shot minimum can select it. On a two-slot panel the same omission costs $1/2$ in total variation.

Run `python3 -B artifacts/h-geometry/sampler.py`. It tests the halving rule with explicit finite sampling schedules whose type-wise errors are checked against the hidden truth. This is a test of the reduction. The general construction and its asymptotic cost use the published sampler theorem. The small schedules do not implement that theorem.
