# Fourteen full gradients suffice when the readout order is known

There are 64 IDs. The tentative order is available before probing. A probe reveals the full candidate gradient and the reference key. The true pair of orders is fixed before the diagnostic draws its coins. Use a common deterministic priority for ties. Approve with certainty on **every identical pair of orders**. If Kendall $\tau<1/2$, require approval probability at most $1/20$ on **each such panel**. No other coverage is required.

**The least worst-case adaptive cap is 14.** The [lower bound](../known-lower/README.md) holds even with full numerical replies, the complete query, all projected gradients and unit candidate lengths. The upper bound only needs comparisons. When the readout order is still unknown and the unprobed IDs are interchangeable, the [earlier answer](../../../tc-overnight/t/theory/prehead.md) is 17. The information about head positions saves three full probes under this particular promise.

[Plan](../../plans/known-order.md) · [Integer certificate](check.py) · [Transcript](check.txt) · [Different promises for membership and direction](../../papers/selection.md)

## The diagnostic

Number the rows $i=1,\ldots,64$ in tentative order, best first. Set $w_i=\max(i-1,64-i)$ and give the row weight $(513/500)^{w_i-32}$. Independently in each half sample **one seven-element subset with probability proportional to its product of weights**. Probe these 14 candidates. Approve if their two induced orders agree exactly. On refusal complete the remaining 50 gradients for a full fallback if required.

The weights favor extreme ranks, where a single change can invert many pairs. Drawing seven per half also hinders attacks concentrated on one end. These are subset probabilities. Drawing sequentially in proportion to the remaining weights defines a different rule. For exact sampling use integer weights $W_j=513^j500^{31-j}$ for $j=w_i-32$. Compute elementary symmetric sums $e_t$ through degree seven on suffixes by the usual include-or-omit recurrence. At remaining count $t$ the next inclusion probability is $W_j e_{t-1}(\text{suffix after})/e_t(\text{current suffix})$. This uses $O(64\cdot7)$ integer updates, space for those denominators and exact random choices. The fixed rational sampler can use fair bits with finite expected work and no stated worst-case coin cap. All head costs, probe work, comparisons and the requested output still count.

A uniform 14-subset fails. Reverse the first nine rows and put them last. There are 531 inversions and missing all nine has probability $\binom{55}{14}/\binom{64}{14}>.09$. The new rule's certified risk is at most **.0496927925**. This is an upper bound, without a claim that the rule minimizes risk. At 13 probes [a distribution on changed rows](../known-lower/README.md) gives risk at least .05019109 for some fixed panel. The diagnostic concerns Kendall only. A single inversion can reverse a centered update.

## Proof outline

Use the inversion graph of the two total orders. A sample passes exactly if it is an independent set. There are 2,016 pairs, so failure starts at 505 inversions. We can reduce to exactly 505 by interchanging adjacent inverted rows **in the reference order**, deleting one inversion at a time while keeping the sampling law fixed.

The certificate bounds the probability of passing in two ways. A graph bound works when most inversions remain even after removing several high-degree rows. An order bound controls the probability of having missed those particular rows. In a general graph a middle row can be adjacent to all others at little cost. For inversions, disagreements on both sides of it create many more disagreements among the remaining rows. This is what the graph bound alone misses.

## 1. Weighted subsets after conditioning

Given inclusions and exclusions, each half still has the product law on the remaining number of items. Write $W$ in increasing order. The probability of avoiding $u$ specified vertices when drawing at least $s$ from at most $32-i$ in one half is at most
$$
 A(i,u,s)=\frac{e_s(W_{\mathrm{largest}\ 32-i-u})}
                   {e_s(W_{\mathrm{largest}\ 32-i-u}\cup W_{\mathrm{smallest}\ u})}.
$$
There must be at least $u$ available before drawing. Use numerator zero for insufficient allowed vertices. The union here is of lists.

To check monotonicity, $e_t^2\ge e_{t-1}e_{t+1}$. This follows by induction on positive weights. Multiplying by $1+wx$ changes the adjacent determinant to a sum of the old determinants with coefficients $1,w^2$ and the middle term $w(e_t e_{t-1}-e_{t-2} e_{t+1})\ge0$ by the same ratio ordering. Use zero coefficients outside the available range. Thus a specified row's inclusion probability
$$
 \pi(v,L,s)=\frac{v e_{s-1}(L)}{e_s(L)+v e_{s-1}(L)}
$$
increases with the number drawn and its own weight, and decreases on increasing or adding other weights. For the last assertion expand the two polynomials in one other weight and apply the adjacent determinant. Avoidance of a fixed list is a product of successive conditional noninclusion probabilities, so is nonincreasing in the number drawn and increases on increasing or adding allowed weights. Decreasing forbidden weights increases avoidance directly from the fraction. This proves the bound.

After selecting one vertex in a half with $i$ deletions, suppose its degree is $d$ and the other half has $j$ deletions. With at least $s$ draws in each half before selecting it, the chance of avoiding every neighbor conditional on its selection is at most
$$
 Q(i,j,d,s)=\max_t A(i+1,t,s-1) A(j,d-t,s)
$$
over $0\le t\le31-i$, $0\le d-t\le32-j$. This treats the distribution of the neighbors between halves adversarially.

## 2. A bound ignoring positions

Let $F_s(m,D)$ bound the probability of an independent sample for **any** graph on subsets of the two halves with at least $m$ edges, maximum degree at most $D$ and at least $s$ draws in each half. Set it to one if $m=0$ or $s=0$, and zero on impossible positive-edge states. Drop arbitrary edges down to $m$ for this calculation only. For each possible maximum degree
$\lceil2m/64\rceil\le d\le\min(D,m,63)$ consider a vertex of degree $d$.

* Missing the vertex leaves $m-d$ edges and degree cap $d$. Use $L=F_s(m-d,d)$.
* Selecting it requires avoiding its neighbors. Removing its closed neighborhood leaves at least $m-d^2$ edges, since every removed edge touches one of the $d$ neighbors. Use $J=Q(0,0,d,s)F_{s-1}((m-d^2)_+,d)$.

The selection probability is at least $p_s=\pi(W_0,W\setminus W_0,s)$, using the lightest possible row against every other weight. Hence use the maximum over $d$ of
$$
                  \max\{J,\ (1-p_s)L+p_sJ\}.
$$
The two terms are the endpoints of the affine bound in inclusion probability. Each child is a conditional product law. A child of probability zero need not be realized. This recursion computes a valid graph bound by induction.

## 3. What most of the inversions force about missed rows

Mark $h=i+j\le16$ arbitrary removed vertices, with $i\le j$ in the two halves after reflection if needed. Suppose exactly $m$ inversions remain on $n=64-h$ unmarked vertices. For one marked vertex let $M$ be the larger number of unmarked positions before or after it in the tentative order. If it inverts $x$ pairs with the earlier unmarked positions and $y$ with the later ones, then $xy\le m$ by transitivity. Since $x,y\le M$, $xy\ge M(x+y-M)$. Thus $x+y\le M+\lfloor m/\lceil n/2\rceil\rfloor$.

Charge each marked row to its larger side, choosing ties in a consistent order. Those charged to later unmarked positions form the first $p$ marks, the other $q=h-p$ the last marks. Relative to $w$, choosing the nearer original end instead of the farther loses $2w-63$. Call such a mark reversed. Counting the marks themselves on each chosen side subtracts $\binom p2+\binom q2+2pq$. Adding at most $\binom h2$ inversions between marks therefore implies
$$
 \sum_{\rm marked}w \ \ge\
 T+pq+\sum_{\rm reversed}(2w-63),\qquad
 T=505-m-h\lfloor m/\lceil n/2\rceil\rfloor .                     \tag{1}
$$

If $v$ marks from the larger group of size $j$ reverse, $p=i+v$ and $pq=ij+v(j-i)-v^2$. The last sum is at least $v^2$ since the smallest penalties are $1,3,\ldots,2v-1$. Thus using just the no-reversal condition $\sum w\ge T+ij$ is valid. In the other case $u$ marks of the smaller group reverse. They are its $u$ innermost marks, with $p=i-u$. Moving them to the $u$ innermost positions of the half increases the chance of missing them and makes (1) easier to satisfy. Their contributions to the right decrease twice as fast as their contributions to the left. Consequently for an upper bound take these $u$ specific positions marked and require a total distance on the **other** marks of at least
$$
              T+ij-u(j-i)-32u-\binom u2.                           \tag{2}
$$
Include $u=0$. Both reversals cannot occur at once because the charged groups are ordered.

### Maximizing the probability of missing a group

In one half with $u$ forced innermost marks, fix the number $k$ and sum $w$ of the other marked distances. The largest possible avoidance probability uses consecutive distances, with at most one skipped distance for the remainder. More precisely, write $w-\binom k2=ka+r$ with $0\le r<k$. Use $a+l+\mathbf1_{\{l\ge k-r\}}$, $0\le l<k$. For $k=0$ use the empty list.

Indeed if the sorted distances minus their zero-based ranks have range at least two, increase the last of the lowest values by one and decrease the first of the highest by one. This preserves distinctness and bounds, and reduces their sum of squares. The unmarked list exchanges two inner positions for two outer ones with the same sum of distances. Their geometric weights have unchanged product and increased sum, so the elementary symmetric sum of degree seven of the unmarked list cannot decrease. Iteration proves the formula. Avoidance is nonincreasing in $w$, since increasing it by one in this construction moves a mark out by one.

Compute $M(i,j,m)$ by maximizing over $0\le u\le i$ and the possible distance sum on the $i-u$ free marks of that half. Take the smallest possible sum on the other half satisfying (2). Multiply the two avoidance probabilities just derived. If no choice exists the marked state is impossible. This uses head positions only in the proof. The diagnostic never needs to know which rows are marked.

## 4. Combining the bounds

Follow a path of removing vertices of maximum degree in the actual inversion graph. A state $(i,j,m,D)$ stores just the marked counts, remaining inversion count and an upper bound on the current maximum degree. Bound the **unconditional** probability of passing while avoiding all these particular marks, denoted by $R(i,j,m,D)$. The remaining graph is still the inversion graph on the unmarked positions. At $m=0$ or $h=16$ use $M(i,j,m)F_7(m,D)$.

Otherwise maximize over possible maximum degrees $\lceil2m/n\rceil\le d\le\min(n-1,m,D)$ and either choice of the half of the next deleted vertex. Write $x,y$ for the corresponding ordering of $i,j$ and $M=M(i,j,m)$. Its inclusion probability given that all marks were missed is at most
$$
              P_x=\pi(W_{31},W_{\mathrm{smallest}\ 31-x},7).
$$
For this branch take the smaller of
$$
 \begin{aligned}
 &M F_7(m,d),\\
 &R(\min(x+1,y),\max(x+1,y),m-d,d)+M P_x Q(x,y,d,7).
 \end{aligned}                                                       \tag{3}
$$
The first bound conditions on avoiding all marks. In the second, either the new vertex is missed too, or the sample must avoid every one of its remaining neighbors. An impossible marked child rules out the branch because the deletion is a property of the fixed graph independent of the sample. Recursing only along the missed branch preserves the original 505-edge premise in (1). Trimming inside $F$ never changes a marked state.

## 5. Reproducible comparison

The [integer replay](check.py) computes (3) with prefix maxima in $D$. It visits 23,661 marked count states before degree limits. The marked probability bound, the graph bound and all products are rounded up to multiples of $10^{-10}$, with $p_s$ rounded down. Lowering $p_s$ only enlarges the interval maximized over in §2. Symmetric sums and comparisons use arbitrary-precision integers. The value is
$$
            R(0,0,505,63)\le 496927925/10^{10}<1/20 .
$$
This is a finite arithmetic certificate. It neither samples graphs nor assumes exchangeability of gradients. The offline verification cost is separate from forming a sample and checking one panel. A preselection guarantee does not control the conditional error among releases or the price of computing an actual training update.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/probes/known-order
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
