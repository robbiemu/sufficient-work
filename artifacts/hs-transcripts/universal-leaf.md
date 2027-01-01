# A solved leaf can contain every instance on a restriction

How difficult can it be to force low [hereditary discrepancy](factorization.md) after a common mask is already available? The [paired example](pairs.md) shows a large numerical gap with independent switches. We give an **exact embedding of the whole unrestricted problem** into a restriction at a solved leaf. The remaining uncertainty can include every order-$n$ sign Hadamard, with scalar access to its entries preserved exactly. All depth claims concern deterministic scalar entry trees with unrestricted computation between probes.

## The embedding

Fix an order $n$ admitting a sign Hadamard, a bank of $m\ge1$ nonzero or zero inputs $x_i$ of width $n$, and write $u_i$ for their unit directions or zero. Let
$$
 a=\ln(4mn),\qquad B\ \text{a power of two with } B\ge2,\qquad d=Bn .
$$
Use a public raw sign Hadamard $P$ of order $n$, such as Walsh at dyadic orders. In the raw order-$d$ table prescribe the $(B-1)n$ entire rows
$$
 M[(b,p),(c,j)]=W_B[b,c]P[p,j]\qquad(b\ne0).
$$
These are ordinary scalar answers. Leave the $n$ rows $b=0$ unread.

**All unrestricted completions** have
$$
 M[(0,p),(c,j)] = A[p,j]\quad\text{for an arbitrary order-}n
                         \text{ sign Hadamard } A.                       \tag{1}
$$
Indeed $P$ has full rank, so the unobserved orthogonal complement is the tensor product of the constant direction on the $B$ copies with the full $n$-space. The remaining sign rows are constant across copies at every $j$, and their orthogonality is exactly that of the corresponding rows of $A$. Every such $A$ works. Subsequent scalar queries cost at most one probe of $A$ and any probe on $A$ has one matching physical address.

Take $B$ to be the least power of two with $B\ge 2+2a$. Define a public unit direction on the copies by
$$
 w_0=\sqrt{(B-1)/B},\qquad w_c=-1/\sqrt{B(B-1)}\quad(c\ne0).
$$
The new bank is $w\otimes x_i$. Use a common mask $s$ meeting the [original threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on $P$ and repeat it on all copies. Such a mask exists by the usual exponential union bound and can be found in fast arithmetic for Walsh by the [project's Walsh algorithm](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md). Since $\sum_c w_c=0$, all remaining outputs vanish for every $A$. At $b\ne0$ the multiplier is $\sqrt{B/(B-1)}$, so the squared raw normalized peak is at most
$$
 2aB/(B-1)\le2(a+\ln B)=2\ln(4md).
$$
The full bank thus needs **no more observations**.

On the other hand consider any restriction to just copy zero and a set $J$ of its original positions. For every further transcript the discrepancy of this restriction, retaining the original normalization, is
$$
 w_0\min_{s\in\{\pm1\}^J}
 \max_{i,\ r\in R_{\mathcal A}\,\cup\, R_{\{P\}}}
              \left|\sum_{j\in J}u_{ij}s_j r_j\right|,                   \tag{2}
$$
where $\mathcal A$ consists of all order-$n$ alternatives left after the new probes. Indeed both the public rows and the private rows contain exactly these challenges on that copy. Thus a bound $h$ on hereditary discrepancy here gives a bound $h/w_0$ on the original hereditary discrepancy throughout $\mathcal A$. Taking just $J=[n]$ gives the same implication for the minimum at full support.

## Equivalence for the relaxed hereditary goal

Conversely suppose an additional probe strategy on $A$ reaches hereditary discrepancy $h$. The public table alone has hereditary discrepancy at most $\sqrt{2a}$, since each restriction preserves the upper bound one on normalized row norms. The union of the two test sets has hereditary discrepancy at most
$$
             O(\log^{5/2}(2n))(h+\sqrt{2a}).                             \tag{3}
$$
To see this use [Dadush, Nikolov, Talwar and Tomczak-Jaegermann, Corollary 23](https://homepages.cwi.nl/~dadush/papers/vectorbalancing.pdf#page=27), on the active coordinates as in [the factorization argument](factorization.md#gaussian-factorization). The Gaussian root mean square factorizations have row vectors in the coordinate map of norm at most one. Concatenate the two coordinate maps divided by $\sqrt2$. For each test extend its representing vector by zero on the other space and multiply by $\sqrt2$. The coordinate norms still meet the bound, and the root mean square of the supremum increases to at most $\sqrt2$ times the sum of the old bounds by the triangle inequality. In the identity factorization convention of the paper this corresponds to sending a coordinate vector to the direct sum of its two Euclidean images divided by $\sqrt2$ and evaluating the appropriate dual test there. To make the reverse inequality precise when the auxiliary dimension is larger, use the span of the new coordinate vectors. They are independent since the tests span the active space. Orthogonal projection of the Gaussian onto this span only decreases the expected squared supremum by Jensen. On this span all representing vectors have the form $S^\top p$ where $S$ is the inverse of the coordinate map. Thus the upper bound on hereditary discrepancy in the same corollary gives (3).

For an arbitrary restriction in the large problem, sign its intersection with each copy **separately** by this union guarantee. The absolute weights of all copies sum to $2w_0<2$, so the full restricted peak is at most twice (3). This proves equivalence of the two tasks of obtaining a polylogarithmic hereditary bound in additional near-linear probes, for $m\le n$. It does not assert that a low optimum forces such a bound on the same transcript.

## A polynomial improvement on one flat bank would force exact products

For dyadic $n$ take **just $B=2$**, $m=1$, $P=W_n$ and one all-ones input of width $d=2n$. Use the same signs as before on copy zero and their negatives on copy one to absorb the sign of $w_1$. A tensor mask of Walsh peak at most $\sqrt2$ in normalized units on $P$ gives full peak at most $2\le\sqrt{2\ln(4d)}$. On the whole first copy the unknown $A$ allows arbitrary column signs, so the hereditary discrepancy before refinement is at least $\sqrt d/2$.

For every fixed $0<\epsilon<1/2$, even reaching
$$
                             H\le d^{1/2-\epsilon}                        \tag{4}
$$
at these leaves requires $\Omega_\epsilon(d(\log d)^{3/2})$ **additional** worst-case scalar probes. Moreover an $\widetilde O(d)$ deterministic additional-probe upper bound for just (4) would imply $\widetilde O(t)$ deterministic probes for **all exact polynomially bounded integer products** at dyadic orders $t$.

Here is the calculation for both claims. Take $n=Lt$ and let $A$ itself have an outer Walsh of order $L$ with independent order-$t$ raw sign Hadamards $A_l$ in the column blocks, as in [the direct sum](../h-geometry/amplification.md#the-direct-sum). Fix any $S\subseteq[t]$ and restrict the first copy to $S$ repeated in every block. At a leaf meeting (4), there is a single signing on that restriction with all raw peaks at most $d^{1-\epsilon}$ on every compatible choice of the $A_l$. No need to compute that signing to prove the lower bound.

Use the independent remaining-depth adversaries for choosing signs on $S$ and returning the exact product, of optimal depth $q_t(S)$. Each still-unsolved block has a product range of width at least two on some one of its $t$ rows for the chosen signs. Independent ranges add at outer row zero. Summing widths over those $t$ rows shows at most $t d^{1-\epsilon}$ blocks remain unsolved.

Thus if $4t^2\le d^\epsilon$, the added depth is at least $(L/2)q_t(S)$. For the lower bound choose $t$ the largest width of the form $2T^4$ with dyadic $T$ below the cutoff $2T^4<d^{\epsilon/3}$ and use [the prescribed-half signed-product bound](../h-geometry/half.md#padding-the-support-and-returning-only-a-mask) with $S$ a half. Here $\log t=\Theta_\epsilon(\log d)$. For the implication start instead from any large dyadic $t$, choose the least dyadic $d$ with $4t^2\le d^\epsilon$ and use every $S$ in turn as a possible restriction. The hypothetical depth bound gives $q_t(S)=\widetilde O(t)$ uniformly over $S$. Apply [signed-digit recursion](../h-geometry/amplification.md#removing-the-selectors-signs). This is a decision-tree implication with computation free. The lemma also works with any fixed multiplicative constant in (4) by increasing the size ratio.

## Boundary and reading cost

At $n=4$ the all-positive input on eight coordinates with signs $(q,-q)$ for $q=(1,1,1,-1)$ gives raw sums of magnitude four on the public rows, zero on the unread ones. On just the first four coordinates an adversarial private row can align with **any** signing there. For large $n$ these costs diverge because the full normalized peak stays bounded while the peak on the first copy can be $\sqrt d/2$.

As a raw transcript the displayed leaf already cost $B(B-1)n^2$ probes. Under a promise that supplies the public rows by a known circuit, (1) instead describes the initial family and one pays for that circuit. These results compare **remaining** work. The hereditary lower bound is not a lower bound on flat mask selection. A strategy allowed to stop at a common mask need never solve a single one of these restrictions. This is why a theorem requiring an improved hereditary discrepancy at every successful leaf would ask too much.

## A necessary condition even for very loose signing from scratch

There is also a consequence **without** the initial transcript. Fix the single indicator of the first half of the columns. Even the relaxed bound
$$
 \max_p\left|\sum_{j\le d/2}M[p,j]s_j\right|\le d^{1-\epsilon}           \tag{5}
$$
with $0<\epsilon<1/2$ fixed forces $\Omega_\epsilon(d(\log d)^{3/2})$ worst-case adaptive mask probes at dyadic widths. A uniform near-linear probe upper bound for (5) implies near-linear exact bounded integer products. This is a direct refinement of [the earlier amplification](../h-geometry/amplification.md). No additional bank member or request for a signed output is needed.

Use $d=2Lt$ and replace each inner table of the outer $W_L$ construction by
$$
 \begin{pmatrix}A_l & P\\ A_l &-P\end{pmatrix}
$$
for a fixed order-$t$ Hadamard $P$. Take **any** prescribed $S\subseteq[t]$ in its private half and fill to exactly $t$ active positions in its public half. Permute the columns publicly so that the resulting support is the fixed first half. Every query still costs at most one private entry. On rows in the top half of each inner block the public contribution is fixed at the leaf. Thus the ranges and the condition $4t^2\le d^\epsilon$ are unchanged, giving the same two conclusions. For arbitrary admissible $t$ one can choose the least power of two $L$ satisfying that condition if (5) is available at all admissible widths. A public table for the extra half can be found by enumeration in the probe model.

A rescaling illustrates the size of this relaxation. On the unit half indicator, (5) permits peak $\sqrt 2\,d^{1/2-\epsilon}$, growing much faster than the HS threshold. A lower bound for products could therefore obstruct even a polynomial improvement over the trivial bound. A bound **against** (5) of order $d\log^{3/2}d$ still allows the overhead in HS.
