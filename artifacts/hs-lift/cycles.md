# Short cycles of large row correlations

Use the [two-table call and notation](whole.md) and put $L=\lceil 3\ln(1/\gamma)/\gamma\rceil$. On the $d$ labels give the directed arc $j\to i$ weight $|U_{ij}|$, including loops. For a vertex $j$ let $\theta_j$ be the maximum, over simple directed cycles through $j$ of length at most $L$, of the least arc weight in the cycle. Define
$$
                        \Theta=d^{-1}\sum_j\theta_j^2 .
$$
There is a **complete common reply without errors** if $\Theta=o(\gamma^9)$. For example, delete any set of $o(\gamma^9d)$ vertices. If the arcs of weight greater than $\rho$ on the remainder have no cycles of length at most $L$, then $\Theta$ need not be small because cycles can pass through the deleted set. Nevertheless the conclusion still holds for $\rho^2=o(\gamma^9)$, as shown below.

## Closed paths of top degree

Keep $V=DU$, $T_k$ the degree-$k$ part of $V^k$, and $A_k(S)$ its coefficients at $|S|=k$. For a matrix $B$ write $\mathcal D(B)$ for the matrix obtained by clearing its off-diagonal entries. Write $\|B\|_*^2=\mathbb E\|B\|_F^2/d$ for the normalized mean square norm. For $1\le k\le L$ we claim
$$
                       \|\mathcal D(T_k)\|_* \le k\sqrt\Theta .
$$
For each set $S$ of size $k$ the diagonal entries of $A_k(S)$ are equal on $S$. In fact the entry at $j\in S$ sums the signed products of matrix entries of $U$ along all cycles starting at $j$ and visiting the vertices of $S$ once before returning to $j$. Cyclic rotation is a bijection preserving each product. Off $S$ the diagonal is zero.

For each $i\in S$ select one arc of maximum weight from $i$ into $S$. Following selected arcs gives a cycle. Take a vertex $j$ whose selected arc has minimum weight on this cycle. Then $\max_{i\in S}|U_{ij}|\le\theta_j$. By the column support of $A_k(S)U^\top$,
$$
 \|\mathcal D(A_k(S))\|_F^2
      =k|e_j^\top A_k(S)e_j|^2
      \le k^2 \theta_j^2\|e_j^\top A_k(S)\|^2 .
$$
Sum over $S$ and use $\sum_S A_k(S)A_k(S)^\top=I$ to obtain the claim.

For the variant with deleted set $J$, use the same argument with $\rho$ for $S$ disjoint from $J$. If $S$ meets $J$, choose any $j\in S\cap J$ and bound the left side by $k\|e_j^\top A_k(S)\|^2$. This gives the claim with $\Theta$ replaced by $\rho^2+|J|/d$ throughout.

## A first repeated sign

Let $\Pi_k$ denote projection to Walsh degree $k$ and set $A_0(\varnothing)=I$. The part of $UT_k$ in the rows that would reuse a sign at the next multiplication by $D$ is
$$
 B_k=\sum_{|S|=k}\chi_S P_S U A_k(S)
        =\Pi_k\left(\sum_{r=1}^k \mathcal D(T_r)\,U V^{k-r}\right).
$$
To check the identity, take row $i$ and a Fourier set $S$ of size $k$. In $UA_k(S)$ each term visits $k$ distinct vertices in some order, multiplying by a sign at each, then goes to $i$ using one last entry of $U$. We keep it precisely when $i\in S$. Split at the unique visit to $i$ among the signed vertices. If that visit and the later signed vertices form a set $T$ of size $r$, the closing part, including the last return, contributes $e_i^\top A_r(T)e_i$ after summing its possible orders. The preceding part, including the transition into $i$, contributes row $i$ of $U A_{k-r}(S\setminus T)$. Every pair of orders concatenates uniquely. On the right the degree-$k$ projection requires both highest degrees and disjoint sign sets, giving exactly these products. In particular one can keep the **full orthogonal power** $V^{k-r}$ before projecting.

Thus $\|B_k\|_*\le\sum_{r=1}^k r\sqrt\Theta$ by orthogonality and contraction under $\Pi_k$. Since $VT_k-T_{k+1}=DB_k$, for $1\le k\le L$ we get
$$
                     \|V^k-T_k\|_* \le \binom{k+1}{3}\sqrt\Theta .
$$
In the standard basis the diagonal of $T_k$ already has the claimed bound. In the $H$ basis the [flat-column argument](whole.md#repeated-signs-in-a-matrix-power) bounds its normalized root mean square by $\sqrt{k/d}$. Hence either diagonal of $V^k$ has normalized root mean square at most $2k^3\sqrt{\Theta+1/d}$ up to $L$, and at most one thereafter.

In the [covariance series](whole.md#a-covariance-with-bounded-peaks), use $\sum k^3t^k\le6/\gamma^4$ and $\sum_{k>L}t^k\le\gamma^2$. The mean square diagonal error from $I$ in each basis is $O((\Theta+1/d)/\gamma^8+\gamma^4)=o(\gamma)$. The same projection, Gaussian draw and physical flag rule now apply.

## Example

For a cyclic shift $U$ at order four, $V^3$ uses three different signs in every nonzero term. Each diagonal entry vanishes and $B_3=0$. At power four the diagonal of $T_4$ is the product of all four signs. The next multiplication must reuse a sign. At growing orders a single cycle of length $d$ has $\Theta=0$ eventually, although $\Gamma=1$ in the other bound. Disjoint transpositions give $\Theta=1$. The short-cycle argument alone gives no conclusion there.
