# Can a public regularity test compare many pairs?

[Verification at one public target](verification.md) can check a claimed answer from an arbitrary order. Its public second stage uses that claim. Could we build a **comparison** by making the second stage private too, with enough parallel copies to pay for the enlargement? Consider even the weak requirement that a switch changing the sums in one copy must spoil the target. There is a polynomial loss for the following class of constructions.

Take $p$ pairs of independently arbitrary raw sign Hadamards $A_i,B_i$ of order $n\ge4$ admitting such a matrix. A public order-$D$ raw sign Hadamard for every input tuple has entries given by the matrix formula
$$
 M=C+\sum_{i,x} A_{ix} C_{ix}+\sum_{j,y} B_{jy} E_{jy}
             +\sum_{i,x,j,y} A_{ix} B_{jy} F_{ix,jy}.                 \tag{1}
$$
Here $x,y$ are single addresses in an order-$n$ table. This permits arbitrary cross interactions, including any Boolean cell computed by one query to each side, even choosing the second address from the first reply. The coefficients are fixed real matrices. Suppose $M\mathbf1$ has one fixed value $u$ on the diagonal $A_i=B_i$ for every $i$. Positive regularity is one example.

**Bound.** With at most $O(D(1+\log D)/n^{3/2})$ exceptions among the $p$ indices, each index has two tables connected by a single minimum-area rank-one switch changing the sums, such that using either table in either slot of that pair leaves the target unchanged. The other pairs can independently take arbitrary diagonal values. Consequently detection on every pair requires
$$
                 D(1+\log D)=\Omega(p n^{3/2}).
$$
For one pair $D=\Omega(n^{3/2})$ without a logarithm. This compares width to **total private width**. It rules out a near-linear overhead of this type for polynomially many pairs. It imposes no bound on an adaptive solver of the original row-sum problem.

The [earlier two-source obstruction](../hs-actions/mixed.md) allows a varying diagonal answer and several prescribed products. Here a fixed target permits a simpler switch. The main issue is sharing the dimensional obstruction across all the pairs, even when comparing each pair separately gives a vacuous bound.

## A rank test on one random signed table

For a rectangular real linear pencil $T(w)=\sum_{ij}w_{ij}T_{ij}$ let $r$ be its maximum rank over **real** $n$ by $n$ arrays $w$. If $B$ is any fixed Hadamard with uniformly permuted columns and independent fair row and column signs, then
$$
                    \mathbb E\operatorname{rank}T(B)\ge c r           \tag{2}
$$
for an absolute $c>0$. Columns here are permuted collectively. We do not need independence of the $n^2$ entries.

Take an $r$ by $r$ minor nonsingular at one choice of $w$, with $r>0$. After common invertible left and right multiplications its coefficients $L_{ij}$ may be assumed to satisfy
$$
 P=\sum L_{ij}L_{ij}^\top,\quad Q=\sum L_{ij}^\top L_{ij},\quad
 \operatorname{tr}P=\operatorname{tr}Q=r,\quad P,Q\preceq 2I.
$$
Indeed minimize the sum of squared Frobenius norms of the transformed coefficients over determinant-one multiplications. The infimum is positive, since a fixed linear combination has unchanged nonzero determinant and hence its Frobenius norm is bounded below. Along a minimizing sequence $P,Q$ are positive definite. Optimizing on the left alone could replace $\operatorname{tr}P$ by $r(\det P)^{1/r}$, by applying a scalar multiple of $P^{-1/2}$. Their ratio must tend to one. Similarly on the right. After scaling the total to $r$, compactness of the eigenvalue lists and equality in arithmetic-geometric means give both bounds at a sufficiently late finite step.

Write $Z=\sum B_{ij}L_{ij}$. The signs give $\mathbb E\|Z\|_F^2=r$. In $\mathbb E\operatorname{tr}((Z^\top Z)^2)$ (trace of the matrix square), every row and column index must occur evenly. Equal-pair terms cost at most $6r$ in absolute sum. Indeed the two adjacent pairings sum to $\operatorname{tr}P^2,\operatorname{tr}Q^2$, both at most $2r$, and the alternating pairing uses $|\operatorname{tr}((L_a^\top L_b)^2)|\le\|L_a^\top L_b\|_F^2$. Repeated all-equal terms can be overcounted.

The other four labels are the corners of a rectangle. The expectation of their sign product is $-1/(n-1)$, since the entrywise product of two distinct fixed rows is balanced and the two columns are sampled without replacement. For each ordering of the corners, split the cyclic trace into two adjacent pairs each sharing a row or each sharing a column. This is possible since only one of the three pairings uses opposite corners. Bound its absolute value by half the sum of the squared Frobenius norms of the two paired products. Summed over rectangles each such square costs at most $2nr$. For example
$$
 \sum_{i,j,k,l}\|L_{ij}^\top L_{il}\|_F^2
 \le n\operatorname{tr}P^2 ,
$$
where $k$ accounts for the other row and the upper bound allows all pairs of coefficients. The other transpose convention uses $Q$. Even allowing 24 orderings gives an $O(r)$ contribution after multiplying by $1/(n-1)$. Thus
$$
 r\le\sqrt{\mathbb E\operatorname{rank} Z\ \mathbb E\operatorname{tr}((Z^\top Z)^2)}
$$
by Cauchy-Schwarz on the singular values and then on outcomes, proving (2).

## Sharing the ranks across pairs

For each $i$ isolate the internal bilinear map
$$
 F_i(a,b)=\sum_{x,y} a_x b_y F_{ix,iy}.
$$
Let $r_i$ be the maximum over real $b$ of the dimension of $\sum_a\operatorname{im}F_i(a,b)$ with $a$ also unrestricted real. Equivalently this is the maximum rank of the horizontal concatenation of the matrices $F_i(e_x,b)$ over $x$. Let $s_i$ exchange $a,b$, and $r'_i,s'_i$ use the transposed matrices. Put $R_i=r_i+s_i+r'_i+s'_i$. Then
$$
                \sum_i R_i=O(D(1+\log D)).                               \tag{3}
$$
For $p=1$ use $R_1\le4D$.

Fix the **actual** tables on the $B$ side. Write
$$
 M=H_0+\sum_i H_i,\quad H_i=\sum_x A_{ix} L_{ix}(B),\quad
 L_{ix}(B)=C_{ix}+\sum_{j,y}B_{jy}F_{ix,jy}.
$$
Flipping the global signs of the $A_i$ independently shows that
$H_iH_j^\top+H_jH_i^\top=H_i^\top H_j+H_j^\top H_i=0$ for distinct positive indices. Also $\sum_{i\ge0} H_i H_i^\top=D I$. Thus $H_iH_i^\top$ is independent of $A_i$ by varying just that input. Averaging its row and column signs gives $\sum_x L_{ix}(B)L_{ix}(B)^\top$. In particular the horizontal concatenation of these coefficients has rank $\operatorname{rank} H_i$.

For fixed actual inputs the symmetric matrices
$$
                    X_i=\begin{pmatrix}0&H_i\\H_i^\top&0\end{pmatrix}
$$
for $i>0$ anticommute. Their squares commute with one another and with all the $X_i$. On a common eigenspace of the squares of dimension $h$, each nonzero restriction can be rescaled to a symmetric involution. There are at most $1+2\log_2 h$ such generators. Take the largest even number $l$ of them. All $2^l$ ordered subset products are orthogonal for the Frobenius inner product. For two different subsets the relevant trace reduces up to sign to a nonempty product, whose trace vanishes by conjugation by a generator in the product for even length or outside for odd length. Hence $2^l\le h^2$. Summing active ranks on these spaces and dividing by two yields
$$
                \sum_i \operatorname{rank} H_i\le D(1+2\log_2(2D)).
$$

Difference the concatenation for $i$ at $B$ and at $B$ with just $B_i$ negated and divide by two. This isolates the pencil for $r_i$ at $B_i$. Its rank is at most the sum of the two concatenation ranks. Average over independent choices as in (2), which are invariant under each flip. Apply (2) and the preceding sum bound. Repeating on the other side and the transpose proves (3).

## Counting the internal coefficients

Drop the index $i$ here, writing $r,s,r',s',F$. We need a bound even when the spaces maximizing the concatenation ranks move. We show
$$
       \dim\operatorname{span}\{F(a,b):a,b\}
           \le rr'+(s+s')(r+r').                                         \tag{4}
$$
For a real linear pencil with maximum rank attained at $H$, any matrix $K$ in that pencil maps $\ker H$ into $\operatorname{im}H$. In bases with $H$ a single identity block and zeros elsewhere, the first-order terms of the bordered minors of $H+tK$ give exactly this assertion.

Take $b_0$ simultaneously attaining $r,r'$ by avoiding the zero sets of nonzero minors. Put $U=\sum_a\operatorname{im}F(a,b_0)$ and $V=\sum_a\operatorname{im}F(a,b_0)^\top$. Applying the preceding fact to the horizontal concatenation in $b$ shows that for every $b$ there exists a common map $X_b:U\to U^\perp$ such that
$$
        \pi_{U^\perp} F(a,b)=X_b F(a,b_0)\qquad\text{for every }a.
$$
Indeed the projected concatenation kills the kernel of the one at $b_0$.

Build $U=U_l=\bigoplus_{j=1}^l L_j$ from $U_0=0$. At step $j$ maximize the rank $f_j$ of $F(a,b_0)$ modulo $U_{j-1}$ at $a_j$. Take $L_j$ a complement inside its image to the intersection with $U_{j-1}$ and put $U_j=U_{j-1}\oplus L_j$. Stop when $U_j=U$. Thus $\sum f_j=r$. Each space $\sum_b X_b L_j$ has dimension at most $s$, since $L_j\subseteq\operatorname{im} F(a_j,b_0)$.

Resolve $F(a,b_0)$ into its $L_j$ components using this direct sum. The first has rows in $V$. For $j\ge2$, all $j$-th components have rows in one space of dimension at most $f_{j-1}$. Indeed at the preceding maximizer $a_{j-1}$ modulo $U_{j-2}$ take the kernel of that quotient matrix. The maximal-rank fact applied to the pencil in $a$ sends this kernel into $U_{j-1}$ before quotienting, for every $a$. Hence the $j$-th component kills this fixed kernel. After applying $X_b$ the row restrictions remain. The dimension off $U$ is therefore at most $s(r'+\sum_{j=2}^l f_{j-1})\le s(r'+r)$. The transpose argument gives at most $s'(r+r')$ off $V$. The central block contributes at most $rr'$, proving (4). The zero pencil is immediate.

Let $m_i$ count pairs $(x,y)$ with $F_{ix,iy}\ne0$. At a fixed physical entry use independent row and column signs on every input. The monomials in (1) are distinct characters up to fixed signs, so the squared coefficients sum to one. A mixed coefficient is an integer multiple of $1/16$ by averaging over its four signs against its character, keeping the others fixed. No other monomial contains all four. Thus an entry can see at most 256 mixed labels. Choose coordinate projections separating the span in (4), one per dimension by selecting independent rows of a basis matrix. They see every nonzero coefficient. In particular
$$
                     m_i\le256 R_i^2.                                     \tag{5}
$$

## A small cover and an invisible switch

View these $m_i$ interactions as edges of a bipartite graph on the two sets of addresses. We claim a vertex cover of size at most
$$
                        8r_i+s_i+40m_i/n.                                 \tag{6}
$$
Fix all other sources and apply the [mixed coefficient calculation through its equation (4)](../hs-actions/mixed.md#few-source-addresses-cover-all-interactions) to the pair at $i$. That calculation only requires all sign and permutation tests on this pair, available with the others fixed. The internal coefficients are unchanged. For generic $z$ let $v_{xy}=F_{ix,iy}z$. After setting aside at most $40m_i/n$ vertices it gives
$$
 \langle v_{xy},v_{x'y'}\rangle+\langle v_{xy'},v_{x'y}\rangle=0
 \quad(x\ne x',\ y\ne y')
$$
on the remaining labels. In particular the rank part of that proof can use **two local ranks**. For signs $t_y$ on the remaining right labels (zero elsewhere), the Gram matrix of $\sum_y t_y v_{xy}$ over remaining $x$ has rank at most $r_i$ since the vectors are $F_i(e_x,t)z$. Only the diagonal varies with $t$. Its difference from the all-plus choice has rank at most $2r_i$. Each diagonal that can vary differs with probability at least $1/4$ by fixing all but the two signs in a nonzero quadratic term. Set aside these at most $8r_i$ left labels. Now $v_{xy}$ for fixed $x$ are mutually orthogonal over $y$. The identity above makes $\sum_x a_x v_{xy}$ mutually orthogonal over $y$ for all remaining $x$ weighted by any $a$. For generic weights this covers every remaining incident right label with a nonzero vector in a space of dimension at most $s_i$ at that $a$. Taking these right labels finishes (6).

If (6) is at most $n^2/4$, identify the two address sets and take the union of the cover positions. Two rows of smallest coverage together touch at most $n/2$ columns. Permute rows and columns of a Hadamard so that these rows agree on $n/2$ untouched columns, and sign those columns to make both entries positive there. Orthogonality ensures exactly half agree. Exchange and negate those rows to obtain a second table. This flips a positive $2$ by $n/2$ rectangle, changes both sums and preserves every covered position. Call the tables $S,T$.

For any values of the other pairs fixed on the diagonal, write $g(P,Q)$ for the output sum vector with pair $i$ equal to $(P,Q)$. Then
$$
       g(S,T)+g(T,S)=g(S,S)+g(T,T)=2u.
$$
The mixed difference vanishes since $(S_x-T_x)(S_y-T_y)$ vanishes on every internal edge. Both crossed vectors have norm $D=\|u\|_2$ by orthogonality, forcing both to be $u$. This is the only step requiring a common diagonal target. Equations (5) and (6) imply that every exceptional index costs $R_i=\Omega(n^{3/2})$. Summing with (3) gives the bound.

### Scale and a boundary

At $n=4$ the first two rows of standard Walsh agree on columns 0 and 2, with entries $+1$. Their exchanged negatives preserve columns 1 and 3, change row sums $(4,0)$ to $(0,-4)$ and keep the output on the target whenever the cover is inside the untouched columns. This can occur even with nonconstant $M$. For example take a fixed positive regular order-four table and interchange two of its rows if a single product of the two input signs at column 1 is negative. This is (1) and all sums are fixed.

At larger width take the [two-stage lift](verification.md#a-lift-to-a-single-public-target) for one pair, with $C_*=A$ private and every $C_j=B$. Now $D=n^2$ and the target is attained exactly when $A\mathbf1=B\mathbf1$. Each entry is one mixed product. This example explains the loss we seek to control. With one side already public the argument fails at the independent sign tests. Also, (1) does not include arbitrary polynomials in multiple reads of the same source, nor adaptive changes of the whole construction after initial probes.
