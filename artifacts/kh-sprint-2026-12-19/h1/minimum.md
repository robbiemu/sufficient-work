# At the minimum distance the sharp Walsh rank bound is eight

Let $W[x,y]=(-1)^{x\cdot y}$ on $G=\mathbb F_2^k$, $d=2^k$, and $B$ be a different sign Hadamard. Write $D=(W-B)/2$, $E=\operatorname{supp}D$. The known [minimum trade size](https://doras.dcu.ie/29115/1/OCathainWanlessSwitching.pdf) is $d$ in the real case. We describe all equality patterns at this center. This gives a direct sharp version of the [bounded-rank result](trade_rank.md) for $K=1$, with no spectral structure theorem.

## Shape

Suppose $|E|=d$. There are linear subspaces $U,V$ with $U\perp V$, anchor labels $x_0,y_0$ and
$$
 r=k-\dim U-\dim V\in\{0,1,2,3\}
$$
such that $E$ is a disjoint union of $2^r$ rectangles. The row sets are the $U$-cosets in $x_0+V^\perp$ and the column sets are the $V$-cosets in $y_0+U^\perp$. In dual bases of $V^\perp/U$ and $U^\perp/V$, pair the row and column cosets by a permutation $p$ of $\mathbb F_2^r$, with $p(0)=0$ after anchoring. It must obey
$$
 (a+b)\cdot(p(a)+p(b))=1\quad(a\ne b).                                    \tag{1}
$$
Conversely every such pattern works. The real rank of $D$ and the binary rank of the change indicator both equal $2^r$. This gives maximum $\min(d,8)$ at every order.

## Equality forces rectangles

The [orthogonality identity](local.md) gives $dD=-B D^\top W$. At any $(x,y)\in E$ this expresses $d W[x,y]$ as a sum of $|E|$ signs, giving the lower bound. For $|E|=d$ all summands must align. For every $(x,y),(u,v)\in E$,
$$
 -B[x,v]W[u,v]W[u,y]=W[x,y].
$$
Equivalently $(x+u)\cdot(y+v)$ is zero if $(x,v)\in E$ and one otherwise. By symmetry $(x,v)\in E$ exactly when $(u,y)\in E$. Two rows sharing an affected column therefore have identical changed-column sets, by applying the equivalence to that column and any other changed column of one row. Hence $E$ splits into disjoint rectangles $X_i\times Y_i$ with both projections disjoint. The dot product is zero within a component and one between components.

Let $U$ be the span of differences within the $X_i$, and $V$ the span of differences within the $Y_i$. Keeping the pair of components fixed, varying only $x$ shows that $U$ annihilates every difference of affected columns, even between components. Similarly $V$ annihilates every difference of affected rows. In particular $U\perp V$. Anchor at any changed cell. Each $X_i$ lies in one $U$-coset in $x_0+V^\perp$, each $Y_i$ in one $V$-coset in $y_0+U^\perp$. Different components have different cosets on both axes, since otherwise the between-component dot product would vanish. The induced pairing of the two quotient spaces is nondegenerate. There are at most $2^r$ rectangles, each of area at most $|U||V|=d/2^r$. Equality in the total size requires all the cosets and full rectangles, with (1).

## Why the quotient is small

For $r\ge1$ put $z_a=(a,p(a))$ for nonzero $a$. The quadratic form $q(x,y)=x\cdot y$ takes value one on each $z_a$ and on the sum of every two different ones by (1). Its polar form therefore has Gram matrix with zero diagonal and all other entries one on these $2^r-1$ vectors. Over the binary field this matrix has rank $2^r-2$, since its kernel is precisely the constants. Hence $2^r-2\le2r$, ruling out $r\ge4$. On each component the Walsh signs factor into a row and a column sign since $U\perp V$. This proves both rank assertions by disjointness.

## Sufficiency and an example

Switch the indicated rectangles. For two rows in the same component, or both outside, the product is unchanged. For one affected row and one outside $x_0+V^\perp$, their product sums to zero on the switched $V$-coset because the row difference is outside $V^\perp$. For rows in different components the product is constant on each of the two relevant cosets and the constants are opposite by (1). Thus the rows remain orthogonal.

At $r=0,1,2,3$ examples in integer bit order are respectively
$$
 (0),\qquad (0,1),\qquad (0,1,3,2),\qquad (0,1,3,6,7,4,5,2).
$$
For $k\ge r$ use $U=0$ and $V$ spanned by the last $k-r$ bits, so the first $2^r$ rows each change in exactly $d/2^r$ positions. One can also split those extra coordinates between $U,V$ to make both sides large. Independent checks in [trade_check.py](trade_check.py) enumerate the small permutations, including eight anchored solutions at $r=3$, and test lifts and the small-order converse.

For [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), even $r=0$ includes every individual [paired flat switch](probes.md). The location of an undisclosed pattern can still be costly to find. The eight bound uses both minimum distance and the Walsh center.
