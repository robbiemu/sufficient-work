# Exactly when an isometric embedding can always be compressed

A question from the [shared-axis result](../../tc-overnight/shared/theory/nuclear-axes.md) asks if three-dimensional joint output spaces, like planes, can always be put on their own coordinate axes without making any column more expensive. Here is a constructive answer and a dimension cutoff. The proof uses no distributional assumptions and no restriction on the number of columns.

**Theorem.** For every isometric linear embedding $J:\mathbb R^r\to\mathbb R^m$, $m\ge r$, one can find a single orthogonal $Q\in O(r)$ satisfying
$$
 \|Qx\|_1\le\|Jx\|_1\qquad(x\in\mathbb R^r)
 \tag{1}
$$
if and only if $r\le3$ (quantifying over all $m$ and $J$). Already the ten edges of a regular simplex in a four-dimensional hyperplane of $\mathbb R^5$ obstruct (1).

Equivalently, every orthogonal projection of a centered unit cube onto an $r$-space contains a congruent unit $r$-cube for $r\le3$, and that universal assertion fails from four dimensions on. Indeed the support function of $J^\top[-1,1]^m$ is $\|Jx\|_1$. Inclusion of closed convex bodies is equivalent to the corresponding support inequalities. For a centrally symmetric convex body, containment of a translate of a centered cube implies containment of the centered cube with that orientation, by averaging with the reflected translate.

## Eliminate one coordinate by a reflection

As long as more than $r$ rows remain, pick $r+1$ of them. In those coordinates take a unit vector $u$ perpendicular to the image, supported on the chosen rows. It exists by linear dependence. Pick $j$ maximizing $|u_j|$ and change sign so $u_j=a\ge1/\sqrt{r+1}$. The Householder reflection with normal $u+e_j$ takes every image point $z$ to
$$
 z'=z-\frac{z_j}{1+a}(u+e_j).
$$
Thus $z'_j=0$. On the remaining coordinates the increase in the 1-norm is at most
$$
 |z_j|\frac{\sum_{i\ne j}|u_i|}{1+a}
 \le |z_j|\sqrt{\frac{r(1-a)}{1+a}}\le |z_j|.
$$
The last inequality uses $a\ge1/2$ and $r\le3$. Deleting the zero row preserves all inner products and cannot increase the norm. Iterate. The resulting square isometry is the desired $Q$.

This replaces the plane argument by at most $m-r$ small reflections. With the embedding as an $m$-by-$r$ array and a fixed bound on $r$, finding each dependence and updating its at most four rows costs constant many real arithmetic operations and square roots. Choices on zero pivots must preserve rank. No numerical backward stability is asserted.

## A four-dimensional obstruction

Use the hyperplane $E=\mathbf 1^\perp$ in $\mathbb R^5$. A successful compression would give a $5\times4$ matrix $U$ with orthonormal columns spanning $E$ such that
$$
 \|U^\top(e_i-e_j)\|_1\le 2\qquad(1\le i<j\le5).
 \tag{2}
$$
For each of the 16 sign vectors $s\in\{-1,1\}^4$, $y=Us$ has sum zero and squared length four. By (2) its range is at most two. We will use two elementary fourth-moment bounds.

**Column bound.** A unit vector $w\in E$ satisfies $\sum_i w_i^4\le13/20$. At an extremum every component is a root of $4t^3-\lambda t-\mu=0$, by the two independent constraint gradients. For three distinct roots their sum is zero. Multiplicities $3,1,1$ force the repeated root to be zero, giving fourth sum $1/2$. Multiplicities $2,2,1$ force the singleton to vanish, giving $1/4$. With two roots of multiplicities $a,b$ and $a+b=5$, their squared values are $b/(5a),a/(5b)$, giving the maximum $13/20$ at $1,4$. A single root is impossible.

**Sign-image bound.** If five reals sum to zero, have squared sum four and have range at most two, then
$$
 \sum_i y_i^4 < 22/5. \tag{3}
$$
Here are details, including intervals of range strictly less than two. First $|y_i|\le4/\sqrt5$. At a maximizer with range strictly less than two the stationary point argument for the column bound applies after scaling by two. The two-root case of multiplicities $1,4$ has range $\sqrt5>2$. For $2,3$ the fourth sum is $56/15$. The three-root case $3,1,1$ has range $2\sqrt2$, and $2,2,1$ has range two. This covers all interior extrema.

For range two, reverse the signs if necessary to write the endpoints $1+c,c-1$, $c\ge0$. Write $z_i=y_i-c$. These five numbers are in $[-1,1]$, with sum $-5c$ and squared sum $4+5c^2$, so $c\le1/\sqrt5$. In fact $c\le2/7$. If $c>1/5$, the largest possible squared sum at fixed sum on that box occurs with four endpoint entries (move any two interior entries apart at fixed sum). They must be three minus ones and a plus one, with remaining entry $2-5c$. Hence $5c^2\le(2-5c)^2$, giving $c\le(5-\sqrt5)/10<2/7$ on this interval.

The three entries other than the chosen endpoints have sum $-2c$ and squared sum $2-2c^2$. Write $P$ for their product. The power sum identity for three numbers of sum $S$, squared sum $T$ and product $P$ gives fourth sum $T^2/2+S^2T-S^4/2+4SP$. Adding the endpoints yields
$$
 \sum_i y_i^4=4+16c^2-12c^4-8cP.
$$
For $c=0$ we are done. For $c>0$ at least three entries must be negative. With at most two negatives the sum of all positives is at most $2(1-c)$, so their squared sum is at most $(1+c)^2+(1-3c)^2$, using the largest entry and the remaining sum. Adding $2(1-c)^2$ gives $4-8c+12c^2<4$. Also the remaining triple has a positive entry because otherwise its squared sum would be at most $4c^2$. Thus that triple consists of $t>0$ and two negative numbers. Each negative magnitude is at most $1-c$. It follows that
$$
 2-2c^2-t^2\le(1-c)(t+2c),\qquad
 t^2+(1-c)t\ge2(1-c).
$$
In particular $t\ge h=8/9$, as the last inequality fails at $h$ throughout $[0,2/7]$. The two negatives have product $t^2+2ct+3c^2-1>0$. Thus $P\ge h(h^2+2ch+3c^2-1)$, even if the parenthesis is negative. Dropping $-12c^4$ gives the upper bound
$$
 \sum_i y_i^4-4\le (1088/729)c+(272/81)c^2-(64/3)c^3.
$$
On setting $u=7c/2\in[0,1]$ the cubic's coefficients in the basis $\binom3j u^j(1-u)^{3-j}$ are $0,2176/15309,40256/107163,50752/250047$. Each is below $2/5$, proving (3).

**Contradiction.** Since $UU^\top=I-\mathbf1\mathbf1^\top/5$, each row of $U$ has squared length $4/5$. Average over independent fair signs. Expanding and canceling odd terms yields
$$
 \mathbb E\sum_i(Us)_i^4
 =3\cdot5(4/5)^2-2\sum_{i,j}U_{ij}^4
 \ge 48/5-8(13/20)=22/5 .
$$
This contradicts (3). In every larger dimension append $r-4$ orthogonal unit coordinate vectors to this example. Each must map to a signed coordinate vector because its 1-norm cannot increase and its Euclidean norm is one. Removing those coordinates recovers the obstruction.

## Consequences for shared ternary products

Under the exact hypotheses of the [earlier model](../../tc-overnight/shared/theory/nuclear-axes.md#model), the deterministic budget problem with joint output dimension $r\le3$ reduces without loss to a common orthogonal left basis on that space and separate right bases. Compress after choosing the right bases. Every column cost weakly decreases at once. Extend the chosen common basis inside the image of the shared factor first. The partial-identity construction realizes all resulting entrywise floors simultaneously. One may also compress each private row space of dimension at most three on the right, by transposing. This gets rid of arbitrarily wide ambient dimensions, including when one private product has deficient rank. The plane formula remains valid. A separate argument is needed to optimize the resulting three-dimensional rotations.

For the obstruction take $A=I_5$ and the ten private single-column tasks $(e_i-e_j)/\sqrt2$. Unrotated partial identity gives distortion $\sqrt2-1$ per product. Any policy concentrating their joint span onto four axes violates that cap on at least one task by (2) and the integer-output lower bound. This is a failure with ten products. It does not by itself establish a failure for *two* products with free private rotations, or characterize the minimum common cap over uncompressed policies. A narrower question is how many products or columns are needed to force the obstruction under that freedom.
