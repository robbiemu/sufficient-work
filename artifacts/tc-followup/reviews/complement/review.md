# Checking the symmetric projection charge

**Supported.** This internal Codex AI review covers the [submitted note](../../axes/complement/README.md) at SHA-256
`76fb9e8c26b9d7e490cd27d895c2bf93320ed2ca8879473b9e1bc22d79bbe99f`.
The [inputs](inputs.sha256) pin its manifest and the statements checked. The one-threshold inequality and the deletion argument hold. Rank five suffices to disprove [the proposed integral (C)](../../plans/complement-charge.md). Both other shortcuts fail on the given examples. I also checked a separate dual proposal below.

## One threshold and deletion

For finite real orthogonal projections $P,Q$, let $F$ sum $\cos\theta+\sin\theta-1$ on paired principal angles, and let $H(P)=\sum_j h(P_{jj})$ with $h(p)=(\sqrt p+\sqrt{1-p}-1)/2$. A nondegenerate principal plane contributes $2(\sin\theta+\cos\theta)$ to $\|P-Q\|_*+\|P+Q-I\|_*$. On each of the four joint eigenline types the contribution is one. Thus the sum is $n+2F$, including unequal ranks.

Decomposing a matrix into its individual columns bounds its nuclear norm by their total length. Here the columns are half the difference and half the sum of two unit vectors $a=(2P-I)e_j$ and $b=(2Q-I)e_j$. Their lengths sum to $\cos x+\sin x$ for $x=\frac12\arccos|a^\top b|$. Choose signs toward $e_j$ and use the spherical triangle inequality. This bounds $x$ by the sum of the two corresponding half-angles to $e_j$. The function $\cos x+\sin x-1$ on $[0,\pi/4]$ extended constantly is concave, nondecreasing and zero at zero, hence subadditive. The half-angle to $e_j$ contributes $2h(P_{jj})$ on the first side since $|a^\top e_j|=|2P_{jj}-1|$. Summing gives $F\le H(P)+H(Q)$.

For deletion, $F$ also equals the sum of $2h$ over the spectrum of $Q$ compressed to $\operatorname{im}P$. Unmatched zeros cost nothing. Each nonempty positive superlevel set of $2h$ is an interval. If it contains $k\ge1$ old eigenvalues, the $k-1$ intervening eigenvalues after a codimension-one compression still belong to this interval by interlacing. Integrating the counts costs at most $\sqrt2-1$ per deletion. Taking the stated infimum is valid, even independently on both sides.

## What the examples exclude

For the rank-five construction, $s_i=16^{5-i}$, $x_i=1/(2s_i)$ and $m=10^7$. The repeated rows supply Gram $xx^\top$ and the last five supply $I-xx^\top$, positive since $\sum_i x_i^2<1$. Each repeated row after scaling the singular directions is a constant row with entry $1/(2m)$ before the right rotation. That rotation concentrates it on one coordinate. The other block is a contraction times the diagonal scales times an orthogonal matrix, with entrywise norm at most five times its Frobenius norm. This gives $\|M\|_{1,e}<11{,}508{,}662$.

Setting $s_6=0$, the repeated rows alone contribute
$$
m^2\sum_{i=1}^5(s_i-s_{i+1})h\left(m^{-2}\sum_{k\le i}x_k^2\right)>11{,}893{,}652.
$$
The [independent calculation](check.py) bounds this expression by rational bisection. The note's coarser bound also works since the integral of the prefix mass is $\sum_i s_i x_i^2$. Scaling to operator norm one multiplies both sides by $1/s_1$. This example uses $m^2+5$ output rows. It gives no minimum failing rank or small ambient dimension. A common isometric embedding preserves all cross-Grams of the frames, so no violation of the paired price follows from increased individual charges.

For the triangular matrix the left and right Grams have off-diagonal entry two and diagonals $(1,5)$ and $(5,1)$. Both leading lines fold to $\pi/8$, and the singular gap is two. The two integrals together exceed the entrywise excess by more than $0.054$.

Write $J_L(M)=\|M\|_*+\int_0^\infty L(P_t)\,dt$ for the left singular projections $P_t$ above $t$. In the unit-column example let $g$ be the uniform unit tail on 36 rows. In the basis $(e_1,g)$ the new left Gram is $\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$, with top squared first coordinate $q=(5+\sqrt5)/10$. The singular gap is one. Expanding the two costs gives
$$
\begin{aligned}
J_H^{\rm old}&=4+3\sqrt{71}-35\sqrt2/2,\\
J_H^{\rm new}&=\sqrt5+h(q)+3(\sqrt{1-q}+\sqrt{35+q}-6)
             +3(\sqrt5-1)(\sqrt{35}-5)/2.
\end{aligned}
$$
Their difference exceeds $1.101$. This tests a proposed bound on the increment. The old column already has slack since its entrywise norm is seven.

## A smaller charge from nuclear norm duality

For $r(z)=\sqrt{z^2+(1-z)^2}$ define
$$
K(P)=\min_{Z=\operatorname{diag}(z_j),\ 0\le z_j\le1}
\left[\frac{\|P-Z\|_*}{\sqrt2}+\frac12\sum_j(r(z_j)-1)\right].
$$
Then $F(P,Q)\le K(P)+K(Q)$ and $K(P)\le H(P)$. For the second claim put $a=\sqrt{P_{jj}}$, $b=\sqrt{1-P_{jj}}$ and $z_j=a/(a+b)$. The column of $P-Z$ has length $\sqrt2 ab/(a+b)$ and $r(z_j)=1/(a+b)$. The column bound gives the result.

For the first claim set
$$
A=\operatorname{sgn}(P-Q),\quad B=\operatorname{sgn}(P+Q-I),
\quad U=(B+A)/2,\quad V=(B-A)/2
$$
with sign zero on the kernel. On a nondegenerate principal plane the two arguments anticommute and have squares $\sin^2\theta\,I$ and $\cos^2\theta\,I$. Thus $A,B$ are anticommuting involutions there, giving $(xU+yV)^2=(x^2+y^2)I/2$. On a joint eigenline exactly one sign vanishes and $U,V$ each equal $\pm1/2$. Consequently
$$
\|xU+yV\|_{\rm op}\le\sqrt{(x^2+y^2)/2}
$$
on the whole space, including all commuting directions.

For diagonal choices $Z,W$ put $x_j=z_j-1/2$, $y_j=w_j-1/2$. The trace identity becomes
$$
F=\operatorname{tr}U(P-Z)+\operatorname{tr}V(Q-W)
+\sum_j(x_jU_{jj}+y_jV_{jj}-1/2).
$$
The operator bound controls each trace by its nuclear norm term in $K$. Dropping the index for one summand, $r(z)+r(w)-1\ge0$ and
$$
(r(z)+r(w)-1)^2-2(x^2+y^2)=2(1-r(z))(1-r(w))\ge0.
$$
Hence the summand is at most $(r(z)+r(w)-2)/2$. Minimize independently. The box constraint is used in this last scalar step. In particular $0=F(P,P)\le 2K(P)$.

## Retesting the examples

Taking $Z=0$ gives $K(P)\le\operatorname{rank}(P)/\sqrt2$. In rank five above, $\int K\le69905/\sqrt2$ whereas the entrywise excess exceeds $10^7$. For a tilted line in two dimensions an opposing coordinate line has zero $K$ and gives $F=H$ of the tilt. Thus $K=H$ there, so the two-flag shortcut still fails.

For the old column, write $z=Z_{11}$ and let $w$ average the 36 tail entries. Pinching $P-Z$ to $(e_1,g)$ and its orthogonal complement cannot increase the nuclear norm, by averaging with a reflected copy. The first block has determinant $zw-(z+w)/2\le0$ and the other has trace $-35w$. Hence
$$
\|P-Z\|_*\ge\sqrt{1+(z-w)^2}+35w\ge\sqrt{1+z^2}+34w.
$$
The tail correction is at least $-18w$ since $r(t)\ge1-t$. Therefore a zero tail minimizes the expression at each $z$. Now
$$
2K(P)+1=\min_{0\le z\le1}
\left(\|(1+z,1-z)\|_2+\|(1-z,z)\|_2\right)=\sqrt5
$$
by the triangle inequality with equality at $z=1/3$. After the append use $Z=e_1e_1^\top/2$ for the leading line and $Z=e_1e_1^\top$ for rank two. This bounds the increase in $J_K$ by
$$
\sqrt5-\sqrt2+\sqrt{(5/4-1/\sqrt5)/2}
+\frac{1/\sqrt2-1}{2}+\frac{\sqrt5-1}{2\sqrt2}
-\sqrt2\,\frac{\sqrt5-1}{2}<0.872 .
$$

Does $J_K(M)\le\|M\|_{1,e}$ hold for every real rectangular matrix? A positive answer would give [weighted support (P)](../../plans/weighted-planes.md) since a reducing pair contributes to $F$ for a threshold interval of length $\min(a_i,b_i)$. Neither that integral nor the deletion variant is established here. The general support problem, the [deterministic frontier](../../../tc-overnight/shared/theory/weighted-planes.md) and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open in this review.

## Replay

I reproduced the submitted transcript and checked the independent examples with Python 3.11.15 and its standard library. The finite dual tests include all four joint eigenline types. The analytic argument supplies the general bound. From the repository root both comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/complement artifacts/tc-followup/reviews/complement
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
