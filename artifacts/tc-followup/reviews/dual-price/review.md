# Independent check of the dual projection charge

**Supported for one threshold.** This internal Codex AI audit checks [the proposed $K$ estimate](../complement/review.md#a-smaller-charge-from-nuclear-norm-duality) at SHA-256 `2a05c2a046a8c2757a7bf3b6b2b9d4355edd2494e8c8104f072acb9119d9368f` with manifest `fa2138e37d1ef4c594f3b3a8e0ca3628a327d8957fbf22e8480c95cf2ba28902`. The [inputs](inputs.sha256) pin the supporting notes and comparisons. Both the [original](../../axes/complement/README.md) and [review](../complement/review.md) replays matched. A separate [new argument](matching.md) bypasses the proposed integral under specific amplitude assumptions and awaits its own review.

## Projection bound

Use finite real orthogonal projections $P,Q$ in the same coordinate system. For $p_j=P_{jj}$ and $r(z)=\sqrt{z^2+(1-z)^2}$ write
$$
 H(P)=\frac12\sum_j(\sqrt{p_j}+\sqrt{1-p_j}-1),\qquad
 K(P)=\min_{0\le z_j\le1}\left(\frac{\|P-\operatorname{diag} z\|_*}{\sqrt2}
                   +\frac12\sum_j (r(z_j)-1)\right).
$$
Let $F(P,Q)$ sum $\cos\theta+\sin\theta-1$ on paired principal angles. On a principal plane the differences $P-Q$ and $P+Q-I$ have squares $s^2 I,c^2 I$ for $s=\sin\theta,c=\cos\theta$ and their anticommutator vanishes by the projection equations. On each joint eigenline exactly one difference has magnitude one. Thus
$$
 2F=\|P-Q\|_*+\|P+Q-I\|_*-n
$$
even at unequal ranks. Give kernel directions sign zero. The two signs $A,B$ are anticommuting involutions on the interior planes. For $U=(B+A)/2,V=(B-A)/2$, squaring $xU+yV$ gives $(x^2+y^2)I/2$ on each such plane. A joint eigenline contributes $(x\pm y)^2/4$, at most the same scalar. In particular $U_{jj}^2+V_{jj}^2\le1/2$ by testing all real $x,y$.

Expanding the trace against the signs gives
$$
 F=\operatorname{tr}U(P-I/2)+\operatorname{tr}V(Q-I/2)-n/2 .
$$
Subtract any diagonal matrices $Z,W$ allowed in the two minima. The two matrix terms left after subtraction cost at most $(\|P-Z\|_*+\|Q-W\|_*)/\sqrt2$ by duality. For the diagonal remainder put $x=z-1/2,y=w-1/2$. We need $\sqrt{2(x^2+y^2)}\le r(z)+r(w)-1$. Squaring leaves $2(1-r(z))(1-r(w))\ge0$, and the right side before squaring is positive. This proves $F\le K(P)+K(Q)$ after taking the separate minima. The boxes ensure both $r$'s are at most one. In particular $F(P,P)=0$ implies $K(P)\ge0$.

For $a=\sqrt{p_j}, b=\sqrt{1-p_j}$ set $z=a/(a+b)$. The squared column length of $P-Z$ is $p_j-2p_jz+z^2=2a^2b^2/(a+b)^2$. Bounding the nuclear norm by the sum of column lengths and using $r(z)=1/(a+b)$ gives $K(P)\le H(P)$, including $p_j=0,1$. For a line on two coordinates the opposing coordinate line costs zero and gives $F=H$ of the tilt. Thus the last comparison can be exact.

## Equivalent dual

Use symmetric matrices $X$ with $\|X\|_{\rm op}\le 1/\sqrt2$. They represent the scaled nuclear norm by the sign test on a symmetric argument. Compact convex minimax applies since the objective is convex continuous in the box variables and affine in $X$. Moving the minimum inside gives
$$
 K(P)=\max_X\left[\operatorname{tr}X(P-I/2)-\sum_j h(X_{jj})\right],\qquad
 h(x)=\max_{|t|\le1/2}\left(tx+\frac{1-\sqrt{1/2+2t^2}}2\right).
$$
The derivative is $x-t/\sqrt{1/2+2t^2}$. The maximizer is $t=x/(2\sqrt{1/2-x^2})$ for $|x|<1/2$, otherwise the endpoint with the sign of $x$. Thus $h=(1-\sqrt{1/2-x^2})/2$ in the interior and $h=|x|/2$ outside, with identical values at the break. This $h$ differs from the diagonal charge used for $H$ in the earlier note.

For example let $P$ project onto $(c,s)$ with $c,s\ge0$, $c^2+s^2=1$. The traceless symmetric test with first row $((c-s)/2,(c+s)/2)$ has norm $1/\sqrt2$ and gives exactly $c+s-1$. The [independent replay](check.py) checks primal and dual values at rational points including both endpoints.

## Examples and limitations

For the [five-scale example](../../axes/complement/README.md#a-failed-integral-in-rank-five), the Gram of the repeated block is $xx^\top$ and $\|x\|^2<1$, so the stated completion gives an isometry. The right rotation indeed concentrates each repeated row of the scaled matrix because $s_i x_i=1/2$ for every $i$. I bounded all the repeated diagonal contributions using integer square roots on the five threshold intervals. They alone give $\int H>11{,}893{,}652$. The entrywise norm is below $11{,}508{,}662$ using the Frobenius estimate on the last block. The repeated rows alone cost $10^7\sqrt5/2$ in entrywise norm. Taking $Z=0$ gives $\int K\le\sum_i s_i/\sqrt2=69905/\sqrt2$, below the entrywise excess. No large array is needed.

For the triangular example the singular gap is two and both leading lines fold to $\pi/8$. Both one-dimensional charges equal $H$, and the two integrals together exceed the entrywise excess by more than $0.054$. This excludes charging both flags of the same product this way.

For the column with 36 equal tail entries let $g$ be their normalized constant direction. Before appending the unit column, pinching $P-Z$ onto $\langle e_1,g\rangle$ and its orthogonal complement is an average with an orthogonal conjugate. The two-dimensional block has trace $1-z-w$ and determinant $zw-(z+w)/2\le0$, with $z=Z_{11}$ and $w$ the mean tail diagonal. Its nuclear norm is $\sqrt{1+(z-w)^2}$. The other block costs at least $35w$ by its trace. Relative to setting all tail diagonals to zero, the scaled norm increases by at least $34w/\sqrt2$, and the correction decreases by at most $18w$. Thus a zero tail suffices. Twice the remaining objective plus one is the sum of lengths of $(1+z,1-z)$ and $(1-z,z)$, whose sum is $(2,1)$. The two vectors align at $z=1/3$, giving $K=(\sqrt5-1)/2$.

After appending, the Gram on that two-space is $\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$. The singular gap is one, the lower value $(\sqrt5-1)/2$ and the top first mass $(5+\sqrt5)/10$. Using $Z=e_1e_1^\top/2$ on the line, the unscaled squared nuclear norm is $5/4-1/\sqrt5$. On the full two-space $Z=e_1e_1^\top$ leaves just $gg^\top$. This verifies the increase below $0.872$ for nuclear plus integrated $K$. The corresponding increase exceeds $1.101$ for $H$. These bounds only check this append.

## Relation to the shared-weight question

For a product $M$ use $P_t$ projecting onto its left singular lines with singular values strictly above $t$. Both $K(P_t)$ and the maximizing dual can be taken constant between consecutive singular values. Zero projection costs zero. If $\int K(P_t)\,dt\le e(M)=\|M\|_{1,e}-\|M\|_*$ holds for each priced product at all orientations, then integrating the verified one-threshold bound gives [weighted support (P)](../../plans/weighted-planes.md). In the specified paired frames each angle contributes precisely on an interval of length $\min(a_i,b_i)$, including when a singular value is tied. The integer-output converse and the common partial-identity lift in the [shared ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) then give the conditionally randomized polygon. The dual identity alone supplies no bound on that integral. A positive support result still leaves hard deterministic interiors and the [wider OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay

I used Python 3.11.15 and its standard library. The [new transcript](check.txt) includes 64 rectangular rational tests of the [separate matching proposal](matching.md), all coordinate subsets in each test and the four-plane example. Each two-by-two positive compression $K$ has $\operatorname{tr}\sqrt K=\sqrt{\operatorname{tr}K+2\sqrt{\det K}}$, allowing rational enclosures without eigenvector choices. The exact proofs establish the general estimates. Run from the repository root. The transcript comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/complement artifacts/tc-followup/reviews/complement artifacts/tc-followup/reviews/dual-price
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
