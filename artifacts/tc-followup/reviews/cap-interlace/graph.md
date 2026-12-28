# Partial overlap for graphs of scaled orthogonal maps

Provisional extension for [the support target](../../plans/weighted-planes.md), separate from the [review](review.md). Independent check pending. Use $D,F$ from that review and $r(X)=\sum_j\|X_{j,:}\|_2-\|X\|_*$.

## A bound with no overlap restriction

Suppose one image $T$ is an orthogonal sum on disjoint coordinate blocks. Allow coordinate singletons, unused axes and blocks of $2k$ coordinates with image frame
$$
 V=\binom{c I_k}{s R},\qquad R\in O(k),\qquad c,s\ge0,\qquad c^2+s^2=1 .
$$
The parameters can differ between blocks. For every other image $S$ of arbitrary rank,
$$
 D(S)+D(T)\ \ge\ F(S,T).
$$
This includes disjoint tilted coordinate pairs at $k=1$ and dense orthogonal $R$ at higher rank. The coordinate assumption is on the realized axes.

Take an orthonormal frame $U$ of $S$. Projecting $U^\top$ onto $T$ and its complement and summing the two nuclear norms gives $\dim S+F(S,T)$ by the principal cosines and sines. Use the triangle inequality to bound these norms separately by the sums over blocks. In one graph block write $A,B$ for the two column halves of $U^\top$ there, with the second multiplied on the right by $R$. Each is a contraction. It suffices to prove
$$
 \|cA+sB\|_*+\|-sA+cB\|_*
 \le\|A\|_*+\|B\|_*+k(c+s-1).                                    \tag{1}
$$
Indeed the two unrotated norms are bounded by the sum of the original row lengths of $U$, and $k(c+s-1)$ is the block contribution to $D(T)$. A singleton costs its row length.

Pad common rows by zeros to at least $k$. Choose dual isometries $E,F_0$ attaining the two norms on the left of (1), extending polar factors if needed. The dual coefficients against $A,B$ are $cE-sF_0,sE+cF_0$. Their right Grams are $I\mp2cs H$ with $H=(E^\top F_0+F_0^\top E)/2$. Clip their singular values at one. The clipped terms cost at most the two unrotated norms. The sum of residual nuclear norms against contractions is bounded by
$$
 \sum_{\lambda\in\operatorname{spec}H}\big(\sqrt{1+2cs|\lambda|}-1\big)
 \le k(c+s-1)
$$
since $\|H\|_{\rm op}\le1$. This proves (1). In particular for reducing planes with a common minimum amplitude $m$, row root mean square gives $r(M)+r(N)\ge m(D(S)+D(T))$, enough for (P).

## Unequal amplitudes on one graph block

Let $M,N$ be the task matrices with images $S,T$, reducing pairs of positive amplitudes $a_i,b_i$ and ordinary angle charges $w_i$. Assume $T$ is one block as above, allowing extra unused axes outside it. Put $d=c+s-1$. Then
$$
 r(M)+r(N)\ \ge\ \sum_i a_iw_i+d\sum_i(b_i-a_i).                     \tag{2}
$$
In particular (P) holds at these axes whenever $\sum b_i\ge\sum a_i$, or more generally when $\sum(a_i-b_i)_+ w_i\ge d\sum(a_i-b_i)$. This is a test at the given price and orientation.

Repeat the dual proof on $M^\top$. The rotated nuclear sum, including the unused axes in the complementary projection, equals $\sum_i a_i(1+w_i)$ since the projected singular directions are orthogonal within each part. Restrict the complementary dual to the $k$ columns of the graph complement. Complete each of $E,F_0$ to a square orthogonal matrix, then rotate and clip the completed pair. Their **left** Grams sum to $2I$. Hence their left singular subspaces above one are orthogonal to one another. Each residual has operator norm at most $d$ by the triangle inequality before clipping, so their horizontal concatenation also has operator norm at most $d$. Restricting back to the original columns preserves this bound. Unused axes retain their original dual columns and have zero residual. The clipped terms cost at most the sum of row lengths of $M$ by the two unrotated block norms and the unused columns. The residual costs at most $d\|M\|_*$. Finally $r(N)\ge d\sum b_i$ by splitting its rows into the two halves, whose nuclear norms are $c\sum b_i$ and $s\sum b_i$. This proves (2).

For example set $R=I_3-\frac23{\bf1}{\bf1}^\top$, $(c,s)=(4,3)/5$, and use the same graph coordinates for $U$ with high amplitudes $(1,12/13,0)$ and low amplitudes $(0,5/13,1)$ in place of the constant cosines and sines. The largest three diagonals select exactly two common coordinates. With $a=(3,4,5)/5$, $b=(4,3,5)/5$, (2) gives $264/325$ against a target of $10/13$. This checks a price with unequal plane minima. A converse over all axes would still require control of the other orientations.

## Two failed extensions

**Radial clipping.** For arbitrary $T$, a sufficient dual step would approximate $G=EV^\top+F_0 W^\top$ by a matrix with column lengths at most one at nuclear distance at most $D(T)$. Here $V,W$ frame $T,T^\perp$ and $E,F_0$ are isometries. Simply shortening each oversized column can fail. Let $p=(1,1,0)/\sqrt2$, $q=(1,-1,0)/\sqrt2$, $v=(\sqrt3 p-e_3)/2$, $w=(p+\sqrt3 e_3)/2$. Set $V=[v,q], W=w, E=I_2, F_0=e_1$. The first two columns of $G$ have length $\sqrt{1+\sqrt3/4}$ and together have singular values $(1+\sqrt3)/2,1$. The last column has length below one. Radial clipping thus costs
$$
 \frac{3+\sqrt3}{2}\left(1-\frac1{\sqrt{1+\sqrt3/4}}\right)
 >\frac38>D(T)=\frac{\sqrt{14}-3}{2}.
$$
Clipping just the first block's larger singular value costs $(\sqrt3-1)/2<D(T)$. Can a choice of column blocks always achieve the desired distance?

**Charging each principal direction separately.** For a unit $u\in S$ set $L(S,u)=\sum_{j:u_j\ne0}u_j^2/\sqrt{(P_S)_{jj}}-1$. Row root mean square gives $r(M)\ge\sum_i a_i L(S,u_i)$. Even with one graph block, $L(S,u)+L(T,v)$ can fall short of the individual fold cost.

Use coordinates $e_1,e_2,e_3$ and $f_1,f_2,f_3$ on the two halves. Put $(x,y)=(21,220)/221$, $(r,t)=(7,24)/25$ and
$$
 S=\langle e_1,f_2,y e_3+x f_3\rangle,\qquad
 u=t(y e_1+x f_2)+r(y e_3+x f_3),\qquad z=x e_3-y f_3 .
$$
Let $v=(12u+5z)/13$ and $w=(-5u+12z)/13$. Subscripts $H,L$ indicate the upper and lower halves. Set $s^2=\|v_L\|^2=\|w_H\|^2=1118272/8254129$, $c^2=1-s^2$. Choose $R$ sending $(v_H/c,w_H/s)$ to $(v_L/s,-w_L/c)$. Their Grams agree by orthogonality, so this is possible. Its graph $T$ contains $v$ and is perpendicular to $w$, hence $u,v$ are principal partners with fold charge $4/13$. Their charges are $L(S,u)=r^2(x+y-1)$ and $L(T,v)=c+s-1$.

The strict gap persists with all angles interior. The displayed pairs determining $R$ span $\langle e_1,e_3\rangle$ and $\langle f_2,f_3\rangle$ respectively. On these four coordinates $S$ has rank three and $T$ has rank two. The other two directions of $S$ can therefore be taken as a common unit vector and one perpendicular to $T$. Rotate the former toward the line of $T^\perp$ on the remaining two coordinates and the latter toward the line of $T$ there, both through $\epsilon$ with $\cos\epsilon=999/1000$. The ordinary angles become $\epsilon,\arccos(12/13),\pi/2-\epsilon$. On the support of $u$ each row length retains at least $\cos\epsilon$ times its former value. For either version of $S$ the inequality $L(S,u)+L(T,v)<4/13$ follows from
$$
 c+s<\frac{286922}{220779}
 =\frac{17}{13}+1-\frac{1+r^2(x+y-1)}{\cos\epsilon}.
$$
[Exact checks](check.py) verify the last comparison by squaring. These examples rule out the specific charging arguments. The support inequality (P) remains open in general.
