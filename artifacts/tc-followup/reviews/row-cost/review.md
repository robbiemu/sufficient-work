# Review of the row bounds for reducing planes

**Supported with a proof repair in (5).** This internal Codex AI review checks [the note](../../axes/row-cost/notes.md) at `13e7133b1026` against [the weighted target](../../plans/weighted-planes.md). The [manifest](inputs.sha256) pins the full revisions. The two-plane support and conditional polygon hold. In every rank the relaxed price, its strict obstruction, the separated-scale test and the common-angle result with common minimum hold. The last result needs an endpoint argument when the projected row has mass below one.

## Exact relaxed price and strictness

Use the note's notation on one plane with $a\ge b>0$ and $0<\alpha<\pi/2$. Put $t=\tan(\alpha/2)$. A closed form is
$$
 L_* = a+b(c+s)-(1-t)\big(\sqrt{b(1+s)}-\sqrt a\big)_+^2 .
$$
Indeed $x=\tan(\pi/4-\theta/2)$ and $y=\tan(\pi/4-(\alpha-\theta)/2)$ satisfy $(x+t)(y+t)=1+t^2$ and $L=(a+b)s+c(ay+bx)$. The unconstrained minimum occurs at $b(x+t)=a(y+t)$ by AM–GM. The ratio $(x+t)/(y+t)$ decreases from $1+s$ to one on $[0,\alpha/2]$. Otherwise the minimum on $[0,\alpha]$ is at zero. Completing the square gives the formula. At $(c,s)=(7,24)/25$ and $(a,b)=(36/25,1)$ the bisector is suboptimal. The three lines at the optimizer $\sin\theta=7/25$ cost $267/100$, saving $1/100$ against alignment.

I checked the frame identity on $u,v$ and the quadratic minorant. In the interior regime the AM–GM bound covers even the extended interval for $XY>0$. For $XY<0$, $L\ge a+b$ and $(1-s)/c<c$ give strictness using $|X|+c|Y|\le s$ and its reversal. At separated prices (4) has slack $b(|XY|-XY)$ in its first step. The second step permits the extra contact $v^\perp$ at the threshold, where its off-diagonal moment forces zero weight. For fixed $b$ the gap decreases with $a$, recovering the worst ratio $2/({1+\sqrt2})$ in the equal-price limit $\alpha\uparrow\pi/2$.

One interior plane forces total perpendicular mass above $h$ on $h$ active planes. Under Jensen equality a row carrying such mass is wholly in the joint span and vanishes on one task. The two families of rows are orthonormal within their respective perpendicular frames and mutually orthogonal via an invertible diagonal pairing with entries $\pm c_i$. Their dimensions sum to at most $h$. This proves strictness, even uniformly over output dimension for fixed plane data. Write each projected row in the joint span as $\sqrt{p_j}z_j$ with $z_j$ unit. Above $h(2h+1)$ positive rows a nonzero linear variation of $p$ preserves $\sum p_jz_jz_j^\top=I_{2h}$. Trace forces both signs. The row objective is concave along that interval, so an endpoint eliminates a row without increasing cost. Iterate and pad with zeros. The resulting frame set is compact.

## Repair of the common-angle step

The substitution $y=c/x$ can leave $x+y\ge s$. Even $xy>c$ can occur on an extra row where unscaled (5) fails. At $(c,s)=(15,112)/113$, $x=y=2/5$, the squared projection is $t=113/400$. The raw slack is $-2902/319225$.

Write $z=x+y$ and $A=1+c+s$. The required slack at mass $t$ is
$$
 z(A-z)-s(1+c)t+2(xy-c)_+.
$$
For $z\le1+c$ use $z\ge s\sqrt t$ and concavity of $z(A-z)$ between these endpoints. Both endpoint values cover $s(1+c)t$. For $z\ge1+c$ we have $xy\ge c$ and may replace $t$ by one. The resulting $A(z-s)-x^2-y^2+s^2-2c$ is concave on the triangle with vertices $(1,c),(c,1),(1,1)$ and values $0,0,s(1-c)$. This handles all rows. Projecting away the $k$ left factors above the cap leaves nuclear norm at least $(h-k)c$ in (6). Summation and the root-mean-square bound now give the stated result.

**A failed extension.** Applying this row estimate at every threshold on the minima can overcharge. Let $(c,s)=(12,5)/13$, $a=b=(2,1)$. Take a coordinate with squared mass $1/25$ along $v_1^\perp$ and $24/25$ along the second bisector. Its two weighted lengths sum to $(\sqrt{160}+\sqrt{156})/13<126/65$. Yet the integrated right side after dividing by $A$ is $126/65$, using both planes for one unit and only the first for another. This rules out that pointwise proof of (P).

## Two planes

I checked the [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate) with [simultaneous private compression](../../../tc-overnight/shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm). In the estimate's notation $m\pm h=az^{\pm1}$, and positive row products sum to at least $h$. This pays $2d(z-1)$ of slack. The residual comparison reduces to $(2-4d)z^2+z-1>0$ for $z>1$, with zero residual at one. Scaling gives (2) even for repeated singular values.

For two two-spaces take the cheaper charge $f(\delta)\le [f(q)+f(p)]/2$ unless the claim already holds. Then $\delta\le p$. The [row lemma](../principal-angles/row-geometry.md) and [angle transport](../principal-angles/review.md#perturbing-and-folding-the-angles) permit at most $\delta$ total shortening to a coordinate space. Concentrating that shortening on the smaller fold first leaves at least $f((q-\delta)_+)+f(p-(\delta-q)_+)$. Adding $f(\delta)$ suffices by concavity on $[0,q]$ or $[q,p]$. A capped line already covers one fold, and an uncapped line moves to its nearest axis. Thus (1) holds. The cross-Gram at each threshold retains precisely the jointly present pairs, giving the lengths $\min(a_i,b_i)$.

## A coordinate bound in every rank

For rank $m>0$ let $Q$ use the $m$ largest projector diagonals of $S$, with smallest selected value $\tau>0$. Write $\delta_i$ for the ordinary angles from $S$ to $Q$ and $g(x)=f(\min(x,\pi/4))$. Then
$$
 D(S)\ge\sum_i g(\delta_i).
$$
Extend $H(x)=\sqrt{1-x}-(1-x)$ linearly by its tangent past $1-\tau$, and $G(x)=\sqrt x-x$ by its tangent past $\tau$. The selected deficits and remaining masses stay within the original intervals. Concavity on each diagonal block gives $D(S)\ge\sum_i(H_{\rm ext}+G_{\rm ext})(\sin^2\delta_i)$ by the spectra in the row lemma. The terminal slopes cancel. The sum is therefore nondecreasing and dominates $H+G$, giving the cap.

Consequently for equal ranks $D(S)+D(T)\ge F(S,T)$ whenever their selected coordinate sets can be chosen identical or disjoint. For identical sets use the sum of $g$ on ordinary angles, for disjoint sets use $g(\pi/2-x)$ instead. The chosen sum starts at zero and dominates the folded sum. Move from each coordinate space by one principal rotation at a time. Before and after a move of size $\delta$ the ordered angles interlace a common list by compression to the unchanged codimension-one space. Their change intervals have disjoint interiors and total length at most $\delta$ by angle transport. Integrating the absolute derivative, greatest at one endpoint, bounds the sum change by $g(\delta)$. This proves the conditional row test for arbitrary angles with a common minimum scale.

Partial overlap can charge both endpoints. Take $Q=\langle e_1,e_2\rangle$, $T=\langle e_1,e_3\rangle$ and rotate $(e_1-e_2)/\sqrt2$ in $Q$ towards $(e_3+e_4)/\sqrt2$ by $\delta$ with half-angle cosine and sine $(24,7)/25$. Keeping the other line fixed gives $S$ with selected space $Q$. The compressed projection onto $T$ has eigenvalues $(1\pm\cos\delta)/2$. Thus $F(S,T)=2f(\delta/2)=12/25>238/625=g(\delta)$. Can the excess above the capped move charges pay for both endpoints?

## Scope and replay

The [model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) assumes operator norms at most one, in-range adjacent ternary rounding, conditional product means, one reused weight and free real transforms. Integer outputs give the entrywise lower bound. The common partial identity lift attains the vertices, and sorting by decreasing $a_i/b_i$ gives the polygon with one mode bit beyond $2k(m+n_1+n_2)$ scalar bits. General higher-rank prices, deterministic interiors and the full [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

The submitted replay matched exactly. The [independent checks](check.py) use Python 3.11.15 and rational arithmetic. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/row-cost
d=artifacts/tc-followup/reviews/row-cost
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
