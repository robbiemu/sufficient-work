# A neighborhood where the singular flags pay for every plane

Internal Codex AI result for [weighted support (P)](../../plans/weighted-planes.md). Independent review pending.

For **any two fixed positive spectra**, including repetitions, the conditional randomized polygon is exact when all folds are sufficiently small. The ordinary angles can approach either endpoint of $[0,\pi/2]$ independently. The test below is uniform in the output dimension and both input widths. A [deterministic extension](deterministic.md) treats simple spectra and distinct switch prices.

## A local integral bound

Write $|X|_1$ for the sum of absolute entries and $e(X)=|X|_1-\|X\|_*$. For a nonzero real rectangular matrix $M$ order its positive singular values $s_1=L\ge\cdots\ge s_r=h>0$. Put $s_{r+1}=0$, $\delta_k=s_k-s_{k+1}$ and take sums over gaps only where $\delta_k>0$. Define
$$
 \Lambda(s)=\sum_k\delta_k^{-1},\qquad
 \tau(s)=\frac{h}{10000 L\Lambda(s)},\qquad
 \eta=(1-1/\sqrt2)h/L .
$$
Let $P_t$ be the projection on left singular directions above $t$. For an orthogonal projection $P$ put
$$
 H(P)=\frac12\sum_j\big(\sqrt{P_{jj}}+\sqrt{1-P_{jj}}-1\big).
$$
The [dual projection charge](../../reviews/dual-price/review.md) satisfies $K\le H$. We prove
$$
 e(M)\le\tau(s)\quad\Longrightarrow\quad
 e(M)\ \ge\ \int_0^\infty H(P_t)\,dt+\frac{\eta}{2}|R|_1 .       \tag{1}
$$
Here $R$ is the part discarded by two matchings described below. The retained matrix has disjoint nonzero columns with one or two entries each. Such matrices attain equality between $e$ and the integral, since each tilted column contributes its scale times its unit absolute sum less its scale. This proves the proposed bound on $J_K$ locally. The [large-excess failure for $H$](../complement/README.md#a-failed-integral-in-rank-five) leaves that global question open.

## Matching the entries

For a vector $x$,
$$
 \|x\|_1-\|x\|_2\ \ge\ (2-\sqrt2)(\|x\|_1-\|x\|_\infty).
$$
Start with a largest entry. Appending magnitude $b$ to a vector of length at least $b$ increases the length by at most $(\sqrt2-1)b$. Summed over rows, the left side is at most $e(M)$ by decomposing $M$ into single rows and using the nuclear triangle inequality. Columns give the same estimate.

Order all nonzero entries by decreasing magnitude, breaking ties consistently. Keep an entry if both its row and its column are unused. Each omission is outside the first position in its row or column, so the discarded sum is at most $2e(M)/(2-\sqrt2)$. By row and column permutations and signs, put this matching on the positive diagonal in decreasing order. Let $D$ be the rectangular diagonal with entries $s_i$ and zeros elsewhere. Use $\|X\|_\#$ for the larger of its maximum absolute row and column sums. By the singular value perturbation bound, the matching differs from $D$ in this norm by at most the discarded sum. Consequently
$$
 q=\|M-D\|_\#\le (4+2\sqrt2)e(M)\le 7e(M)
 \le\eta/(400\Lambda(s)).
$$
In particular $q\le\delta_k/256$ at every gap.

Retain the first $r$ diagonal entries of $M$. Apply the same greedy rule afresh to the block $T=M_{j>r,\,i\le r}$, retaining its matching too. Write $B$ for the resulting matrix and $R=M-B$. Then $\|B-D\|_\#\le q$. Column $i\le r$ of $B$ has a positive pivot $d_i$ and at most one signed tail $b_i$ on a row used by no other column. Its length $l_i$ is within $q$ of $s_i$, so columns stay in their spectral groups.

## Projector estimates

At a positive gap $\delta=\delta_k$ use the threshold $(s_k+s_{k+1})/2$. For $X=M,B,D$ write $P(X)$ for the left projection there and $Y(X)$ for the sum of the outer products of left and right singular pairs there. We use
$$
 \begin{aligned}
 \|P(X)-P(D)\|_\#,\ \|Y(X)-Y(D)\|_\#&\le 16q/\delta,\\
 |P(M)-P(B)-P'_D(R)|_1&\le 256 q |R|_1/\delta^2.                    \tag{2}
 \end{aligned}
$$
To verify this, use $A_X=\left(\begin{smallmatrix}0&X\\X^\top&0\end{smallmatrix}\right)$ and $G_X(z)=(zI-A_X)^{-1}$ on the vertical line through the threshold, $t=\operatorname{Im}z$ and $v=\sqrt{\delta^2/4+t^2}$. The diagonal model splits into blocks of size at most two, so $\|G_D\|_\#\le2/v$. The Neumann series gives $\|G_X\|_\#\le4/v$ and $\|G_X-G_D\|_\#\le8q/v^2$.

The change in the projection above threshold for $A_X$ is $-1/(2\pi)$ times the integral of the resolvent change in $dt$. This follows by diagonalizing and integrating the real part of each scalar resolvent. The imaginary parts cancel. Its two upper blocks are half the changes in $P,Y$. Thus $\int v^{-2}dt=2\pi/\delta$ proves the first bound. For the second, subtract $G_D A_R G_D$ from $G_M-G_B=G_M A_R G_B$. The remainder has entrywise norm at most $96 q |R|_1/v^3$ by changing one factor at a time and using $|U V W|_1\le\|U\|_\# |V|_1\|W\|_\#$. The subtracted term is the derivative at $D$, as the same quadratic estimate shows along a line. Use $\int v^{-3}dt=8/\delta^2$.

The derivative $P'_D(E)$ has only two transposed off-diagonal blocks. Its lower block is
$$
 C_k(E)_{ji}=\frac{s_i E_{ji}+s_j E_{ij}}{s_i^2-s_j^2},
 \qquad i\le k<j ,
$$
using $s_j=0$ beyond $r$ and zero padding if necessary. Differentiate $P^2=P$ and the commutation with $XX^\top$ to get this formula. In particular $|P'_D(E)|_1\le 2 |E|_1/\delta$ and (2) gives $|P(M)-P(B)|_1\le 3|R|_1/\delta$.

## Keeping the exact tilted columns

Let $\Psi_k(E)$ be half the sum of all row and column Euclidean lengths of $C_k(E)$. We claim
$$
 H(P(M))-H(P(B))
 \le\Psi_k(M-D)-\Psi_k(B-D)+180q |R|_1/\delta^2.                   \tag{3}
$$
For $j\le k$ take $v_j(X)=(I-P(X))e_j$, and otherwise $v_j(X)=P(X)e_j$. Each coordinate contributes $(x+\sqrt{1-x^2}-1)/2$ at $x=\|v_j(X)\|\le16q/\delta$. The square-root terms including the half factor change by at most $48q|R|_1/\delta^2$ in sum by (2) and the derivative bound $2x$ for the unscaled root.

Write $v$ for the derivative of $v_j$ at $D$ applied to $B-D$ and $u$ for that derivative applied to $R$. Then $v_j(B)=Sv$ for a scaled orthogonal map $S$ with $\|S-I\|_{\rm op}\le2q/\delta$. Indeed if $j$ belongs to a retained tilted pair with $i\le k$, take on that pair
$$
 S=\frac{s_i}{l_i^2}\begin{pmatrix}d_i&-b_i\\b_i&d_i\end{pmatrix}
$$
and use the same scalar dilation $s_i/l_i$ elsewhere. The distance from identity on the pair is $\sqrt{(s_i-d_i)^2+b_i^2}/l_i\le q/(s_i-q)$. For all other $j$ use identity. Thus
$$
 \|Sv+u\|-\|Sv\|\le \|v+u\|-\|v\|+4(q/\delta)\|u\|
$$
by replacing $u$ by $Su$ and bounding the effect of the dilation. The derivative lengths summed with the half factor give the two $\Psi$ terms. The dilation error costs at most $4q|R|_1/\delta^2$, and the remaining error from (2) at most $128q|R|_1/\delta^2$. This proves (3), even for arbitrarily small retained tails.

## Summing the gaps

We have
$$
 \sum_k\delta_k[\Psi_k(M-D)-\Psi_k(B-D)]\le(1-\eta)|R|_1.          \tag{4}
$$
First separate the active $r\times r$ off-diagonal entries by the triangle inequality. For $i<j\le r$ with $s_i>s_j$, the relevant gaps sum to $s_i-s_j$. Thus the coefficients on the absolute entries in either order are at most $s_i/(s_i+s_j)\le L/(L+h)\le1-\eta$. A tie contributes nothing.

Only $T$ remains in the linearized cost. Its column half sums to $\tfrac12\sum_i\|T_{:,i}\|_2$ since the multiplier on column $i$ is $1/s_i$ while present. The row half is bounded by its absolute sum with the same accounting. At the final gap $h$, keep the saving from using row Euclidean lengths on $T\operatorname{diag}(1/s_i)$. The vector inequality above saves at least $(2-\sqrt2)h/(2L)$ times the sum outside the largest entries of the unscaled rows. Indeed deleting even the largest scaled entry leaves unscaled mass at least the sum outside a largest unscaled entry. The column half saves at least as much per unit outside the largest column entries. Every tail omitted by the second matching is counted at least once, and the retained matching alone pays exactly its absolute sum. This proves (4).

At each gap $P(B)$ includes exactly the first $k$ columns of $B$. Its integrated cost with the nominal gaps is $\sum_i s_i w_i$ for $w_i=(d_i+|b_i|)/l_i-1\le 2q/h$, whereas $e(B)=\sum_i l_i w_i$. Here $\sum_i|s_i-l_i|\le\|R\|_*$. To see this, for two symmetric matrices with difference $E$, the sum of the positive ordered eigenvalue increases is bounded by $\operatorname{tr}E_+$ by replacing $E$ by its positive part and using eigenvalue monotonicity. Reverse the comparison and apply both bounds to the symmetric dilations. Sorting within a tied group makes no difference.

Finally $\|M\|_*-\|B\|_*\le\langle Y(M),R\rangle$ at the last gap by nuclear norm duality. Since $R$ vanishes on the active pivots, (2) bounds this by $16q |R|_1/h$. We have $|M|_1=|B|_1+|R|_1$. Combining (3) and (4) gives
$$
 e(M)-\int H(P_t)\,dt\ge (\eta-198q\Lambda(s)) |R|_1 ,
$$
which proves (1).

## Prices and contact

Use the [shared ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) on mutually orthogonal reducing planes with no further active directions. The positive spectra $a,b$ can be paired in any order. Put $p_i=\min(\alpha_i,\pi/2-\alpha_i)$ for the ordinary angle $\alpha_i$, $f(x)=\cos x+\sin x-1$, and $w_i=f(p_i)$. Require
$$
               \sum_i a_i w_i\le\tau(a),\qquad
               \sum_i b_i w_i\le\tau(b),                            \tag{5}
$$
sorting each list only to evaluate $\tau$. At any price $\lambda>0$ use the two oriented products $M,N$ with the second scaled by $\lambda$. If either excess exceeds its threshold, their sum already exceeds $\sum_i\min(a_i,\lambda b_i)w_i$ by (5) and homogeneity. Otherwise apply (1) twice and integrate the [one-threshold comparison](../../reviews/complement/review.md#one-threshold-and-deletion) $H(P)+H(Q)\ge F(P,Q)$, where $F$ sums folded costs on principal angles. Each plane contributes for length $\min(a_i,\lambda b_i)$. This proves (P).

At equality (1) forces both retained matrices to be exact. The bottom threshold has $H(P)+H(Q)=F(P,Q)$. For clarity, let $\gamma_j(P)=\arcsin\min(\|Pe_j\|,\|(I-P)e_j\|)$ and extend $f$ constantly above $\pi/4$. The cited proof gives
$$
 H(P)+H(Q)-F(P,Q)\ge\frac12\sum_j
 [f(\gamma_j(P))+f(\gamma_j(Q))-f(\gamma_j(P)+\gamma_j(Q))].        \tag{6}
$$
Indeed the two reflection columns give the sine and cosine of a folded half-angle bounded by the sum of the two folded half-angles to $e_j$. Each bracket is positive when both angles are positive. Hence tilted supports of opposite tasks are disjoint. Each tilted pair must meet exactly one axial column of the opposite task, as meeting zero or two gives zero principal cost on that component. These isolated edges account for all the positive folds. They give another simultaneous singular labeling with the same triples of scales and ordinary cosine. On the interior angles, the polar isometry of projection between the two images pairs the lines in either labeling. Pull back the second scale operator by that isometry and take the joint eigenvalue multiplicities with the first scale operator and the cosine operator. Thus a contact spends each positive fold on a whole plane, paying the cheaper scale and choosing either at equality.

For products $C_t=AB_t$ of operator norm at most one, take a common orthogonal output map, private orthogonal input maps and a common invertible inner map, all free. Use adjacent in-range ternary rounding with correct scalar and product means conditional on any supplied mode, one reused weight draw and arbitrary allowed coupling. Integer outputs have second moments at least the absolute means. Hence each excess loss above $\|C_t\|_*-\|C_t\|_F^2$ dominates the oriented entrywise excess. In second, first excess coordinates begin at $(0,\sum_i a_i w_i)$ and add $(b_iw_i,-a_iw_i)$ in decreasing $a_i/b_i$ order. Interpolate and continue at zero. The price bounds prove the lower envelope. Align one task per plane and isolate the private directions in distinct columns. The [partial identity lift](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) realizes these points at the original inner width. Mix adjacent assignments with one supplied bit at an unconditional budget, in addition to $2k(m+n_1+n_2)$ scalar bits for weight size $m\times k$ and input widths $n_1,n_2$. Negative excess budgets are infeasible. On the declining part deterministic contact is exactly the whole-plane points, allowing subsets within ties. Compactness of outer rotations applies also to limiting contacts because a positive price forces equality of both entrywise bounds.

## Examples and scope

With pivot lengths $1,1/2$, add a third row $(t,t)$ for $t>0$ small. The two columns share the tail row. Their excess is $2t+O(t^2)$. The two linearized costs in (4) before subtracting the matching give $(5+\sqrt5)t/4$ together, strictly smaller. With just one tail entry the integral and excess coincide exactly. The strict saving for a shared row is what permits the uniform error estimates.

Take four planes with $a=(1,3/4,3/4,1/2)$ and $b=(3/4,1,1/2,3/4)$. For $d_i=i\cdot10^6$ use cosine-sine pairs $(d_i^2-1,2d_i)/(d_i^2+1)$, exchanged on even planes. Both thresholds equal $1/200000$ and (5) holds. The ratios in decreasing order are $3/2,4/3,3/4,2/3$. This example mixes angles near both endpoints and repeats positive scales on both sides.

Can the local comparison absorb larger rotations by using the smaller $K$ directly? General (P), the unrestricted deterministic curve and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. The [replay](check.py) uses rational rotations and square-root bounds. Run from the repository root.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/flag-k
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
