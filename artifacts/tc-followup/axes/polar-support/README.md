# Charging the leading singular line in any rank

This is a partial result for [the reducing-plane support problem](../../plans/weighted-planes.md). Independent checking is pending.

Suppose each of two positive amplitude lists is constant except for **at most one larger value**. The two exceptional indices can differ. In any rank and at any nonnegative objective prices, the support bound (P) holds when the ordinary angles coincide in $(0,\pi/2)$. The proof also reduces this family at **arbitrary angles** to the flat **row** inequality on the two full images. The reduction needs the row inequality at the given axes.

The main estimate allows all smaller singular values to vary. For a real matrix $M$, let $A$ be its leading singular value and $a$ any positive number between the second singular value and $A$, using zero for a missing second value. Replace $A$ by $a$ along a leading left and right singular pair $u,r$ to get $M'$. Write $L(X)$ for the sum of Euclidean row lengths and $\|X\|_{1,e}$ for the sum of absolute entries. Then

$$
 \boxed{\quad \|M\|_{1,e}\ \ge\ L(M')+(A-a)G(u).\quad} \tag{1}
$$

Here $G$ is the [support function in the two-scale argument](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate),

$$
 G(x)=\max_{\|g\|_\infty\le1,\ \|g\|_2\le\sqrt2}\langle g,x\rangle .
$$

For unit $u$ this gives $G(u)=1+f(\eta(u))$ with $f(t)=\cos t+\sin t-1$, $\ell=\pi/4$ and $\eta(u)=\min(\ell,\arccos\|u\|_\infty)$. Indeed a largest coordinate above $1/\sqrt2$ takes a signed unit in the maximizer, with the remaining unit of Euclidean norm along the tail. Otherwise $\sqrt2 u$ is feasible. If $A>a$, equality in (1) requires $r$ to be a coordinate line.

## Consequence for the two products

Use $e(M)=\|M\|_{1,e}-\|M\|_*$ and $D(S)=\sum_j\|P_S e_j\|_2-\dim S$. For a matrix with all positive singular values equal to $a$ except a possible leading $A\ge a$, (1) gives

$$
 e(M)\ge a D(\operatorname{im}M)+(A-a)f(\eta(u)). \tag{2}
$$

Write $F(S,T)$ for the sum of $f$ on the folded principal angles, with unmatched directions contributing zero. Assume

$$
 D(S)+D(T)\ge F(S,T) \tag{3}
$$

for the two full images. This holds in arbitrary output dimension when the ordinary angles coincide by the [common-angle argument](../row-cost/notes.md#restoring-a-rank-constraint-for-a-common-angle) with the [endpoint repair](../../reviews/row-cost/review.md#repair-of-the-common-angle-step).

For $S_M(t)$ the space of left directions at singular values strictly exceeding $t$, the right side of (2) integrates the charge $D$ on the full image and $f(\eta)$ on the leading line, with zero on the empty space. A line together with any subspace pays for their one fold. If the line charge reaches $f(\ell)$ it suffices alone. Otherwise move the line to its closest coordinate axis through angle $\eta$. The fold changes by at most $\eta$ by the angle triangle inequality. The other space pays the new fold by splitting its frame's rows on the axis and its complement and bounding each block's sum of row lengths by its nuclear norm. For two lines move both to coordinate lines, which have zero fold. In both cases use subadditivity of $f$ extended constantly past $\ell$, from concavity. This proves, for the two matrices $M,N$,

$$
 e(M)+e(N)\ge\int_0^\infty F(S_M(t),S_N(t))\,dt
 =\sum_i\min(a_i,b_i)w_i. \tag{4}
$$

The equality uses orthogonal reducing planes with positive singular scales $a_i,b_i$, ordinary angles $\alpha_i$ and $w_i=\cos\alpha_i+\sin\alpha_i-1$. At each level the cross-frame retains exactly the jointly present pairs. Scaling either amplitude list by a positive objective multiplier preserves its form. A zero multiplier is immediate.

In the [product-unbiased ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integral outputs and conditional product means give excess distortion at least $e(M)$ above the separate floor $\|M\|_*-\|M\|_F^2$, and likewise for $N$. For common ordinary angles this gives the exact conditionally randomized polygon. Use unpriced scales and coordinates (second excess, first excess). Start at $(0,\sum_i a_iw_i)$ and add $(b_iw_i,-a_iw_i)$ in decreasing $a_i/b_i$ order, then continue at zero first excess. The positive supporting prices follow from (4). The [common partial identity and private columns](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) realize every whole-plane assignment. Mixing adjacent vertices uses one supplied mode bit beyond the stated scalar charge, assuming free transforms, in-range adjacent rounding, product operator norms at most one and one shared weight draw.

### Contact at a positive price

At equality in (4) each task has at most one nonzero per row. For a flat matrix this follows from equality of entrywise and row sums. For a larger leading value, equality in (1) forces its right line to be coordinate. With that column isolated, equality of the row triangle and entrywise bounds in the coordinate case below gives the same conclusion. Thus the nonzero columns of each task, normalized, are a singular frame with disjoint supports. Their entrywise excesses at unit scale sum to the corresponding $D$.

On the lowest positive-length interval in (4) there is equality in (3). The two normalized frames therefore meet the [flat equality condition](../../../tc-overnight/shared/theory/nonflat-spectra.md#why-equality-forces-the-stated-singular-directions). Exactly as in that argument, their two-coordinate columns give isolated edges, one per positive fold, with the other task occupying a single axis of each edge. For completeness, let $\eta_j$ run over all normalized column charges in angle units. For any $0<z\le\ell$ one may delete a column with $\eta_j\ge z$ or rotate it to its pivot axis otherwise. Disjoint supports within a task preserve orthogonality. The [clipped angular transport bound](../../../tc-overnight/shared/theory/principal-angles.md#angular-change-under-subspace-motion) gives $\sum_i\min(z,p_i)\le\sum_j\min(z,\eta_j)$ for folds $p_i$. Integration against $-f''(z)$ gives $F\le\sum_j f(\eta_j)\le D(S)+D(T)$. Equality forces each column to have $\ell_1$ norm equal to $G$, hence support at most two by the two norm constraints in $G$. It also forces equality for every $z$ by continuity, hence exactly as many two-coordinate columns as positive folds by taking small $z$. A connected component of $k$ such edges uses at most $k+1$ coordinates and contributes at most $\lfloor(k+1)/2\rfloor$ positive folds. Each edge must therefore stand alone and give its own fold.

These columns are actual singular directions. For strictly interior ordinary angles, the polar isometry of projection between the images pairs the corresponding lines. It does so both for the original reducing planes and for the isolated edges. Thus the joint scale pairs within each equal-angle group agree, by simultaneous eigenvalue multiplicities of the two Grams under this identification. Equality at a positive price requires a whole-plane assignment using those scales. As in the [two-plane argument](../superlevels/README.md#randomized-frontier-and-deterministic-contact), compactness of the outer axes rules out a deterministic limiting contact at any other decreasing budget. Exact deterministic interiors remain open here.

## Proof of (1)

Scale to $a=1$ and write $A=b>1$, since equality of the two scales uses just the row bound. Put $d=\sqrt2-1$, $r$ the leading private unit vector and $p_j=\|M'_{j,:}\|_2\le1$.

### No large private coordinate

Suppose $\|r\|_\infty\le1/\sqrt2$. Row $j$ of $M$ has length $\sqrt{p_j^2+(b^2-1)u_j^2}\ge p_j+(b-1)u_j^2$ by $p_j\le1$ and $|u_j|\le1$. Thus $L(M)\ge L(M')+b-1$.

Write $\mathcal O$ for deletion of the diagonal. Applied to the rows of $M$, the [off-diagonal column inequality (2)](../stability.md#a-sharp-cost-certificate) gives

$$
 \|M\|_{1,e}-L(M)\ge(d/b)\|\mathcal O(M^\top M)\|_* .
$$

Indeed each row has length at most $b$. Since $M^\top M\preceq I+(b^2-1)rr^\top$ with equality on $r$,

$$
 r^\top\mathcal O(M^\top M)r\ge(b^2-1)(1-\sum_k r_k^4)\ge(b^2-1)/2.
$$

The symmetric off-diagonal matrix has trace zero, so its nuclear norm is at least twice this Rayleigh quotient. This pays strictly more than $d(b-1)$ in addition to the row bound, proving strictness here.

### A large private coordinate

Sign and order the columns so $c=r_1>1/\sqrt2$ and put $s=\sqrt{1-c^2}$. If $s=0$, the first column is $bu$, all others unchanged by clipping. Take the sum of row lengths on the other columns and use $\|u\|_1\ge G(u)$ and the Euclidean triangle inequality. This proves (1). Equality requires the other entries on the support of $u$ to vanish and each remaining row to have at most one nonzero.

For $s>0$ use $e_1=cr+sq$ with $q$ unit perpendicular to $r$. The direction $sr-cq$ is in the tail of the private coordinate system. Write

$$
 x=M e_1=bc u+s v,\qquad y=M(sr-cq)=bs u-c v,\qquad v=M q .
$$

Then $v\perp u$ and $\rho=\|v\|_2^2\le1$. Let $t_j$ be the length of the remaining private component in row $j$. Thus

$$
 \|M\|_{1,e}\ge\sum_j(|x_j|+\sqrt{y_j^2+t_j^2}),\qquad
 p_j^2=u_j^2+v_j^2+t_j^2.
$$

Use the two-column parameters
$$
 X=\sqrt{b^2c^2+s^2},\quad Y=\sqrt{b^2s^2+c^2},\quad
 h=(b^2-1)cs,\quad m=XY,\quad z=(m+h)/b,
 \qquad \xi=Y/b,\quad k=X/b.
$$
In particular $\|x\|_2\le X$, $\|y\|_2\le Y$, $m^2=b^2+h^2$, $1<z\le b$ and $m-h=b/z$. In each row suppress the index and put $B=\sqrt{k^2y^2+t^2}$, $J=\xi|x|+B$. Inverting the two-column change gives

$$
 p^2=\xi^2x^2+B^2-2hxy/b^2 .
$$

Always $J\ge p$. When $xy>0$, $J^2-p^2\ge 2(m+h)xy/b^2$ and $p^2\ge(1-h/m)J^2/2$. Thus $J\le\sqrt{1+z^2}\,p$ and, since $p\le1$,

$$
 \sum_j(J_j-p_j)\ge \gamma\big[h+(1-\rho)cs\big],\qquad
 \gamma=\frac{2z}{b(1+\sqrt{1+z^2})}.
$$

Here positive products sum to at least $\langle x,y\rangle=h+(1-\rho)cs$.

The remaining private component has to be included in both row lengths. By $p\le1$, the relation $y=bsu-cv$ gives $\sqrt{y^2+t^2}\le Y$ and $B\le kY$ since $kY=m/b\ge1$. Rationalizing therefore yields

$$
 \sum_j(\sqrt{y_j^2+t_j^2}-B_j)\ge(1-k)\|y\|_2^2/Y
 =(1-k)\big[Y-(1-\rho)c^2/Y\big].
$$

The term lost for $\rho<1$ is covered since
$$
 (1-k)c^2/Y=\frac{(1-b^{-2})s^2c^2}{(1+k)Y}
 \le\frac{sc}{b(1+k)}\le\frac{2dsc}{b}\le\gamma sc
$$
using $Y\ge bs$, $k\ge c$ and $z\ge1$. Combining the two sums gives

$$
 \|M\|_{1,e}-L(M')\ge (1-\xi)\|x\|_1+(1-k)Y+
                  \frac{z^2-1}{1+\sqrt{1+z^2}}. \tag{5}
$$

This is where extra private columns matter. The middle term pays $(1-k)Y$ even though the tail was grouped in Euclidean norm.

### Comparing the scalar terms

Use $bu=cx+sy$, subadditivity and $G(w)\le\min(\|w\|_1,\sqrt2\|w\|_2)$. The coefficient $(b-1)c/b-1+\xi$ is nonnegative since $Y^2-(b-(b-1)c)^2=2b(b-1)c(1-c)$. To prove strictness in (5) relative to $(b-1)G(u)$ it suffices to have

$$
 R=\sqrt2\big[((b-1)c/b-1+\xi)X+(b-1)sY/b\big]-(1-k)Y
 <\frac{z^2-1}{1+\sqrt{1+z^2}}. \tag{6}
$$

Set $H=(cX+sY)/b$, $K=(z-1)^2/z$, $x_0=1/z$, $\tau=s/c$. Expanding gives
$$
 H^2=1+2cs/(bz)=1+\frac{1-z^{-2}}{b^2-1},\quad
 (X+Y)^2=(b+1)^2+bK,
$$
$$
 R=\sqrt2\left[(b-1)(H-1)+K\left(1-\frac b{b+1+X+Y}\right)\right]+d(Y-m/b).
$$

Divide by $z-1$ and write $x=x_0$ below. The first term in brackets divided by $z-1$ is
$$
 \frac{z+1}{z^2(b+1)(1+H)}
 \le\frac{x^2}{1+\sqrt{1+\tau x^2}}.
$$
Indeed $(b+1)(1+\sqrt{1+2cs/(bz)})$ increases with $b\ge1$ at fixed $z,c,s$, since $(b+1)^2/b$ does. Use $b\ge z$ and $2cs\ge\tau$. Also $X+Y\le\sqrt2(b+1)$ and
$$
 \frac{Y-m/b}{z-1}=\frac{(1+x)\tau\xi}{2(1+k)}\le\frac{(1+x)\tau}4
$$
since $\xi\le k\le1$. Consequently $R/(z-1)$ is at most
$$
 \Psi(\tau)=\sqrt2\left[\frac{x^2}{1+\sqrt{1+\tau x^2}}+(1-x)\left(1-\frac d{1+x}\right)\right]
 +\frac{d(1+x)\tau}4 .
$$
This is convex on $[0,1]$ by convexity and decrease of the reciprocal on the positive axis. Compare both endpoints to $J_*=(1+x)/(x+\sqrt{1+x^2})\ge2d$.

At zero, $(2d-\Psi(0))/\sqrt2=x(2-4d+x-x^2)/(2(1+x))>0$. At one put $\sigma=1/(1+\sqrt{1+x^2})\in[d,1/2]$. Rationalizing $J_*$ gives
$$
 (1+x)(J_*-\Psi(1))
 =1-9d/4+dx/2+d(3/4-\sigma)x^2+
       ((1-d)\sigma-1)x^3+\sigma x^4 .
$$
Substitute $x=t/(1+t)$, holding $\sigma$ fixed, and multiply by $(1+t)^4$. The constant, linear and quadratic coefficients are positive from the first three displayed terms. The cubic and quartic coefficients are $3-6d+(1-3d)\sigma$ and $2(1-d)\sigma-d$, both positive over the indicated range. This proves (6) and (1).

## Example and limits

With three ordinary cosine-sine pairs all $(4,3)/5$, take $a=(1,1/2,1/2)$ and $b=(3/4,1/2,1/2)$. The randomized excess polygon goes through $(0,4/5)$, $(3/10,2/5)$, $(7/10,0)$. At unit price its support is $7/10$, above the $3/5$ obtained by charging the common smallest scale everywhere. A fair mixture on the first segment costs $(3/20,3/5)$, a strict improvement on deterministic policies at that budget.

For a boundary to (1), replacing $G(u)$ by $\|u\|_1$ overcharges by $1/40$ in the [repeated-row example](../superlevels/README.md#example-and-boundary). The argument gives a sum of row lengths on the clipped matrix, so iterating (1) down a general spectrum would require another estimate. Can one retain enough of the private column excess after clipping to pay a second line?

## Replay

Run from the repository root with Python 3.11. The checks cover the exact example, scalar algebra and a boundary. The general proof above uses no grid search.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~
