# Near-flat support for equal ordinary angles

**Supported under the [plan](../../plans/weighted-planes.md).** This internal Codex AI review checks [the note](../../axes/polar-support/near-flat/README.md) at `0365148b2f2b` and its manifest at `e2276169f539`. The [input list](inputs.sha256) pins the full revisions. The proof of (P) works in every rank at each price satisfying (1). At $(c,s)=(4,3)/5$ the stated $C=97$ works. A separate refinement below awaits independent checking.

I read the plan's two $h$-column frames as the full active singular frames. Arbitrary output padding and rectangular orthonormal private frames are allowed. Extra positive singular directions would change the row lengths and require another argument. The ordinary angles must coincide, including the choice between complementary angles.

## Checking the proof

Let $g,z,p,T,\Delta$ have the note's meanings. Expanding and using $A^2=2+2c+2s(1+c)$ gives
$$
 A\Delta-\sum_j g_j=2\left[\sum_j\min(c,x_jy_j)-hc\right]\ge0.
$$
If $r$ terms exceed the cap, the projection off their first factors has rank at least $h-r$. Projecting $U^\top V=cI_h$ on the left leaves at least $c(h-r)$ in nuclear norm from the other terms. This also covers $r\ge h$.

The [extra-row correction](../row-cost/review.md#repair-of-the-common-angle-step) is essential. For $c=15/113$, $s=112/113$, $u=v=2/5$ on one row, $xy>c$ and the squared projection is $113/400$. The slack is $90/113$. Setting the projection to one would give $-2902/319225$. The note retains $p$ on the low rows, where $z^2-s^2p=2(xy+c\langle u,v\rangle)\ge2(1-c)xy$. Factoring the remaining slack at $s\sqrt p$ gives the stated lower bound $(1-\theta)kq$.

After sorting $x\ge y$, high rows have $y>0$ since $y=0$ forces $z=s\sqrt p$. Replacing $p$ by one gives the lower bound
$$
 g_0=(z-s)(1+c-z)+2(xy-c)_+.
$$
Up to $z=1+c$ this covers $\theta k(1-x)(1-y)$ by $\theta k<2$, which proves (4) using $y\le(1+c)/2$. Above that point $xy\ge c$ and
$$
 g_0-(1-c)\nu=(\nu-\delta)(s-\nu-\delta)+\delta(1-c-2\delta)\ge0
$$
since $0\le\delta\le\nu\le1-c-\delta$ and $s\ge1-c$. This proves (4) and $\Delta\ge0$ in arbitrary ambient dimension.

For (5), the $H_V,H_U$ block of $VV^\top UU^\top$ equals $cP$. Subtract the identity, zero on this block. In $(VV^\top-I)UU^\top+(UU^\top-I)$ the indicated rows of the first deficit and columns of the second have Frobenius norms $\sqrt{D_V},\sqrt{D_U}$ by idempotence of the complementary projectors. Thus $c\|P\|_F\le\sqrt{D_U}+\sqrt{D_V}$. Expanding $U^\top V$ by rows in the other order puts a factor $P$ beside each residual $Z_U,Z_V$ after left and right multiplication. The two correction products cost at most $D_H$ because $\|P\|_{\rm op}\le1$ and each deficit is positive semidefinite. The residual products together cost at most $\|P\|_F s(\sqrt{D_U}+\sqrt{D_V})$. Adding $B_L$ for the low rows and dividing by $c$ gives (5).

**Why the low rows matter.** For $(c,s)=(4,3)/5$ take $a=24/25$, $b=7/25$ and
$$
 U=\begin{pmatrix}a&bs\\0&0\\0&c\\-b&as\\0&0\\0&0\end{pmatrix},
 \qquad V=\begin{pmatrix}ac&0\\sc&0\\0&1\\-bc&0\\s^2&0\\0&0\end{pmatrix}.
$$
The high sets at $z_0=8/5$ are $\{1\},\{3\}$. Here $\|P\|_*=21/125>(1+2s/c^2)D_H$ with $D_H=784/15625$. Row four supplies $B_L$ and restores (5).

Summing $Q_j$ gives $2(c+s)I_h$. The remaining $w(I-W^\top W)$ costs at most $w\|P\|_*$ in negative trace since the positive eigenvalues of the symmetric off-diagonal block matrix are exactly the positive singular values of $P$. On low rows the diagonal terms cost at most $(z-s)_+/s$, and the two cross terms cost at most $2|1-c/s|xy$. Expanding the high-row square gives the stated identity and bounds the negative trace there by
$$
 y\nu_+/c+(s/c)(c-s)_+(1-x^2).
$$
Using $y\le1$, $1-x^2\le2\delta$ and (4) recovers $C_H$. The two low-row bounds give $C_L$. This proves (2).

Subtract the nuclear norm row by row using $\sum_j (u_j)_i^2=1$. The root mean square bound leaves coefficients $(1/x_j-1)(u_j)_i^2\ge0$ on nonzero rows, so both scales can be lowered to the priced minimum $m_i$. The residual diagonal matrix $\operatorname{diag}(m)-m_{\min} I$ lies between zero and $(m_{\max}-m_{\min})I$. Testing against $T-AI_h$ and applying (2) gives
$$
 e(M)+e(N)-w\sum_i m_i \ge [m_{\min}-C(m_{\max}-m_{\min})]\Delta.
$$
This proves (P) under (1), including the boundary. The two-plane tangent example is a genuine obstruction to dropping this loss. At scales $(4,1)$ its tangent is below $143/12$ and its row sum exceeds $232/19$, straddling the target $12$.

## Scope and examples

For the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), suppose both unpriced lists satisfy the ratio test. Then (1) holds at every positive price by monotonicity and homogeneity of the minimum. Zero prices follow from nonnegative excess. Conditional product means and integral outputs give the entrywise lower bound above the separate floors. With product operator norms at most one and free real transforms, the common partial identity lift and isolated private columns realize whole-plane assignments by in-range adjacent rounding. One shared weight is used. Sort by decreasing unpriced $a_i/b_i$ and mix adjacent assignments with one mode bit beyond $2k(m+n_1+n_2)$ scalar bits, where $k$ here is the common inner dimension. Each segment attains its supporting price under the unconditional budget. The eight assignments of the submitted example give the four claimed excess vertices.

The result leaves general lists, unequal angles, deterministic interiors and the full [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open. In particular a price-specific test alone certifies just that support.

## Strength of the constant

At $(c,s)=(4,3)/5$ the displayed formula gives
$$
 C=\max\left\{\frac{31+21\theta}{3(1-\theta)},\frac{77}{\theta}\right\}.
$$
One term increases and the other decreases. At $\theta=5/6$ the larger is $97$. Optimizing this formula gives the positive root of $3C^2-262C-1617=0$, between $93$ and $94$.

### Provisional refinement for this angle

The following calculation is new to this review and awaits a separate check. It gives $C=61$ by retaining more information in (5) and on the high rows.

With $E=I-UU^\top$, $F=I-VV^\top$, write $VV^\top UU^\top-I=-F-VV^\top E$. On the indicated block the first term costs at most $\sqrt{D_V}$ in Frobenius norm. The second costs at most $s\sqrt{D_U}$ by $E^2=E$ and $\|VV^\top E\|_{\rm op}=s$ from $V^\top E V=s^2I$. Averaging with the transposed estimate gives
$$
 c\|P\|_F\le (1+s)(\sqrt{D_U}+\sqrt{D_V})/2,
 \qquad
 \|P\|_*\le D_H/(1-s)+B_L/c.
$$
The second bound follows by the same residual products as in (5), since $1+s(1+s)/c^2=1/(1-s)$.

Choose $\theta=2/3$, $z_0=7/5$, so $AC_L=45$. Each high row including its overlap charge now costs at most
$$
 B=y(y-c)_+/c+K(1-x^2),\qquad K=s(c-s)/c+w/(1-s)=23/20.
$$
Put $\lambda=305/12$. To see $B\le\lambda g_0$, fix $x$ and minimize $\lambda g_0-B$ over $z_0-x\le y\le x$. The expression is concave on each side of $xy=c$. It suffices to check three boundaries.

* At $z=z_0$, $y\le7/10<c$ and $\lambda g_0\ge\lambda(z_0-s)(1+c-z_0)>K$.
* At $x=y$, the difference is concave on each side of $r=\sqrt c$, since $2\lambda>K$ and $y(y-c)_+$ is convex. Check $z=z_0$, $x=r$ and $x=1$. The last gives $\lambda s(1-c)>(1-c)/c$.
* At $xy=c$, $r\le x\le1$. Equality holds at $x=1$. Otherwise divide by $1-x$ to require
$$
 \lambda(x+c/x-s)(1-c/x)\ge c/x^2+K(1+x).
$$
Both factors on the left increase and the right decreases since $K<2c$. At $r$ the difference is $(974r-871)/15>0$ by squaring.

Thus $A\lambda=61$ suffices. For instance take $a=(248,246,244)/248$, $b=(247,245,244)/248$. Both ratios exceed $98/97$ and the larger equals $62/61$. The whole-plane lower hull in second then first excess units has vertices $(0,738),(245,492),(492,244),(736,0)$ divided by $620$. Can a joint estimate of the high rows and overlap improve the range further?

## Replay

The supplied replay matched. The [independent check](check.py) uses Python 3.11.15 and rational arithmetic for the row examples, constants, scalar boundary checks and both whole-plane hulls. The general inequalities above are analytic. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support/near-flat
d=artifacts/tc-followup/reviews/flat-charge
shasum -a 256 -c "$d/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
