# Checking weighted support and deterministic contacts

**Supported.** This internal Codex AI review checked the [argument](../../axes/weighted-global/README.md) at SHA-256 `fed64d7459a39348fd346cfa1fa8eeec38a8e3552ec0723a6282b8c822a62406` and its [bundle](../../axes/weighted-global/SHA256SUMS) at `6a14003655bb4f2250aa87276803e384d522cb8a37e98977adc3dab1d857ad58`. It meets the [first target](../../plans/weighted-planes.md) for all positive amplitudes, including arbitrary commuting remainders. It also gives every deterministic contact on the declining conditional frontier, including limits. The deterministic optimum between contacts remains open.

## The row inequality

On a plane the active direction contributes $t_i z_i$ to the image projector diagonal. The corresponding contributions to the square root Gram diagonal and squared row length are $a_i t_i z_i$ and $a_i^2 t_i z_i$. The reducing hypothesis gives these identities even at repeated singular values. A common eigenline uses $z_i=1$ if active and $0$ otherwise. Including the joint kernel ensures $\sum t_i=1$ in each row.

The submitted tangent difference in (2) expands as written, using $h'(p)=-1/(2r(1+r)^2)$ for $r=\sqrt{1-p}>0$. The following independent argument gives a strict gap and covers the endpoints. Take expectation over the row masses $t_i$ and set
$$
 y=\sqrt z,\qquad s=\sqrt{1-z},\qquad r=\sqrt{\mathbb E s^2},\qquad
 J=1+y(h(z)-h(p)).
$$
Expanding $J^2$ with $y^2=1-s^2$ gives
$$
 (1+r)^2(1-\mathbb E J^2)
 =2\mathbb E[y(r-s)]+\mathbb E\left[\frac{2y+s-1}{1+s}(s-r)^2\right].
$$
The last term is nonnegative since $y+s\ge1$. As $r\ge\mathbb E s$, the first term is at least $-2\operatorname{Cov}(y,s)$. With primes for an independent draw this equals $\mathbb E[(y-y')(s'-s)]$. The two factors have the same sign and each has magnitude at least $|z-z'|/2$. Thus $1-\mathbb E J^2\ge\operatorname{Var}(z)/8$. In particular equality in (2) forces constant $z$ on every positive mass.

In (3) the Cauchy bound on $\mathbb E[a y J]$ is therefore at most $L(1-\operatorname{Var}(z)/16)$. For constant $z=p>0$ the remaining Cauchy gap is $\sqrt p(\sqrt{\mathbb E a^2}-\mathbb E a)$, zero exactly for constant amplitude. A zero row has $p=0$ because all active amplitudes are positive.

I checked the [complementary estimate](../../axes/diagonal-cost/README.md) and [prior review](../second-cost/review.md). In their notation the two perpendicular norm bounds $\sqrt{\Delta/8}$ and $\sqrt{\Delta/2}$ cost at most $9\Delta/16$ on rationalizing against a parallel component at least one. Testing the resulting column inequalities against the polar factor uses only contractivity and its image projection. This applies at any private width, including deficient rank. It bounds $\sum h(p)D$ by $e(M)$, while the row lengths bound $\sum(L-D)$ by the same quantity. Consequently (1) holds with slack at least $\sum_j L_j\operatorname{Var}_{t_j}(z)/32$. Tightness forces the stated row conditions.

## From projected lines to integer counts

The projected axes on each plane satisfy $\sum_j (\Pi_i e_j)(\Pi_i e_j)^\top=I_{E_i}$, of trace two. Modulo $\pi/2$ their distances to the two singular lines sum to at least the folded angle. Strict increase of $f$ reduces a minimizing pair to a fixed sum, and strict concavity leaves just the two endpoints, also at fold $\pi/4$. This proves (4) with its equality set. For a positive price equality propagates through every plane and both row bounds. The off-diagonal identity in the $u_i$ frame forces equal masses on $v_i$ and $v_i^\perp$ since $c_i s_i>0$. The diagonal identities give the complementary equal masses $\delta_i$ on $u_i$ and $u_i^\perp$.

For the count, use only rows with a nonzero projection on a $u_i$ **line**, meaning the projected vector is parallel to that line. Their two fractions are $(1,c_i^2)$. This excludes every remainder line, and pins every other projection in that row to a $u_k$ line with the same ordinary cosine. Both row lengths are positive, so the two Cauchy equalities pin both priced amplitudes. Each such row contributes exactly one unit to the sum of the $\delta_i$ over a single group $(a,b,c)$. Thus that sum is integral even at ties. A shared folded angle or a shared ratio alone does not imply membership in one group. For $a_i>b_i$ only $\delta_i=1$ is possible, and the reverse inequality gives $\delta_i=0$. This proves the stated description of the cost pairs. Zero price gives only the trivial lower bound. Commuting endpoint angles contribute zero.

## Conditional frontier and scope

In the [scalar model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), conditional product means and $Z^2\ge |Z|$ give $E_t\ge e(T_t)$ in each mode. At price $\lambda>0$ use $(M,N)=(T_1,\lambda T_2)$ in (P). Each plane switches at $A_i/B_i$. Decreasing ratio order gives nondecreasing slopes, and adjacent endpoints share a supporting price. Conditional mixing attains their chord under the unconditional budget. At deterministic contact, including an approaching sequence, both gaps $E_t-e(T_t)$ must vanish in the limit since the price is positive. Compactness of the three outer orthogonal groups and continuity of $e$ then suffice. The inner maps may be unbounded.

For [attainment](../../../tc-overnight/shared/theory/nuclear-axes.md), every ordinary plane is spanned by two product directions in $\operatorname{im}A$. The active common eigenlines lie there too. Complete inside that image first and scale the remaining inner kernel basis to bring both private centers into range. Each nonzero private singular direction can be placed on its own axis. The deterministic partial identity and adjacent input rounding give second moments equal to the absolute means on the product. This realizes every whole-plane assignment, even with a shared rank-deficient weight. The scalar fields charge $2k(m+n_1+n_2)$ bits, and mixing two supplied policies adds one bit. The conclusion uses free real transforms. Paid transforms, clipping, biased products, general vector codes and nested lattices remain outside this answer to [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Independent examples and replay

The [exact checks](check.py) use 286 rational two-point laws and a three-plane tie at $\lambda=2$, $A_i=4/5$, $B_i=2/5$, $(c_i,s_i)=(5,12)/13$. Mix both coordinate triples and both private frames by $Q=I-2\mathbf{1}\mathbf{1}^\top/3$. Align the first two resulting planes to their first lines and the third to its second line. The masses $(5,5,8)/9$ sum to two and the costs in second, first order are $(16,16)/65$.

With all three mixed planes aligned to the first lines, the nonzero blocks are $Q\operatorname{diag}(d)Q^\top$ for $d=A,Bc,Bs$. Changing only the third entry of a constant list by $\eta$ adds $16|\eta|/9$ in off-diagonal absolute sum. Complementing just the third angle produces support slack $896/585$. Keeping all angles and lowering the third scales to $(3/5,3/10)$ gives slack $32/39$. In a separate example, also changing the third angle to $(3,4)/5$ gives six distinct contact budgets at one price. A single ordering within this tie visits just four of them.

The final check uses weight $\operatorname{diag}(2,3,5,0)$ and a common kernel multiplier of 100. It attains both endpoints for one ordinary plane. Rotating the first line into a common eigenline keeps (4) tight and creates strict support gaps $3/25$ and $4/25$ according to activity of that eigenline on the second task. This tests why the row equality is needed. Can the variance bound and strict concavity together quantify the deterministic loss above a chord between contacts?

I checked the submitted replay source, including the directions of the square root enclosures, the four-plane contact and the enumeration of all 16 assignments. The three upstream and one local transcripts matched with Python 3.11.15 and assertions enabled. Run from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
for d in "$x/axes/diagonal-cost" "$x/reviews/second-cost" "$x/axes/weighted-global" "$x/reviews/weighted-global"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
