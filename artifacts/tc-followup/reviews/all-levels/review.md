# Review of the weighted support bound at all levels

**Supported under the stated assumptions.** This internal Codex AI audit checks [the weighted argument](../../axes/layer-partner/weighted/README.md) at manifest SHA-256 2330d22360f586ccef7211d6012c66f7276822532d9bc1d08c6e3a8e91e919e6. I also checked [the earlier spectral argument](../../axes/layer-partner/README.md) at 1188ed69b4c6e12b4cb0030cf28a4a8de18851f9e7c1cc0b2838b4d62ce45bc2. The [input hashes](inputs.sha256) pin both proofs and the replays.

On real orthogonal reducing planes with positive scales, $0<c_i<1$, no further active directions and arbitrary orthonormal private frames, the weighted proof gives
$$
 e(M)+e(N)\ge\sum_i\min(a_i,b_i)(c_i+s_i-1)
$$
whenever $\max b_i/\min b_i\le501/500$. The other positive list is arbitrary. I found no missing spacing, multiplicity or width restriction. This proves [weighted support](../../plans/weighted-planes.md) in this range and gives the claimed randomized polygon and deterministic contact **costs**, including limits.

## A strict pairing and the correction

In the [original text](../../axes/layer-partner/weighted/original-partner.md) at manifest fc85b1ace8183071fe51b598489e0dc8005fd91a7735b5b5aff09c9038acad78, one sentence could be read as equality of the two pairings with nuclear norms. Take single columns $V=(4,3)/5$, $Z=(3,-4)/5$, $R=(4,3)/5$, $U=(3V+4Z)/5$ and $S=(1)$. The only pivot of $G$ is at $(1,1)$. The projected mask norms are $4/5$ and $3/5$, and the pairings are $16/25$ and $12/25$. Thus $g-1=3/25<2/5=\Gamma(F,J)$. The [revised sentence](../../axes/layer-partner/weighted/partner.md#the-baseline-at-the-chosen-prices) uses upper bounds, as required by the displayed inequality. I compared the archived and current files, verified this was the only change to the argument and rechecked the new manifest.

## The pivot estimate

I use the notation of [the local proof](../../axes/layer-partner/weighted/pivot.md). Signing the row axis makes $g>1$ without assuming a sign for $L$. Each dual tail has length at most $\sqrt{2-g^2}<2-g$, since the difference of squares is $2(g-1)^2$. This proves the inactive cases and gives strictness at $L<\beta$ and for nonzero tails at $L>\beta$. Distinct pivot columns and rows permit at most one share of each kind per ordinary entry. Their total weight is at most one. The absolute sums may replace Euclidean lengths **after** deciding activity.

For an active pivot rescale $L=1$. Complete $R$ as in the proof, including zero singular values in $D$. On a fresh left axis, $Ax$ is zero and $Dy$ has coordinate $-\alpha_i$. On the original singular axes subtracting the two numerators in (3) gives $(1+a_i)(\alpha_i-u_i^\top f)$. On the remaining orthogonal complement $Ax=-f$ in those coordinates. Thus $Ye-f=Ax-Dy$ and $\|Ye\|=1$ even for a private kernel.

### A direct check of the distant case

I recomputed the common threshold estimate in the normalized units. Put $v=(G-Y)e$, $q=1-\beta$, $p=f^\top Ye$ and $H_0=R\operatorname{diag}(h_i)R^\top$, with
$$
 h_i=\frac{w_i\min(q a_i,\beta(1-a_i))}{1-a_i^2}\quad(0<a_i<1)
$$
and zero elsewhere. Then $0\le h_i\le w_i/2$ and $a_i h_i\le\beta w_i/2$. The coefficient $q a_i-(a_i-\beta)_+$ equals the minimum in the numerator before multiplying by $w_i$. At $a_i\ge1$ it is nonpositive. Using $Me=f+x$ and $M^\top f=e+y$ gives
$$
 q(g-1)-W^\beta\le -q(1-p)-q\langle x,v\rangle
               -\langle x,MH_0e\rangle-\langle y,H_0e\rangle .
$$
The column vector to project off $f$ is now
$$
 Ge-(qv+MH_0e)/\theta=\beta(Ge-Q)+q(Ye-2v/3),\qquad Q=MH_0e/(\theta\beta).
$$
The coefficients of $Q$ multiplying $\alpha_i u_i$ lie in $[0,5w_i/6]$, so $\langle v,Q\rangle\ge\|Q\|^2$. Subtracting the squared pivot of $Ge-Q$ using $-z^2\le1-2z$ bounds its squared tail by $1+2\langle f-Ye,Q\rangle-\|Q\|^2\le1+2(1-p)\le(2-p)^2$. For the second endpoint, test $[Ye,Ye-2v/3]$ against $f$ and the normalized tail, using zero if needed. The squared nuclear norm is at most $2+4/9+4/3=34/9$ by the Gram trace and determinant. This bounds $p$ plus the second tail by $\sqrt{34}/3$.

The row vector $G^\top f-5H_0e/2$ has tail at most $\sqrt{2(1-p^2)}+5(\sqrt2-1)/8$. Indeed, split off $G^\top(f-pYe)$ and center the coefficients $p w_i-5h_i/2$ on their interval of width $5(\sqrt2-1)/4$. Here $0<g-1\le p\le1$. Adding $p$ costs at most $\sqrt3+5(\sqrt2-1)/8$ in total.

These estimates leave $(1-p)(q-\theta t-(1-\theta)r)\ge0$ and the two displayed margins in the local proof, each coefficient above $.003$ for $q\ge1/10$. In this range $b_i\le(501/500)\beta<1$ after rescaling. The lost credit less $C_j$ is bounded above by
$$
 \left\langle V^\top(Ye-f),\,\operatorname{diag}((b_i-\beta)_+)\kappa\alpha\right\rangle
 \le .002(t+r).
$$
This uses $w_i\le c_i\kappa_i$. The bound $c_i^2+\kappa_i^2\le1.64$ gives $x_j\|\kappa\alpha\|\le.82+t+r$. The reserve therefore costs at most $.001(t+r)$, preserving strictness.

### The near case and the signed term

For $q<1/10$, $\tau_i\le q$ allows the low-cosine term of weight $\tau_i$ in (4) to absorb its share of the negative square. After subtracting $\tau_i\alpha_i\xi_i$ that share becomes $-\tau_i\|f_i-\alpha_i z_i\|^2/2$. This identity holds for either sign of $\alpha_i\xi_i$. Above $4/5$ the perpendicular coefficient is $q_i(s_i-c_i)-\tau_i c_i/(1+s_i)$. Its magnitude is at most $q<.1$, less than $\theta(c_i-s_i)$. The $u_i$ coefficient is always $q_i w_i$.

For $b_i\le1$ one has $b_i\le1-q_i$, and $b_i>1$ gives $q_i=0$. These imply the upper bound by $b'_i(1-a_i^2)$ in both scale regimes, including $a_i=1$. Expanding $e^\top H'e-\langle Me,MH'e\rangle$ yields both negative tail pairings. Since $a_i b'_i\le(1-q_i)w_i/2$, the $u_i$ coordinate before division by $\theta$ has factor at most $.55w_i$. Thus $T$ lies coordinatewise between zero and $v$ also for negative $\alpha_i$ and at the cutoff.

The difference in the square completion is $1-\|Ge\|^2/2+\langle v-T,T\rangle$. In (6) the term from $v-T$ still pairs nonnegatively with $T$ because $(I-tA)^{-1}A$ is diagonal and positive in these coordinates. Since $t/(1-t)<1/5$, the two half squares absorb the cross term with $.4\|J_0\|^2$ left. Centering the row coefficients leaves $5(\sqrt2-1)/8$ and $t+r<1/4$ bounds the other row term. After subtracting $\theta/5$ the coefficient on $r$ exceeds $.03$. This also proves (7) when $t=0$ by the row alone.

Projecting (6) onto $V$ costs at most $1.2(t\|J_0\|+r)$ from $J_0,y$. The remainder uses $c_iw_i+s_i(s_i-c_i)=1-c_i$ for $s_i\ge c_i$ and $s_i(c_i-s_i)\le c_i^2/4$ otherwise. Thus $|m_i|\le.85$ through the cutoff. Above it $|m_i|\le1.05$ and $\kappa_i\le1/2$, so the same weighted sum-of-squares bound applies. With $\sigma\le.001$, the product estimate in the proof leaves $h_j\le.1t\|J_0\|^2+.0012r$. The term $\theta t(g-1)$ and the remaining row coefficient give strictness whenever $t+r>0$.

## The partner charge

In [the partner proof](../../axes/layer-partner/weighted/partner.md), $H$ assigns value one to the private kernel. Its scalar function of $N^\top N$ is $1/2$-Lipschitz, so the variance formula using independent copies gives $2\sigma_p$ at most the off-diagonal Gram column length, also capped by $\epsilon$. The cap is subadditive. For a unit row of absolute sum $l$, the uncapped sum is at most both $l^2-1$ and $\sqrt{l^2-1}$. The latter uses $1\le l\sum|u_p|^3$. Switching at $\sqrt2$ gives the stated small-row bound. For the two other cases the ratios are at most $(80\epsilon+B)1.71$ and $2B\cdot120/119$, both below $2.03$. This proves $\Sigma\le1.015E$.

The discarded entries cost at most $1.71E$ since $1/(2-\sqrt2)<1.71$. Multiplication by $H^{-1}$ preserves this upper bound on the sum of row lengths. Matching the retained row lengths by $Z_0$ costs at most $B\sqrt{2B/(B+1)}\,\Sigma$ in additional nuclear distance by the reciprocal variance comparison. Thus $\Delta\le2.75E$. Stacking two contractions after projection onto opposite sides gives norm at most $\sqrt2$ and proves (11).

For every pivot subset the signed mask has row Gram $K$. Compressing $VV^\top$ to the selected axes or $K$ to the image of $V$ preserves the nonzero eigenvalues. The summand $\sqrt z+\sqrt{1-z}-1$ vanishes at zero. This yields the corrected matching inequality, including empty cuts. For the additional price $\mu_p$, each cut of $Z_0$ sees exactly the full pivot split or an empty split on each column. Its integrated error is at most $(1+\sqrt2)\epsilon\Delta$.

The square against $\operatorname{sgn}(z)e_p$ in the seminorm of $A$ can be weighted by $|z|/s_{lp}$ because each row cost is nonnegative. Where $z\ne0$, invertibility of $H$ gives $x_j>0$. After replacing $F,x_j$ by $Z_0,|z|$, the terms sum to $\mu_p s_{lp}$ per side and column. The two replacements cost $2\sqrt2\epsilon\Delta$ and $1.71\epsilon E$. The remaining shortage is bounded using $1-\ell_p\le1-\ell_p^2$ on the selected columns and $\|F^\top F-Z_0^\top Z_0\|_*\le(1+B)\Delta$. This gives the coefficient $(2+3\sqrt2+B)2.75+1.71<22$ in (12).

For a representative row the positive-part coefficient in $C_j$ is at most $|b_i-\beta_p|$. Replacing its polar row by the retained one costs at most $\epsilon d'_j$, and replacing $\zeta_j$ by $x_j$ adds at most $\sigma_p d'_j$. The reserve leaves $.86\sigma_p+2\epsilon d'_j$. Each selected column occurs once in this step, so $\sum d'_j\le1.71E+2B\Sigma<3.75E$ for $E>0$, with zero cost for $E=0$. In each column of $JZ_0$ the representative is a largest entry in absolute value. The absolute sum of all remaining entries is at most $1.71G_0$. Including the row discrepancies gives $2G_F+12E$ as an upper bound. The total savings are at least $.0431E+.996G_F$. This step removes any dependence on the number of levels.

## Equality, costs and limits

At equality $E=G_F=0$. Thus $N$ has disjoint columns, $H$ is diagonal, $Z_0=F$ and all corrections and reserves vanish. Equality of the summed row lengths and the two cut nuclear norms now allows at most one nonzero per column per side. The full matching bound must be tight since every additional cut also obeys its own upper bound. All pivots have $L\ge\beta$, and those above $\beta$ have vanishing tails. No ordinary slack is used. At $L=\beta$ the other dual entries in that row and column have magnitude strictly below one, forcing both tails to vanish too.

Each pivot is therefore a singular pair with $f=U\alpha$, $\|\alpha\|=1$ supported at $a_i=L$. The number $x_j^2=\sum_i c_i^2\alpha_i^2$ lies strictly between zero and one. Hence pivot rows correspond bijectively to two-entry columns. The Jensen bounds $g\le x_j+\sqrt{1-x_j^2}$ sum to equality after subtracting one per row. Strict concavity fixes the ordinary cosine on each support. Projecting $f$ onto $\operatorname{im}V$ identifies $V\alpha$ up to sign with the corresponding normalized column, forcing a common $b_i=\beta\le L$. Full use of the credits and positivity of every $w_i$ imply $\sum_j\alpha_{ji}^2=1$ whenever $a_i>b_i$. The orthonormal pivot vectors therefore span every such coordinate. Counting them in each joint group charges the second task all strict assignments and a subset of ties. The empty matching gives zero second excess.

In the [free-axis model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) each supplied mode fixes the transforms and preserves scalar and product means. Integrality gives $E_t\ge e_t$ in that mode, where $e_t$ is the oriented entrywise excess. Pricing the second physical spectrum by any $\rho>0$ preserves the ratio. From $(E_2,E_1)=(0,\sum_i A_i w_i)$ the increments $(B_i w_i,-A_i w_i)$ have nondecreasing slopes $-A_i/B_i$ in the prescribed order. The supporting prices therefore give the polygon at an unconditional excess budget. A negative budget is infeasible and the first excess reaches zero at the last vertex. For deterministic contact at a declining budget $b$ with value $f(b)$, choose a positive supporting price $\rho$. Then
$$
 E_1-f(b)=\rho(b-E_2)+(E_1-e_1)+\rho(E_2-e_2)+
           [e_1+\rho e_2-f(b)-\rho b].
$$
All terms are nonnegative. In a limiting contact they vanish and compactness of the outer orthogonal maps gives an equality orientation even if the inner gauge diverges.

Both directions of each plane lie in the shared image. Extending the aligned axes there first permits a single partial identity weight. The unpriced operator norm bounds keep the active input rows in range and one finite common kernel multiplier handles both private blocks. This attains the entrywise bounds by adjacent ternary rounding at $2k(m+n_1+n_2)$ scalar bits. Mixing neighboring assignments costs one supplied mode bit with both sets of real transforms free.

## Earlier proof

The earlier result also holds with its additional $\mathcal L\le17/5$ test. I checked the [pivot integral](../../axes/layer-pivots/README.md#two-estimates) by taking the lower duration for inactive pivots. For distant active pivots the extension to the upper duration costs at most $\sqrt2\epsilon(t+r)$ by pairing $Ye-f$ with the sum of plane vectors proportional to $u_i+z_i' d_i$, $0\le z_i'\le1$. This fits in the common threshold margins above. For near pivots the duration capped at $L$ leaves $q_i=(1-b_i)_+$ in normalized units. The coordinate argument above applies with $k_i=q_i d_i$ and no reserve. Both projected parts of the level dual remain contractions.

In the earlier partner estimate (3), for $x\ne z$ the ratio of the tangent gap to its proposed upper bound increases toward either endpoint from $z$. At zero it is $s+c(1-s)/(1+s)\le1$ and at one interchange $s,c$. Normalizing nonzero columns of $XU,YU$ bounds the $p_{il}$-weighted sum of squared standardized differences in row $i$ by $1-q_i$. Endpoint columns have zero gap on their support. Cauchy–Schwarz gives (3). In (4) the variance contribution in a crossing gap equals $(v-u)^2p(1-p)+(m-u-p(v-u))^2$. The other multipliers are convex on that gap, so the endpoint maximum suffices. The private kernel receives the lowest squared scale. The substitution $t=s^2$ gives the factor $1/4$ in (5).

The earlier cap is $(B^2-1)/2$, still within the row estimate. The inverse square root gives the extra factor $1/2$ in (8). Shortening the disjoint columns costs at most $\Delta$ by a test against their normalized directions. The cut replacements, shortage and row test together cost $\sqrt2(5+B)\Delta+1.71E\le26E$. The integrated coefficient $26/500+(2.03/4)\sqrt{17/5}<.99$ forces $E=0$ at equality. The lowest cut then gives the same isolated pairs. Each two-entry column pays $bw_i$ against integrated allowance $\min(L,b)w_i$, forcing $b\le L$.

The scalar obstruction also checks. With symmetric tails $p_j=1/(4(2j-1)^2)$ through $n$, the variance is $2\sum_j(2j-1)p_j$. The integral is $2\sum_j\sqrt{p_j(1-p_j)}\ge(\sqrt3/2)\sum_j1/(2j-1)$. Its square divided by the variance diverges, even after translation and rescaling into the spectral window.

## Independent checks and scope

The [control](check.py) uses rational arithmetic and directed root bounds without importing the supplied checkers.

* For $a=b=501/500$ on an isolated first pivot, take $c=12/13$, $s=5/13$, $f=u$, $R=1$ and partner private column $(4,3)/5$. Supply a separate plane at partner scale one. The price is $\beta=1+16\epsilon/25$. Omitting $C_j$ loses $(b-\beta)w=9/40625$. The signed correction pays exactly this amount. Thirty tilted trials include nonzero private kernel components, both sides of $c=4/5$, the exact branch point $q=1/10$ and six positive reserves.
* Two active rows select the same private column for three private frames. For the first pivot, replacing column tail length by absolute sum before testing activity would give $41/25>L-1=39/25$. Its actual squared column tail length is $1529/625$ and the row tail length is $2/25$, giving activity even at $\beta=501/500$. For $N=I+\epsilon vv^\top$ with $v=(4,3)/5$, padded by two zero rows, the ratio $\Sigma/E$ is strictly between $1.0004$ and $1.0005$. Thus a coefficient of one in (9) would fail.
* I tested 84 survival laws at four squared levels. The twelve-plane example uses eleven distinct levels $B_i=(10000+2i+(i\bmod2))/20000$ for $0\le i\le10$, repeating $B_5$ on the last plane. Its $\mathcal L$ lies between $3.64$ and $3.641$. Take $A=(1,3/4,2/3,11/20,B_4,B_5,1/2,2/5,3/10,1/5,1/10,B_5)$. Cycle through cosine-sine pairs $(4,3)/5,(3,4)/5,(7,24)/25,(12,5)/13$ on the first eleven planes and copy plane 5 on the last. At price one, 4096 assignments give eight minimizers and six cost pairs. The tied indices are $4,5,11$, including a repeated joint group. The face midpoint $(791669/812500,99759/130000)$ requires mixing. Charge indices 0 through 4 to the second task and add index 5 with probability $1669/3337$.
* For those modes use a $26\times27$ weight with $2I_{25}$ in the leading block and zeros elsewhere. Private widths are 12 and 13. Place the two active rows of each plane in a separate column, using directions $(1,0)$ and $(c_i,s_i)$ before alignment. Input rows through 25 are half the original targets and kernel rows are constant $17,-29$. For output rotation $L$ fixing the last two coordinates, the inner map has blocks $(L|_{25})^\top/2,32I_2$. The control integrates a common uniform threshold over the transformed fields, checking conditional means and losses for all eight minimizing assignments. The mixture costs 2755 bits.

The ratio is sufficient. A follow-up is whether the distant pivot margin can pay a larger variation while retaining the representative-row estimates. General weighted support, deterministic values between contacts and [the full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. The model leaves the real transforms uncharged and excludes overload.

## Replay

Python 3.11.15 reproduced both supplied transcripts and the independent controls. Run from the repository root with assertions enabled. The transcript comparisons should be silent.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/layer-partner
r=artifacts/tc-followup/reviews/all-levels
for p in "$d/weighted" "$d" "$r"
do
  shasum -a 256 -c "$p/inputs.sha256"
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
(cd "$d/weighted" && sed 's/  partner.md$/  original-partner.md/' initial-manifest.txt | shasum -a 256 -c -)
~~~
