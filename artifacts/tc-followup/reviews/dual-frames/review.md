# Audit of the tilted dual frames

**Supported with one correction to the example check.** This internal Codex AI review covers the [proof](../../axes/dual-frames/README.md) at SHA-256
`a7a5a17ee8f9dcf162ee4efd1709808fc86a1b92a1fdb2f8dd2c9020dcaa85c5`.
The [inputs](inputs.sha256) pin the source and the two earlier estimates used below. I reproduced the submitted transcript. Its second-axis norm calculation overstates a lower bound. The obstruction survives, as does the proof of $D(S)+D(T)\ge F(S,T)$ for all finite real ranks with ordinary cosines in $[0,3/5]\cup\{c,1\}$, where $0<\sqrt{1-c^2}\le10^{-4}$. The extra cosine may repeat.

## What the obstruction excludes

Fix the baseline in the note and give each subset of original and complementary pairs a fixed nonnegative coefficient on $\mathcal B(a,b)-a^\top b$. The coefficients must work for every axis. They may depend on the two angles. The following two test axes can belong to different bases. This leaves open coefficients chosen jointly for a given basis, other dual pairs and other baselines.

Write $(c,s)$ for the first pair, with $0<s\le5/13$, and $(d,r)=(3,4)/5$ for the second. On the first test axis use mass $1-w$ on the internal bisector and $w=(1-c)/(1+c)$ on $v_2^\perp$. In the order original then complementary on each plane the signed contributions are $(1,-w,0,w)$. The baseline exceeds the length sum by $\delta$ with
$$
\frac{\delta}{w}=\frac{s^2}{(1+\sqrt c)^2}+r-s-
  \frac{r^2}{\sqrt c+\sqrt{c+r^2w}} .
$$
Since $\sqrt c>.95$ and $c+r^2w\le1$, this lies between $r-5/13-r^2/1.9>1/16$ and $r-r^2/2=.48$. Only subsets $(1,0,j,1)$ with $j=0,1$ have trace above one. Each saves exactly $w$. Their total coefficient must exceed $1/16$. In the small-sine example the original threshold charge equals the integrated signed trace, both $1/4$. The tilt has $M\le-w$, so $.76M$ covers the gap.

Use masses $1-\epsilon,\epsilon$ on $u_1^\perp,u_2^\perp$ for the second test. All signed traces lie in $[0,1]$, so every correction is nonnegative. For the two necessary subsets,
$$
\|a\|^2=d\epsilon,\qquad
\|b\|^2=(1-\epsilon)s^2/c+(1+jr^2)\epsilon/d,\qquad a^\top b=\epsilon .
$$
Indeed $X_2=0$, $Y_2=r\sqrt\epsilon$, and the first complementary entry is $(dY_2-X_2)/(r\sqrt d)=\sqrt{d\epsilon}$. The [submitted check](../../axes/dual-frames/check.py) uses $\epsilon(1-\epsilon)s^2/(dc)$ for a lower bound on the squared norm product. At $\epsilon=10^{-24}$ this exceeds the actual product squared in both examples. The correction is less than $.45s\sqrt\epsilon$ there.

For a finite contradiction set $\sqrt\epsilon=s^2/100$. The product exceeds $.75s\sqrt\epsilon$ since $d(1-\epsilon)>.75^2$. The capped correction exceeds $.35s\sqrt\epsilon$ because $\epsilon\le .01s\sqrt\epsilon$. Yet the available slack is at most
$$
\sqrt{s^2+\epsilon}-s\le\epsilon/s=.01s\sqrt\epsilon .
$$
The two required coefficients already charge more. This also works with inactive extra planes by grouping subsets with the same selection on these two planes. It is a failure of this pointwise method. The [two-plane comparison](../row-cost/review.md) itself holds.

## The row proof

At any fixed threshold the old frames have cross-Gram identity. So do the new frames since the Gram numerator on the extra planes is $[c(1+k^2)-2k]I$, and the rest is an orthonormal basis of $H^\perp$. For either pair write $R_e=(ab^\top+ba^\top)/2$. Its positive part has rank at most one and trace $(\|a\|\|b\|+a^\top b)/2$. Project off its positive directions for the $j$ rows where this trace exceeds one. The remaining rows supply trace at least the frame dimension minus $j$ because $\sum R_e=I$. This proves the capped charge bound even for dependent directions. In particular $\sum M\ge0$ since $\sum Q$ counts the extra planes and $\sum(1-h)=\dim H^\perp$.

For the uncapped charge apply the squared norm bound with $A+B$, then $A/\sqrt k+\sqrt k B$ and its reversal, dividing by four. In the second combination the $Y$ coefficient cancels. The outside term is $(1+k)^2(1-h)/(4k)$. Also
$$
\frac{s/W-1}{s}\le \frac{2}{1+c-2s},\qquad
\frac{\|X+Y\|^2}{4}-Q
\le \left(\frac14+\frac{3}{2c(1+c)}\right)s^2h .
$$
These give the three bounds (1), including the factor $\gamma$ on the outside mass. A zero high-plane mass gives $M=0$. For $xy=0$ continuity applies directly to the unsplit charges. With $H$ present both images are nonzero and axes avoiding both kernels are dense.

I used the [checked scalar inequality](../flat-rows-check/review.md) at its old split on the low components. Its hypotheses on $x,y$ are just $0<x,y\le1$, so contributions to these lengths from $H$ are allowed. At the changed split $z\ge1.95$, $xy\ge.95$, the same one-task, common and $C\le\mu$ arguments apply. For $.23<C\le.6$,
$H_0-K_0/2\ge(1-.23/C)/2\ge0$.
If $UV<0$, the two square coefficients exceed $.45$, giving slack at least $1.195-\sqrt{1+.45^2}>0$. Otherwise completing the square leaves coefficient $(2-K_0z)/(4tz)$ on $(yU-xV)^2$. The remaining affine function of $UV$ is positive at zero by $.95^2/3.9>.23$. At $(1+C)/2$ use $(S_0+.23-1)/C\ge.03/.6>1/39\ge (2-z)/z$ and $z-1-C\le1-C$.

On $H$, the excess in the squared difference after grouping is exactly
$$
\|yX-xY\|^2/h-(ya-xb)^2=2tn .
$$
This gives (2) for repeated angles, with $0\le n\le1-c$ by the operator norm of the difference of the two principal frames. The squared term costs at most $zE/2$ before its coefficient. With $R=.25/c$, the remaining $E$ pays at least $.37(l-z)^2/z$. Using $2/[c(1+c)]-1\le3s^2/[c(1+c)^2]$, the total discarded cost is at most
$$
(1+.76\cdot1.02)s+
\left(\frac6{c(1+c)^2}+\frac R{2(1+c)}\right)s^2 < 2s .
$$
The quadratic $P$ has positive initial derivative, hence a minimum at an endpoint. The endpoint at zero uses $\mu\le .1z^2$. At $z\le1.95$ use $l\le2$, and at larger $z$ with $q\le.98$ use $l^2\le3s^2+3.92<1.99^2$. The [rational checks](check.py) verify all endpoint margins.

For $z\ge1.95$ and $q>.98$, the cap leaves $l-1-d$ plus $(\mu+.76+s-1)(q-1)$ and the loss at most $.126n$. The identity
$l^2-(1+d)^2=2n-c^2(q-1)^2$
gives at least $n/2-(q-1)^2/3$ for the first term. The switch from $.23$ to $.25$ at one pays $.0099|q-1|$, sufficient for $|q-1|\le.02$.

For $z\le.01$, $t+cD\ge0$ and $z^2\ge s^2h+2(t+cD)+.4m$. The integrated charge is at most $t$ by Cauchy–Schwarz since $\lambda_i/c_i\le1$. Thus $h\le1/4$ costs at most $.9z+5.75z^2$. For larger $h$ the integrated arithmetic-geometric mean at ratio $\rho$ has summands
$$
\frac{\lambda_i}{4c_i}(\rho X_i^2+Y_i^2/\rho+2X_iY_i).
$$
At $\rho=y/x$ the squares cost at most $t/2$ in total, the low cross terms at most $m/2$. At $\rho=\|Y\|/\|X\|\in[1/2,2]$ the high contribution is $(uv+D)/(8c)$ and all other terms cost at most $3(2m)/4$. The first estimate works at $u\le v/2$ since $u^2\le t/2$, the second elsewhere since $uv\le t$. This proves (3). Rationalizing $z-s\sqrt h$ pays $(t+cD+.2m)/z$. The remaining $s\sqrt h(1-\sqrt h)$ pays the outside term by $\sqrt h/(1+\sqrt h)\ge1/3$. The zero row has no active mass.

## Conditional support and limits

I used the [leading-line estimate](../leading-charge/review.md) with at most one larger entry per **whole** positive singular list, counting multiplicity. At positive price $\rho$, scale the second matrix in the entrywise excess. Whenever both threshold images are full the proved comparison applies. Above either base scale one image is empty or a line. Moving an uncapped line to a nearest axis and splitting the opposite frame at that axis pays the fold. A capped line already pays the maximum, and for two isolated lines move both. On orthogonal reducing planes each jointly active pair survives for length $\min(a_i,\rho b_i)$. A commuting remainder contributes only zero folds. This gives [support (P)](../../plans/weighted-planes.md), with zero price immediate.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md) the unpriced products have operator norm at most one. Integer entries and conditional product means imply $\mathbb E Z^2\ge|\mathbb E Z|$ entrywise, yielding the bound above the separate nuclear-minus-squared-Frobenius floors. The shared factor's image contains each active plane since both lines occur. Lift an adapted basis through that factor and scale its kernel basis for both private inputs. The resulting shared partial identity, isolated private columns and adjacent in-range rounding attain the vertices. Supplied real transforms are free. The scalar fields cost $2k(m+n_1+n_2)$ bits and one mode bit mixes neighboring vertices under an unconditional budget.

For the example take the shared factor $I_6$. Aligning the first line on a plane makes its column $(a,0)$ and the second $(bc,bs)$. Aligning the second gives $(ac,-as)$ and $(b,0)$. The [replay](check.txt) sums the rounding variances of all eight assignments. At price $4/3$ only the first plane aligns its first line. Repeating the tiny-angle plane at both scales $1/2$ adds $19999/400000001$ to the support, also checked directly. Can one control two distinct small sines in the grouped estimate? General spectra, deterministic interiors and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Replay

From the repository root with Python 3.11.15 and its standard library, the submitted transcripts and this independent check should match. The proof uses the analytic estimates above. The script checks rational envelopes, square root brackets, both obstruction rows and rounded examples.

~~~sh
set -e -o pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
x=artifacts/tc-followup
for p in axes/dual-frames axes/flat-rows reviews/flat-rows-check axes/polar-support reviews/leading-charge reviews/dual-frames
do
  d="$x/$p"
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
