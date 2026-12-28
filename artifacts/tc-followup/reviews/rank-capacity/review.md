# Independent check of the rank bound for averaged products

**Supported per known pair and budget.** This internal Codex audit checks [the extension](../shared-capacity/ranks.md) at `6764ce761261` against [the contract](../../axes/averaged.md#contract), [the price](../../axes/averaged-prices.md) and [the factor test](../../axes/averaged-width.md). [Full input digests](inputs.sha256) fix the revisions.

## Statement checked

Use $C_i=AB_i$ of size $m\times n_i$, $\|C_i\|_{\rm op}\le1$, $n=n_1+n_2$. Allow dependent in-range ternary adjacent draws with correct scalar means per mode, one shared rounded weight and restored means $C_i$ averaged across modes. Use ranks $a,b,r,q_i$ of $A,[B_1\ B_2],[C_1\ C_2],C_i$ respectively and the intersection parameter $\gamma$ of [the factor test](../../axes/averaged-width.md#a-check-on-the-original-factors). Set $s=q_1+q_2$, $q=\max q_i$ and
$$
R=\min(m,q+\lfloor(\sqrt q+\sqrt{rs})^2\rfloor),\quad
H'=\lfloor(3+\sqrt{Rq})/2\rfloor,\quad Q'=\lceil(2+\sqrt{Rq})/\gamma\rceil,
\quad U_i=\min(H'mn_i,\lfloor q_i(1+\sqrt R)^2\rfloor).
$$
At $k\ge a+b+2r+2Q'\sum_i U_i$, a second budget $d$ is feasible exactly when $d\ge N_2=\|C_2\|_*-\|C_2\|_F^2$. At each feasible budget the bounded integer hull gives the exact first distortion minimum. At most $\min(mn+2,4(rs+2))$ modes suffice. Pay $2k(m+n)$ scalar bits including padding plus the ceiling of the base-two logarithm of the installed mode count. The real table is free and may depend on the budget. Dropping the ambient caps gives a uniform sufficient width at fixed ranks and a positive lower bound on $\gamma$.

## Proof audit

For positive weights the dual [(30)](../../axes/averaged-prices.md#why-the-finite-cut-loses-nothing) tends to $-\infty$ as $\|P\|_F$ grows. Reflection averaging preserves global maximality and gives support on $I=\operatorname{im}C$ and $J_i=\operatorname{row}C_i$. If the means lay outside the active hull a strict separator divided blockwise by $2w_i$ would increase every active affine function. Local finiteness of nearest integer arrays and compactness of the axes make this a strict improvement of the minimum, including at ties.

Write $E_i=\|P_i-W_i\|_F$ for the active residual. Rotating private columns alone gives $4E_i^2\le mq_i$. Joint row compression then comparison with a rounded candidate gives $4E_h^2\le rs$ for the heavier task. The active mixture gives the same norm estimate for $P_h-C_h$. Thus every active heavy integer has at most $\lfloor(\sqrt q+\sqrt{rs})^2\rfloor$ occupied rows. Fix these rows pointwise. On their complement rotate the restricted light dual into at most $q_l$ rows. The heavy residual norm stays fixed. Comparing with rounded light entries in $R$ rows and $q_l$ columns cancels the heavy term exactly, even at arbitrarily small positive light weight. This comparison allows any heavy integer. The replay rotates sixteen equal tail coordinates into one, moving the heavy tail from entries $3/16$ to a single $3/4$. Frozen zeros cease to be nearest. The light squared residual drops from $25/8$ to $1/8$, ruling out activity of this trial pair.

Consequently $4E_i^2\le Rq_i$ for both tasks since the uncapped $R$ is at least $rs$ and a zero-rank task has zero dual and integer. Applying the mixture again gives $\|P_i\|_{\rm op}\le1+\sqrt{Rq}/2$ and $\|Z_i\|_{1,e}\le\|Z_i\|_F^2\le q_i(1+\sqrt R)^2$. Nearest rounding gives $H'\le H$ from the original cut and both occupied axis projections at least $1/(2+\sqrt{Rq})$.

The intersection defining $\gamma$ contains $\operatorname{row}C$. If a private $u\in J_i$ embedded in its block projects to zero, then $C_i u=0$, forcing $u=0$. This gives positivity on every nonempty unit sphere. Projection kills the private component orthogonal to $J_i$, leaving projected length at least $\gamma/(2+\sqrt{Rq})$. Thus both [signed unit](../../axes/averaged-width.md#realizing-one-mode) tests pass with $Q'\ge2$. The center and completion slots cost $4r+(a-r)+(b-r)$ and give the required [gauge spaces](../../axes/finite-width.md#realizing-the-answer). All-zero products need one mode since $\operatorname{im}B\subseteq\ker A$ gives $a+b\le k$.

These closed tests leave a compact loss slice at the two means matching all positive weighted minima. Any unrestricted loss outside its upward closure would admit strict separation with nonnegative weights, still strict after positive perturbation by compactness. The integer nuclear inequality gives $N_2$ and singular axes attain it in the unrestricted slice. This covers the endpoints without requiring finite supporting slopes.

## Search and modes

Relabel occupied integer rows jointly and columns privately first. Put $t=\min(m,U_1+U_2)$ and $t_i=\min(n_i,U_i)$. Search $t\times t_i$ integer arrays and orthonormal lists of $t,t_i$ axes in dimensions $r+\min(m-r,t)$ and $q_i+\min(n_i-q_i,t_i)$. The off-target parts span at most the list lengths, so one isometry per list suffices. Complete axes after selection. This bounds both the integer enumeration and the number of real variables by ranks. Exact algebraic search still requires input processing, and installing gauges and applying transforms still depend on ambient sizes.

Use projected contributions for means and **full** integer squared norms for costs. Independent signs on $I^\perp$ and jointly on both $J_i^\perp$ lift each term to four modes with the projected mean. A single shared sign can retain a nonzero complement-to-complement block. Preserving normalization, $rs$ mean entries and task two's second moment leaves a dependence above $rs+2$ terms. Choose its sign to avoid increasing task one's cost and stop at the first zero mass. Repeat after lifting with $mn$ entries if the ambient mode cap is smaller.

## Finite checks and limits

[The replay](check.py) uses a shared rank-one factor with targets $9e_1e_1^\top/25,-12e_1e_1^\top/25$ and $\gamma=3/5$. It checks all scalar marginals and deterministic block products for a four-sign example using 36 slots before padding. In rotated coordinates take factors $fe_1^\top,e_1d^\top$ and centers $f\lambda^\top,\mu d^\top$. The check $\lambda^\top\mu=1$ permits a gauge with first row $\lambda^\top$ and remaining rows a basis annihilating $\mu$. This example checks feasibility. The separate zero-budget example has optimum $2/5$ since a norm-one integer second product fixes the common line and the first product's squared lengths along and across it are integers. Jensen gives $3/5+4/5-1$, attained by two Bernoulli coordinates at width two.

This covers a sufficient-width correlated regime of [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Minimal width, paid table design, clipping and general codebooks remain open here. A follow-up is whether the factor four in the mode count can be reduced at optimum.

Run from the repository root with Python 3.11.15 and the standard library. No seed is needed. Compare [the transcript](check.txt).

~~~sh
D=artifacts/tc-followup/reviews/rank-capacity
shasum -a 256 -c "$D/inputs.sha256"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$D/check.py" | diff -u "$D/check.txt" -
~~~
