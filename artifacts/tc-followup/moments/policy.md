# From estimating a price to installing a feasible encoder

Keep the [bounded shared-bit problem and its exact calibration oracle](calibration.md). Suppose the calibration output must actually **encode**. For every feasible second budget the output specifies fixed books and a policy using the permitted observations and independent coins. Require the policy to meet that budget on the true law for every law in the class. Define regret as its expected first loss minus the least expected first loss on that law at that budget. We minimize **worst regret** over laws and budgets by spending at most $m$ deterministic adaptive single-draw expectation queries before seeing the requested budget.

The normalized magnitude is $x\in[0,1]$, the probability of reversal is $p(x)$ and $K$ is a fixed Lipschitz bound in $x$. Unless stated, there is no regularity assumption.

| Encoder | Minimax regret |
|---|---:|
| Joint | $\Theta((m+1)^{-2})$ |
| Separate | **$127/512$ for every finite $m\ge0$** |
| Separate with $K>2$ | $\Theta_K((m+1)^{-1})$ |
| Separate with $K\le2$ | **Zero without any queries** |

For the same separate classes the **estimation** errors are $127/1024$, order $1/(m+1)$ for fixed $K>2$, and zero after one query for $K\le2$. The uncertainty in the unrestricted class doubles in going from absolute price error to excess loss of an actual feasible policy.

Two facts matter for the lower bounds. First, a query is affine in $p$ since the draw is an affine mixture of the two conditional sign laws. Second, after a transcript and a budget are fixed, **the expected losses of the policy returned on that transcript are also affine in $p$**. This holds even if its decisions depend nonlinearly on its observations and coins. All indistinguishable laws below share a transcript by induction over adaptive queries. The arguments allow source-independent randomization at the selector. We do not extend the claim to randomized query choice.

Write $\ell=7/8,\ L=1/8,\ q=1/16,\ Z=\ell+Lx$. Use the excesses relative to $d_1=\mathbb E(1-Z)^2$ and $d_2=\mathbb E(1-Z^2)^2$, and $b=B-d_2\ge0$. The [all-budget solution](calibration.md#exact-curve-when-the-law-is-known) compares all book choices.

## Separate, with arbitrary reversal probabilities

Here is a zero-query encoder. Install $U\in\{-1,1\}$ and $V=W=1$. Set $u=1-2Lq$ and $f=(Z-u)_+/(2Z)$. If $b\ge b_*=4\mathbb E[Z^2 f]$, flip $R$ with probability $f$. Otherwise always send $R$. This is a fixed switching rule on the magnitude alone. Its cost threshold is known from the public marginal. In particular,
$$
 b_*=2\mathbb E[Z(Z-u)_+]\le8q^2 L .
$$
For $b<b_*$ the largest gain over never switching is at most $b/\ell$ by the separate table, less than $M=4q(1-Lq)=127/512$. For larger budgets the rule has first excess
$$
  4\mathbb E[Z f]+4\mathbb E[Z(1-2f)p]
  \ \le\ 2\mathbb E[(Z-u)_+]+4u q=M .
$$
Since the optimum excess is nonnegative this proves the upper bound.

For the converse start with $p_0=1/2$ on the upper interval $x\ge1-2q$ and zero elsewhere. At $B=1$ the optimal excess is $M$, so the returned policy has excess at least $M$. Divide the upper interval into $n$ equal cells and find a vertex of the box of probabilities keeping all query replies, the mass $q$ **and the returned policy's expected first loss** fixed. There are at most $m+2$ fractional cells, by the same two-sided perturbation argument as in [the price bound](calibration.md#why-unlimited-finite-calibration-can-fail). The exact optimum drops to at most $4q(m+2)/n$ in excess since the law is deterministic outside those cells and all profitable switches fit at this budget. The returned policy must still be feasible there, and its excess remains at least $M$. Let $n$ tend to infinity. This proves sharpness even for a single specified budget.

## Separate, with regular reversal probabilities

If $K\le2$, a value $p(x_0)>1/2$ would force the integral above $q$. Indeed for $0\le y\le1/2$ the set $\{x:p(x)>y\}$ has length at least $(1/2-y)/2$, with strict surplus on a positive interval of levels, by the slope bound even at an endpoint. Integration gives more than $1/16$. Thus $p\le1/2$ and sending $R$ is already optimal. The price itself requires only $C=4\mathbb E[Zp]$. At $K=2$ the endpoint ramp $(1/2-2x)_+$ reaches equality.

For any fixed $K>2$, use the same two totals per bin as in the [rate proof](calibration.md#just-two-totals-per-bin). Those policies are feasible and give the stated upper bounds on regret and estimation error. To see the necessity, put
$$
       a=2q-1/(4K)>0.
$$
Start at $p_0=1/2$ on $[0,a]$, then decrease with slope $-K$ to zero and stay there. The resulting mass is $q$. Split the plateau into $n=2(m+2)$ equal cells. On each cell put a nonnegative tent of unit slopes and area $a^2/(4n^2)$. As in the [separate lower bound](calibration.md#why-the-two-rates-cannot-be-improved), choose a vertex of coefficients in $[-1,1]^n$ preserving the replies, $q$ and $C$. At least $n/2$ coefficients have magnitude one. Let $v$ be this signed combination of tents. Both $p_\pm=p_0\pm v$ are $K$-Lipschitz and remain in the class.

At $B=1$ the optimal first excess at $p_0$ is $C$. The **average** of the optimal excesses at $p_\pm$ is
$$
        C-4\mathbb E[Z|v|]\le C-\ell a^2/(2n).
$$
At least one price differs from the base by that much, proving the estimation lower bound up to a factor two. The policy returned on all three laws has average excess at the endpoints equal to its base excess, at least $C$. Thus at least one endpoint forces regret at least $\ell a^2/(2n)$.

## Joint, with arbitrary reversal probabilities

The [binned policies](calibration.md#just-two-totals-per-bin) give the upper bound. A price gap alone would be insufficient for a regret lower bound since the sender sees the actual sign. Instead we force two different optimal switching thresholds at a *common* budget.

Start with $p_0=q$ everywhere and split $[0,1]$ into $n=m+1$ equal cells. Write $t\in[-1,1]$ for the affine coordinate inside each. Take
$$
        W(t)=(5t^3-3t)/2,\qquad v=q\theta_i W(t)
$$
in cell $i$. This polynomial has absolute value at most one and integrates to zero against $1,t,t^2$. A nonzero vector $\theta$ preserves all $m$ query expectations by a homogeneous linear system. Normalize to $\max|\theta_i|=1$. The two laws $p_\pm=q\pm v$ have the correct mass, give the same transcript and lie between zero and $2q$.

Choose a cell with $|\theta_i|=1$. Let $u$ be its midpoint magnitude, $h=L/(2n)$ and $\lambda_0=1/u$. The function
$$
 H_p(\lambda)=4\mathbb E[p\min(Z,\lambda Z^2)]
$$
has derivative $4\mathbb E[pZ^2\mathbf1_{\lambda Z<1}]$ because the marginal has no atoms. Set the common second excess budget to $b=H'_{p_0}(\lambda_0)$. Then $P_{p_0}(b)=H_{p_0}(\lambda_0)-\lambda_0 b$ by (1) of the price note. The derivatives at $\lambda_0$ for the two other laws are $b\pm d$ in some order, with
$$
        d=\frac{2q}{n}\left(\frac{u^2}{8}-\frac{h^2}{24}\right)
            \ge \frac{q}{6n}.
$$
Only the left half of the chosen cell contributes to the change, since all whole cells cancel. The integrals of $W,tW,t^2W$ on $[-1,0]$ are $1/8,0,-1/24$.

For either endpoint law, $H'_p$ is Lipschitz with constant $A=8q/L$. Indeed the cutoff $\min(1,\max(\ell,1/\lambda))$ is 1-Lipschitz with value one at zero and the density in magnitude coordinates is bounded by $2q/L$ after weighting by $p$. Move from $\lambda_0$ by $d/A$ in the direction of the derivative of $H_p-\lambda b$. This stays nonnegative since $d\le4q$ and $\lambda_0\ge1$. Integrating the derivative proves
$$
         P_p(b)\ge H_p(\lambda_0)-\lambda_0 b+d^2/(2A).
$$
The right sides average to $P_{p_0}(b)+d^2/(2A)$. A policy with the common transcript must be feasible at both endpoint laws, hence its **base** excess equals their average excess and is at least as large as this average of their optima. Its base regret is at least $qL/(576 n^2)$. This establishes the rate.

## What is charged

The two-total procedures and their complexity are in the [calibration note](calibration.md). The zero-query separate rule needs the fixed law of $Z$ and $q$, one comparison to $b_*$ per budget, and a scalar coin whose probability is a known function of $|X|$. The encoder can be chosen before either private factor arrives. Exact real arithmetic and the availability of private coins belong to this model. These results price the loss caused by missing distributional information. They give no measured inference speedup.

[Checks](policy.py) · [Transcript](policy.txt)
