# Predicting direction before the full winners are known

A miss at the cutoff can be harmless if the two gradients are close. Weighting each possible crossing by squared distance gives a prospective direction test. It uses one full query, visible gradients and length information. A shared class effect can bias every score. The test allows an unknown strength for that effect and arbitrary dependence between unprobed scores.

On a 64-row family the two top-16 sets **always differ**. The failure probability for centered cosine at least $4/5$ approaches $25/649$ and the bound approaches the same number. A neighboring family violates 5% if one drops the shared bias. One targeted probe handles both families with zero false approvals.

## What is observed

Fix a common orthogonal projection $P$. Pay for a nonzero query $q$, including $q_H=(I-P)q$. Observe each candidate's $v_i=Pg_i$ and initially assume its residual length $r_i=\|(I-P)g_i\|$ is given. Write $g_i=v_i+r_i u_i$ with a unit hidden direction whenever $r_i>0$. Assume positive full lengths $n_i=\|g_i\|$. Let $S$ be any proposed size-$k$ list determined by the observations, for instance by readout cosine with positive denominators. Resolve ties by a fixed priority. Let $F$ be the unobserved top $k$ by full cosine.

Condition on all information used for the decision, including the full query, the proposal, features, lengths and any probe transcript. The uncertainty is over hidden gradients in a model population. A fixed checkpoint and fully specified examples can make that uncertainty degenerate. No conclusion about randomizing a decision on each fixed panel follows.

For unprobed rows use
$$
 b_i=v_i^\top Pq/n_i,\qquad s_i=r_i\|q_H\|/n_i,\qquad
 U_i=u_i^\top q_H/\|q_H\|\quad\text{if }s_i>0.
$$
The ranking key is $b_i+s_i U_i$, omitting the common positive query denominator. If $s_i=0$ keep only $b_i$. For a probed row set $b_i$ to its exact full key and $s_i=0$. Exact repeats may share a probe. Keep every ID and its multiplicity in the sums below.

## A conditional score model

Allow additional latent variables. Conditional on them and on the observations assume, for each remaining active row,
$$
 \mathbb E U_i=t k_i,\qquad
 \operatorname{Var} U_i\le (1-t^2)/d,\qquad
 0\le t\le1,\qquad -1\le k_i\le1.                         \tag{1}
$$
Here $d>0$ is a proposed precision, $k_i$ is supplied from the observed features and $t$ can vary across panels or latent states. An example has one unit direction per answer class, hidden mean $t$ times that direction, and centered covariance bounded by $(1-t^2)I/d$. Then $k_i$ is the cosine of the class direction with the paid query's hidden direction. Using a label or a proxy feature to predict that cosine is an assumption to test. The hidden mean may also have an unknown orientation around the query. The [full vector model](moments.md) describes this geometry. Only the displayed scalar moments are used here.

For $i\in S$, $j\notin S$, put
$$
 \beta=b_i-b_j,\qquad \gamma=s_i k_i-s_j k_j,\qquad V=(s_i+s_j)^2 .
$$
Terms with $s=0$ contribute zero. Conditional Cauchy–Schwarz bounds the variance of the full gap by $(1-t^2)V/d$, even with arbitrary dependence. Under conditional zero covariance for a distinct pair use $V=s_i^2+s_j^2$. If $\beta>0$ and $\beta+\gamma>0$ the chance the outsider beats the insider is at most
$$
 p_{ij}=\frac{V}{V+d\{\beta^2-\min(\gamma,0)^2\}} .       \tag{2}
$$
Indeed the mean gap is $\beta+t\gamma$. Cantelli bounds the probability of a nonpositive gap. Maximizing $(1-t^2)/(\beta+t\gamma)^2$ gives $t=\max(0,-\gamma/\beta)$. The bound is uniform, so latent effects can be integrated out. Use one if the endpoint test fails. Always allow deterministic improvements, such as zero if $b_i-s_i>b_j+s_j$ or if a known tie favors $i$.

**A sharp scalar case.** Suppose a crossing is exactly $U_j\ge a$ with $0\le k_j<a<1$. Set $t=k_j/a$. The two values
$$
                 a,\quad \ell=(k_j^2-1/d)/a
$$
with probabilities giving mean $t k_j$ have variance $(1-t^2)/d$. If $\ell\ge-1$ this attains (2), with upper mass $1/[1+d(a^2-k_j^2)]$. For strict crossing take the upper value slightly higher and the lower value $t k_j-(1-t^2)/[d(\text{upper}-t k_j)]$. This proves sharpness in the limit. Any scalar in the support can be the projection of a unit vector in two hidden dimensions. The example below realizes a stronger vector covariance constraint too.

Dependence matters even with zero means. Take $d=20$, $s_i=s_j=1/2$, $\beta=4/5$ and $U_i=-X,U_j=X$. Let $X$ have mean zero on $81/100,-5/81$, giving variance $1/20$. The actual crossing probability $500/7061$ exceeds 5%. Assuming zero covariance would give $5/133$. Equation (2) gives $5/69$.

## From crossings to the unobserved direction

Use $N$ rows and $d_A=\sum_i(\mathbf1_{i\in A}-k/N)g_i$. Take $0\le\rho<1$, require $L=\|P d_S\|>0$ and put
$$
 C=(1-\rho^2)L^2,\qquad
 w_{ij}=\min\left(1,\frac{\|v_i-v_j\|^2+(r_i+r_j)^2}{C}\right).
$$
Any upper bound on the squared full distance may replace the numerator. Use zero for a known duplicate. Any positive certified lower bound on $\|d_S\|$ may replace $L$.

**Prospective bound.** Counting undefined angles as failures,
$$
 \Pr\{\text{failure for }d_S,d_F\mid\text{observations}\}
 \le \min\left(1,\sum_{i\in S,\ j\notin S}w_{ij}p_{ij}\right).       \tag{3}
$$
No conditioning on $F$ is required. In fact (3) works with any valid individual crossing probabilities.

To see this, if $x=d_S$ and $y=d_F$ fail, then $\|x-y\|^2\ge (1-\rho^2)\|x\|^2$. This follows from
$$
 \|x-y\|^2\ge(\|y\|-\rho\|x\|)^2+(1-\rho^2)\|x\|^2
$$
and also covers $y=0$. Thus $S\ne F$. Let $I=S\setminus F$, $O=F\setminus S$, $h=|I|=|O|>0$. Every one of the $h^2$ pairs in $I\times O$ crosses. Centering cancels in the difference and Cauchy–Schwarz gives
$$
 \|x-y\|^2=
 \left\|\frac1h\sum_{i\in I,\ j\in O}(g_i-g_j)\right\|^2
 \le\sum_{i\in I,\ j\in O}\|g_i-g_j\|^2 .
$$
On failure the weights of the crossing pairs therefore sum to at least one, even after capping each at one. Take conditional expectations. The argument keeps the same constant for any number of exchanges. To see why the distance cannot use just the head, consider two rows with identical heads and opposite hidden parts.

## One expensive exchange and one cheap exchange

Use the first two coordinates as visible, and a unit hidden vector $Q$. Pay for $q=e_1+Q$. For $0<h\le1/100$ use these rows, where $a$ is $4/5$ or $7/10$.

| Count | Gradient |
| ---: | --- |
| 15 | $e_1$ |
| 46 | $-e_1$ |
| 1 insider $I$ | $e_2+h^3 e_1$ |
| 1 outsider $O$ | $e_2+h^2 u_O$ |
| 1 outsider $R$ | $40(-a e_1+u_R)$ |

The head selects the 15 positives and $I$. In the full order the 15 positives always win since even the largest possible key of $R$ is $(1-a)/\sqrt{1+a^2}<1$. The negatives cannot enter. The remaining keys are
$$
 \frac{h^3}{\sqrt{1+h^6}},\quad
 \frac{h^2 U_O}{\sqrt{1+h^4}},\quad
 \frac{U_R-a}{\sqrt{1+a^2}} .
$$
The visible centered update is $(91/4+10a+3h^3/4)e_1+e_2/2$. Thus (3) is at most
$$
 \frac{h^4+h^6}{(1-\rho^2)L^2}
       +\frac1{1+d(a^2-1/4)}                               \tag{4}
$$
for $\rho=4/5$, $k_O=k_R=1/2$. The first term pays for a certain crossing of $O$ over $I$ in the law below. For the second, $R$ must have positive key to displace $I$, so apply (2) at the weaker threshold $U_R\ge a$.

**Realization with shared bias.** Set $d=64$, $t=1/(2a)$, $\mu=t/2$, $\sigma^2=(1-t^2)/d$. Take a shared fair sign times a fixed unit direction $B$ orthogonal to $Q$, denoting the result by $B'$. Both active rows have conditional mean
$$
 m=\mu Q+\sqrt{3}\mu B'.
$$
Give $O$ an independent centered unit innovation in $d$ coordinates perpendicular to $Q,B$, scaled by $\sqrt{1-t^2}$. Use uniform signed coordinate directions. This gives $U_O=\mu$. For $R$ draw $U_R$ with probabilities giving mean $\mu$ at the two values
$$
 H=a+h,\qquad T=\mu-\sigma^2/(H-\mu).
$$
Put
$$
 u_R=U_R Q+\sqrt{3}\mu B'+\sqrt{1-3\mu^2-U_R^2}\,Z
$$
with $Z$ uniform on signed coordinate directions in $d-1$ transverse dimensions, independent of the other draws. The square root exists since $0<T<\mu<H$ and $3\mu^2+(a+1/100)^2<1$ for both choices of $a$. This needs only $d+2$ hidden coordinates. The two laws have unit length. Conditional on $B'$, each covariance is $(1-t^2)/d$ times a rank-$d$ projection. For $R$ the transverse expected squared length is $1-4\mu^2-\sigma^2=(d-1)\sigma^2$. Both rows share a hidden direction even though their conditional noises are independent.

Here $O$ beats $I$ always. The high draw of $R$ beats both since $h/\sqrt{1+a^2}>h^2$, and the low draw has negative key. A swap for $O$ alone is safe by the distance bound. On a swap for $R$ the new visible sum is $(91/4-30a-h^3/4)e_1-e_2/2$. The hidden sums before and after are $-10u_R-h^2u_O/4$ and $30u_R-h^2u_O/4$. Their dot is at most $-300+5h^2+h^4/16$. Even at $a=7/10$ the visible dot is below $60$, so the full dot is negative. The failure probability is exactly
$$
             \frac{\sigma^2}{\sigma^2+(a+h-\mu)^2}.
$$
It tends to (4) as $h$ decreases to zero. Both the proposed and the full cutoff stay strict for every positive $h$.

| $a$ | Bound limit from (4) | Limit if one incorrectly uses $k_R=0$ |
| --- | ---: | ---: |
| $4/5$ | $25/649$ | $25/1049$ |
| $7/10$ | $25/409$ | $25/809$ |

At $h=1/1000$ the first family passes 5%. The second family fails this budget while the zero-bias calculation would approve. A **one-probe** rule on either family can inspect $R$ first and approve only if its key is nonpositive. Then at most the cheap exchange is possible even under arbitrary hidden orientations. This gives zero false approvals and refuses exactly the high draws above.

## A sharp integer boundary with only upper radii

Keep $h=1/1000$ and the first family's visible rows, including $v_R=-32e_1$. Supply only the following upper bounds on the residual lengths. They allow nonzero residuals at every row.

| Rows | Maximum residual length |
| --- | --- |
| The 15 positives and 46 negatives | $1/8$ |
| $I$ | $h^4$ |
| $O$ | $2h^2$ |
| $R$ | $M$ |

Assume (1) for $R$ when active, including conditioning on the true lengths, with $k_R\le1/2$, $d=64$. No score model is needed for the other rows. The largest integer $M$ giving at most 5% direction risk for **every** law under these promises is **43**.

At $M=43$ the 15 positives have keys at least $7/\sqrt{65}$. The key of $R$ is at most $11/\sqrt{32^2+43^2}$ and those of $I,O$ are smaller than $1/100$. The negatives have negative keys and $I$ has positive key. A swap for $O$ alone is safe since $h^6+(h^4+2h^2)^2<C$. Thus failure requires a positive key for $R$, hence $U_R>32/43$. Its probability is at most
$$
        \frac1{1+64[(32/43)^2-1/4]}=\frac{1849}{37801}<0.05.
$$
At $M=44$ use the earlier realization, replacing $40$ by $44$ in the gradient of $R$ and choosing $a=8/11$. This preserves the visible data. The same two draws work since $3\mu^2+(a+h)^2<1$. The high draw wins, the new visible first coordinate is $91/4-24-h^3/4<0$ and the hidden dot is at most $-363+11h^2/2+h^4/16<0$. The failure probability is $255234375/4835275351>0.05$. This law fits every larger radius envelope too.

## What has to be paid and tested

* **Observations.** The test reads the full query, all visible gradients, the length information, the supplied features behind $k_i$ and any evidence used to set $d$. It needs $k(N-k)$ pairs, 768 here. For visible width $p$ the visible distances cost $O(pk(N-k))$ arithmetic directly, or constant work per pair given their Gram. Obtaining that Gram costs work. Forming or applying a selected update is separate.
* **Intervals.** Certified length intervals suffice. Assume (1) also given the true lengths, and use valid lower bounds $B_0,B_1$ on the mean gap at $t=0,1$, for all possible lengths and features. Interpolation gives the lower line $B_0+t(B_1-B_0)$. Use these as the endpoints in (2), upper bounds on $s_i,s_j$ for $V$, and upper residual lengths for the distances. For example enclose $r_i=\sqrt{n_i^2-\|v_i\|^2}$ and both endpoint keys by interval arithmetic with positive denominators. A point estimate without coverage cannot substitute. Charge the source and validation of these bounds.
* **Paid pilots.** One may inspect up to 32 full candidate gradients adaptively and then use (3), with every probed key exact. This requires (1) for the remaining rows conditional on the stopped transcript. Conditional independence by distinct class given the initial observations and latent effects suffices if probing reveals only the selected classes, with independent decision coins. Summing over stopped transcripts then preserves the risk among approvals whenever each approving transcript has bound at most the budget. Without persistence a probe can reveal an unobserved shock. For example take $U_1=U_2$ equal to $+1,-1$ with probability $1/(2d)$ each and zero otherwise, $d\ge1$. Their individual initial variances are $1/d$. Seeing $U_1=1$ forces $U_2=1$.
* **Counts.** With suitable length information already paid, $b$ probes leave $64-b$ full candidate gradients unevaluated on approval. A fallback can reuse the probes and finish all 64. If all lengths came from a new full pass, the first request already spent 64 evaluations. Reuse across later queries requires a stable checkpoint and a comparison with a direct method allowed the same cache. These counts give no timing claim.
* **Falsification.** In a prechosen sample of active classes with zero conditional cross covariances, choose nonzero weights $z$ from the initial observations with $\sum_i z_i k_i=0$. Then $\sqrt d\sum_i z_iU_i/\|z\|$ has mean zero and variance at most one even after averaging over the latent states. A prechosen positive tail at $x$ has probability at most $1/(1+x^2)$ by Cantelli. This uses one observed score per sampled class. With arbitrary dependence use $\|z\|_1$ in the denominator. A small tail challenges the assumptions. Passing this check alone provides no calibration guarantee. The [kernel diagnostic](moments.md) tests all residual pairs at additional cost.

The follow-up question is whether a query-dependent predictor of the class cosines and a lower bound on the precision survive a fresh, paid trial on hard panels. The [individual score criterion for T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic cutoff decisions. A distributional direction bound leaves that question open.

[Exact checks](check.py) · [Output](check.txt) · [Pinned inputs](inputs.sha256) · [Replay](commands.sh)
