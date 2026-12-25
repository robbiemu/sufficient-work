# Two Gaussian products with one message for the shared factor

This addresses one distributional version of [Open Problem 4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It gives a finite-dimensional description of the whole limiting error region at any three finite rates. It applies to full matrix products as well as scalar outputs. [Ordinary multiplication](gaussian-reuse.md) has a reduction to two active modes. [Two directions](gaussian-angles.md) gives a closed minimax formula at every angle.

## What the bit count covers

In one sample take independent standard real Gaussian vectors $X,Y_1,Y_2$ of dimensions $p,q_1,q_2$. Fix public real matrices $M_t$ of size $p\times q_t$. The tasks are to estimate $Z_t=X^\top M_tY_t$ for $t=1,2$. An encoder for each source sees only its own block of $n$ independent samples. It sends at most $\lfloor nR\rfloor$, $\lfloor nS_1\rfloor$, or $\lfloor nS_2\rfloor$ bits respectively in a fixed-length field. There is one shared $X$ message. No encoder receives feedback or another message. The decoder may see all three messages and use any estimates. The losses are
$$
 D_{t,n}=\frac1n\sum_{i=1}^n\mathbb E(Z_{ti}-\widehat Z_{ti})^2 .
$$

All codebooks, transforms and schedules are fixed before the data and known to the relevant parties. They have no description cost here. Arbitrary random seeds independent of the sources are allowed, including public randomness. Every data-dependent scale, transform choice or other piece of decoder information must fit its sender's field. No free observation of an input is allowed. Rates are nonnegative and finite. The target pair $D_t$ requires $\limsup_n D_{t,n}\le D_t$ for both tasks.

## The region

A mode consists of three symmetric matrices $A,B_1,B_2$ in the respective source dimensions. Each satisfies $0\preceq C\prec I$. Define its rate and the task gains by
$$
 \rho(C)=-\tfrac12\log_2\det(I-C),\qquad
 g_t=\operatorname{tr}(A M_t B_t M_t^\top),\qquad V_t=\|M_t\|_F^2 .
$$

**Theorem.** A pair is attainable exactly when a mixture of at most six modes satisfies
$$
 \mathbb E\rho(A)\le R,\quad
 \mathbb E\rho(B_t)\le S_t,\quad
 V_t-\mathbb E g_t\le D_t\quad(t=1,2).
 \tag{1}
$$
The expectations in (1) use the same mixture. In particular, minimizing the first loss at a bound on the second uses a single shared $A$ in each mode. The converse holds for each block length. The construction uses deterministic codes and multiplies the same decoded $X$ into both products. It attains the stated limits as $n$ grows.

This also holds for a finite list of outputs per task with total squared error. Replace $M_t$ by its list $M_{tj}$ and sum $V_t$ and $g_t$ over $j$ using unchanged mode matrices. The proof below applies component by component.

### Converse

Reveal all seeds to the decoder, which can only help. Fix the revealed seeds. Write $J$ for a message, $\mu_i=\mathbb E[X_i\mid J]$ for its posterior mean when encoding $X$, and $A_i=\mathbb E[\mu_i\mu_i^\top]$. Then $I-A_i$ is the mean residual covariance. It is positive definite because a nonzero Gaussian projection cannot be determined by a finite message. Define $B_{ti}$ and $\nu_{ti}$ analogously for $Y_t$.

The three source blocks remain independent conditional on the separate messages and the seeds. Thus the optimal estimator is $\mu_i^\top M_t\nu_{ti}$. Before conditioning on the messages, the two posterior means are independent for the fixed seeds. The variance explained by the estimator is precisely $\operatorname{tr}(A_i M_t B_{ti}M_t^\top)$. Its orthogonal residual has mean square $V_t$ minus that gain.

For clarity, the bit bound in this step needs no assumption of independence across sites after encoding. Differential entropy in bits satisfies $h(X^n\mid J)=h(X^n)-H(J)$ because $J$ is now deterministic given $X^n$. For each message compare its conditional density with the product of Gaussian densities having means $\mu_i$ and covariances $I-A_i$. Evaluate the negative log of this comparison density under the true conditional law. Its expectation upper bounds conditional entropy by nonnegativity of relative entropy, which follows from $\ln z\le z-1$. Averaged over messages, the quadratic terms each have expected value $p$ before the factor $1/2$. Hence
$$
 h(X^n\mid J)\le\frac12\sum_{i=1}^n
 \log_2\big((2\pi e)^p\det(I-A_i)\big),\qquad
 \sum_i\rho(A_i)\le H(J)\le\lfloor nR\rfloor .
$$
Apply the same argument to both private messages. Choose a uniform sample index and average over the seeds to obtain (1).

There are five real coordinates, the three rates and the two gains. At fixed $n$ each individual rate is bounded by its block budget, so the mode images can be restricted to a compact set. The mean is a limit of finite convex combinations. In any combination of more than six points the vectors augmented by a last coordinate 1 are linearly dependent. Moving the weights along this dependence to the first zero removes a point without changing the mean. Compactness then gives a representation by at most six points even for the limit. For varying $n$, take a convergent subsequence of the weights and matrices, initially allowing $C\preceq I$. Positive limiting weights force bounded rates and hence $C\prec I$. Terms of vanishing weight contribute no limiting gain and may be discarded, since costs are nonnegative. This proves the limiting converse and also attainment of boundary optima in (1).

### Scalar codes with no free overload field

Put $b(r)=1-2^{-2r}$ and $f(c)=-\tfrac12\log_2(1-c)$. For a block of $m$ independent scalar standard Gaussians and rate $r$, we construct a code whose posterior means have second moments $c_i$ satisfying
$$
 \frac1m\sum_i(c_i-b(r))^2\longrightarrow 0 .
 \tag{2}
$$
Rate zero uses just zero. At positive rate set $c=b(r)$. For sufficiently large $m$, reserve one word for zero and draw $2^{\lfloor mr\rfloor}-1$ independent uniform directions on the sphere, each scaled to norm $\sqrt{mc}$. Send the zero word if the input norm divided by $\sqrt m$ is outside $[1-m^{-1/4},1+m^{-1/4}]$. Otherwise send a nearest spherical word, with fixed tie breaking.

For any fixed $0<\alpha<\beta<\sqrt c$, the probability that one unscaled direction has inner product at least $\alpha$ with a prescribed unit vector is at least
$$
 \tfrac12(\beta-\alpha)(1-\beta^2)^{(m-3)/2}\qquad(m\ge3).
$$
Indeed, the density of the first coordinate $z$ is proportional to $(1-z^2)^{(m-3)/2}$. The cross section has radius $\sqrt{1-z^2}$ and surface exponent $m-2$, with arclength factor $1/\sqrt{1-z^2}$. The normalization integral is at most 2. Since $2^r\sqrt{1-\beta^2}>1$, the probability that all words miss tends to zero.

On the shell a hit costs at most $1+c-2\alpha\sqrt c+o(1)$ per coordinate. A miss costs a bounded amount there. Outside the shell, the expected contribution of the zero fallback tends to zero by Cauchy–Schwarz, since squared norm divided by $m$ has mean 1 and variance $2/m$. Letting $\alpha$ increase to $\sqrt c$ shows that the ensemble mean has limiting upper bound $1-c$. At each length choose a deterministic book with error at most the ensemble mean, then use the population conditional means in its fixed decoder table. This can only lower the error. The overload cell still decodes to zero by symmetry.

The posterior error is $1-\overline c$ where $\overline c=m^{-1}\sum_i c_i$. The converse gives $\overline{f(c_i)}\le r=f(c)$. Since $f''(z)\ge 1/(2\ln 2)$, a tangent bound gives
$$
 0\le\frac{\overline{(c_i-c)^2}}{4\ln 2}
 \le f'(c)(c-\overline c)\longrightarrow 0 .
$$
This proves (2). Merely matching an average scalar error without controlling its variation across sites would leave a gap when the two posterior moments are multiplied.

### Assembly

Diagonalize each prescribed $C$ in its own public orthonormal basis. For each eigenvalue $c$ encode that component across the mode's sites at rate $f(c)$ using the preceding codes. The components are independent, so the captured posterior covariance is diagonal in that basis at each site. Equation (2) implies convergence in mean squared Frobenius distance to $C$ across sites. The gains in (1) are continuous multilinear expressions on bounded matrices, so their site averages converge to the requested gains for both tasks.

Assign $\lfloor n\theta\rfloor$ sites to each mode of weight $\theta$, filling any leftover sites with zeros. The separate integer field lengths add to at most the corresponding floored block budgets. The schedule uses no mode bits. This proves the construction.

## Full Gaussian matrix products

Let $G$ have $m$ independent standard Gaussian rows of length $p$ and $F_t$ have $k_t$ independent standard Gaussian columns of length $q_t$, all factors independent. One sample now asks for both matrices $G M_t F_t$. Use the expected squared Frobenius error divided by $m k_t$ and rates $R_G,R_{F_t}$ per sample. Then (1) applies exactly with
$$
 R=R_G/m,\qquad S_t=R_{F_t}/k_t .
 \tag{3}
$$
The single shared encoder may process the full $G$ block, even mixing rows arbitrarily.

To see this, vectorize by rows on the left and by columns on the right and apply the list version of the theorem. In a mode let $A$ average the $m$ diagonal row blocks of the large captured covariance $C_G$. Similarly let $B_t$ average the $k_t$ diagonal column blocks of $C_{F_t}$. The normalized gain is $\operatorname{tr}(A M_t B_t M_t^\top)$ by summing all output entries. Work in the same eigenbasis of $A$ within every row. Hadamard's inequality on $I-C_G$ and Jensen's inequality on $f$ over rows give $\rho(C_G)\ge m\rho(A)$. The private bounds follow identically. Conversely, repeat $A$ on a block diagonal $m$ times and each $B_t$ on a block diagonal $k_t$ times. This gives equality throughout. In particular (3) accounts for the shared message only once.

## Scope

These limits concern repeated independent draws and expected loss. The converse allows arbitrary separate fixed-length vector codes. The construction chooses its books and its radial overload rule. It does not impose a prescribed scalar clipping rule, require product unbiasedness, or charge computation and fixed public table size. No finite-block equality or deterministic worst-case guarantee follows. A shared matrix kept forever while new requests arrive has different source and rate accounting. See [the companion on prescribed joint rounding](shared-correlated.md) for another regime.

A next question is how fast the product frontier can be approached at finite block length if public table size is also limited. The present sphere construction need not be a practical algorithm.
