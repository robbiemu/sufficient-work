# A sharp two-product law for a one-bit shared row

This result concerns the **expected distortion of a source**, even at a single draw of the matrices. The two encoders need not know the other factor's realization. A common calibrated projection is the optimal way to use each shared bit. The scalar constants measure what the finite private grids can retain. The tradeoff between products depends on the **relative axes** of two information matrices. Every budget has a matching lower bound and a deterministic construction, even if randomization is offered to the encoders.

The separate-description question is related to [Ordentlich and Polyanskiy](https://arxiv.org/abs/2410.13780). They study a bits-per-entry model for a product of separately compressed matrices, including a Gaussian converse. Here one bit is allowed per shared row, each private column has its own bit field, and the same shared messages must serve **two** anisotropic product distributions. This is a restricted source-model answer to [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). The [tiled W4A8 trial](../solver.md) is an instance-wise calculation under different rules.

## Rate and information

Let the $m$ rows of $W$ be independent copies of $w^\top$, with $w\sim N(0,\Gamma)$ in $\mathbb R^k$, $\Gamma$ positive definite. The $j$th column of $X_t$ is $y_{tj}\sim N(\mu_{tj},\Sigma_{tj})$, $t=1,2$. The columns are mutually independent and independent of $W$. Their covariances may be singular. The public model specifies these parameters, the bit lengths, the budget and the encoding rules **before** observing the draw. The error $D_t$ is the expected squared Frobenius loss on $WX_t$, divided by $m$.

* One shared encoder per row sees that row and sends one bit. Each private encoder sees only its own column and sends $b_{tj}\ge0$ bits. The decoder may combine all words by any rule. The converse still holds if the row bits are additionally visible at every private encoder. Achievability needs no such communication.
* Charge $m+\sum_{t,j} b_{tj}$ fixed bits. Randomness independent of the data may be shared. The real parameters of a fixed source code are public, since they do not depend on a realized sample. A decoder that must learn the fitted law, the chosen budget or a sample-dependent transform needs a separate transmission model. Nothing in the proof permits a free sample-dependent scale.
* In the all-binary case the encoder is literally a sign test in a specified direction. Reconstruction uses two fixed centroids. All input magnitudes, including the tails, map to these two words. No residual, escape symbol, overload description or product-unbiasedness constraint is used. The proof optimizes over all binary partitions. The one-bit-per-vector rule is restrictive. A joint word across rows or a private encoder seeing other columns lies outside the class.

For a standard scalar normal $Z$ write $\eta_b=1-\min\mathbb E (Z-\widehat Z)^2$ over scalar codes with at most $2^b$ values. In particular $\eta_0=0$ and $\alpha=\eta_1=2/\pi$. Put $G=\Gamma^{1/2}$ and define
$$
 T_t=\sum_j\operatorname{tr}\bigl(\Gamma(\Sigma_{tj}+\mu_{tj}\mu_{tj}^{\top})\bigr),
 \qquad H_t=G\left(\sum_j \bigl(\mu_{tj}\mu_{tj}^{\top}+\eta_{b_{tj}}\Sigma_{tj}\bigr)\right)G .
$$
In $H_t$ both terms are summed over $j$. The constant $T_t$ is the error of always returning zero. For $b>1$ the scalar optimum in the definition need not have an elementary expression. It is a one-dimensional quantizer design problem shared across columns. No numerical approximation is needed for the binary theorem.

## Budget formula

Given $D_2\le B$, let $z=(T_2-B)/\alpha$ and $\beta=\lambda_{\max}(H_2)$.

* For $z>\beta$ every code is infeasible.
* For $z\le\beta$, the least possible first loss is $T_1-\alpha F(z)$, where
$$
 F(z)=\max_{\|u\|=1,\ u^\top H_2u\ge z} u^\top H_1u
     =\inf_{\lambda\ge0}\left[\lambda_{\max}(H_1+\lambda H_2)-\lambda z\right].
$$
At $z=\beta$ use a maximizer of $H_1$ restricted to the top eigenspace of $H_2$. The infimum on the right need not have a finite multiplier at that endpoint.

Here is an attaining code. Choose **one** optimizing $u$ and set $v=Gu$. Each row sends the sign of $u^\top G^{-1}w$ and is reconstructed as that sign times $\sqrt\alpha\,v$. Each column with $s^2=v^\top\Sigma_{tj}v>0$ quantizes the scalar $v^\top(y_{tj}-\mu_{tj})/s$ by an optimal $b_{tj}$-bit scalar quantizer. For a received centroid $a$, decode
$$
 \widehat y_{tj}=\mu_{tj}+(\Sigma_{tj}v/s)a .
$$
For zero variance return $\mu_{tj}$. For one bit use $a=\pm\sqrt\alpha$ according to the sign. Return the products of the reconstructed factors. A fixed tie convention suffices for every zero-probability boundary. The same row bit and decode appear in both products.

## Why these are matching bounds

**Scalar reduction.** For any $b$-bit observation of a standardized normal, the second moment of its posterior mean is at most $\eta_b$. Extra randomization conditional on the scalar cannot improve this. Given the reconstruction levels, sending the nearest level pointwise only lowers squared loss. Conversely the best reconstruction for a cell of positive mass is its conditional mean. An optimum exists. Take a minimizing sequence of sorted lists of $2^b$ levels. Extract a convergent subsequence in the compact extended real line in each coordinate. At least one limit is finite, since otherwise Fatou's inequality would give infinite loss. Dropping infinite levels and taking the nearest finite limit attains the infimum by Fatou's inequality again. Zero and repeated levels need no special handling.

For a centered Gaussian **vector** $g$ with identity covariance and a binary message $L$, the covariance of $\mathbb E[g\mid L]$ has rank at most one because the two conditional means average to zero. If $P(L=1)=p$ is strictly between zero and one, its trace is $\|\mathbb E[g\,1_{L=1}]\|^2/(p(1-p))$. Project along this numerator's direction. At fixed $p$ the upper Gaussian tail of probability $p$ maximizes the projected first moment. To see this, subtract its threshold $t$ from the projection and compare the indicators pointwise. With density $\phi$ and distribution $\Phi$ the trace is thus at most
$$
 \frac{\phi(t)^2}{\Phi(t)\Phi(-t)}\le \frac2\pi .
$$
For the last inequality write the ratios $\Phi(\pm t)/\phi(t)$ as $\int_0^\infty e^{-x^2/2\pm tx}\,dx$. Cauchy–Schwarz bounds their product below by $(\int_0^\infty e^{-x^2/2}\,dx)^2=\pi/2$. A centered halfspace attains equality. Constant messages have zero trace. This also proves the claimed one-bit scalar formula.

**Separate messages.** Reveal all independent coins to the decoder, which can only help. Conditional on them, different rows' messages contain no information about one another's row values. Given the row messages $U$, the conditional row means have the form $G h_r$, where $h_r=\mathbb E[G^{-1}w_r\mid U,\text{coins}]$. Each $\mathbb E\|h_r\|^2\le\alpha$. Conditional on the coins and $U$, each private message depends only on its independent column. The posterior mean of a product entry is therefore $(Gh_r)^\top\mathbb E[y_{tj}\mid U,L_{tj},\text{coins}]$, even for a joint decoder. For this fixed $h_r$ its squared expectation over the column and message is bounded by
$$
 ((Gh_r)^\top\mu_{tj})^2+\eta_{b_{tj}}(Gh_r)^\top\Sigma_{tj}(Gh_r).
$$
This is the scalar reduction applied in the direction $Gh_r$, including the deterministic zero-variance case. Squared loss of the posterior mean is the original second moment minus the explained second moment. Consequently there is a **common** positive semidefinite matrix
$$
 P=\frac1{m\alpha}\sum_r \mathbb E[h_r h_r^\top],\qquad
 \operatorname{tr}P\le1,\qquad
 D_t\ge T_t-\alpha\operatorname{tr}(P H_t),\quad t=1,2.
$$
The bound uses no Gaussian approximation to rounding noise. For the proposed sign code $P=uu^\top$. The conditional mean of $g$ given its projected sign is $\pm\sqrt\alpha\,u$, and a scalar centroid explains exactly $\eta_b$ of the standardized variance. Hence every bound is an equality along the chosen $u$.

**Why one axis suffices.** Positive semidefiniteness gives $\operatorname{tr}(P H_2)\le\beta$. For each $\lambda\ge0$ the first gain of a feasible $P$ is at most $\lambda_{\max}(H_1+\lambda H_2)-\lambda z$. When $z<\beta$ the right side grows to infinity, so it has a minimizing multiplier. At a given multiplier the right and left derivatives are respectively the largest and smallest values of $u^\top H_2 u-z$ on the top unit eigensphere. Indeed the maximum is over affine functions indexed by a compact sphere. Test any maximizing vector for a one-sided lower estimate, then take a convergent subsequence of maximizers at approaching multipliers for the reverse estimate. At a zero minimizing multiplier some top vector has second gain at least $z$. At a positive minimum the two extremes straddle zero. The quadratic form on that eigenspace takes every value between its extremes by a unit combination of the orthogonal extreme eigenvectors. A one-dimensional space already has a single value. Choose the vector giving equality. It attains the dual bound.

When $z=\beta$, restricting to the top space of $H_2$ supplies the stated primal value. For the reverse dual inequality take maximizers on the full sphere as $\lambda\to\infty$. Their second gains must converge to $\beta$ since the first gain is bounded and the restricted solution is always available. Any limit point belongs to the top space. The multiplier term $\lambda(u^\top H_2u-\beta)$ is nonpositive, proving the endpoint equality. This also handles $\beta=0$.

## A small example and a failure just beyond it

Take $k=2$, $\Gamma=I$, a single centered column per product, and one bit each. The columns are scalar standard normals times the unit vectors $e_1$ and $a=(3/5,4/5)$. Put $b=(1-B)/\alpha^2$. For $b>1$ infeasibility is certified. For $b\le9/25$ the first gain divided by $\alpha^2$ is one. In between it is
$$
  \left(\tfrac35\sqrt b+\tfrac45\sqrt{1-b}\right)^2 .
$$
Indeed choose the sign of the axis to give $a^\top u\ge\sqrt b$, and take its orthogonal component toward $e_1$. The first projection decreases after $a^\top u=3/5$. At $b=16/25$ take $u=(24/25,7/25)$. The gains divided by $\alpha^2$ are $576/625$ and $16/25$. Each private product alone has the same source law and its own gain ceiling one in these units. Replacing $a$ by $e_1$ lets both attain one. Replacing it by $e_2$ makes the constrained gain $1-b$ for $0\le b\le1$. The individual spectra and even the per-product distributions agree across all three experiments. The relative directions decide reuse.

For **three** tasks take rank-one covariance axes at $0,60,120$ degrees. A fixed shared line has squared projection at most $1/4$ on at least one of them. Modulo 180 degrees the intersection of the three open radius-60-degree neighborhoods is empty. A fair random choice between two orthogonal lines gives mean squared projection $1/2$ on each. The three projectors sum to $3I/2$, proving that this minimum gain cannot be improved. Thus single-axis sufficiency for two tasks cannot simply be iterated. For this construction the shared-row side and decoder use a public random choice of line. The private encoders need no such information. Each sends the sign of its own latent scalar using the fixed axis of its column. For any $m\ge2$, assigning the fixed row angles $j\pi/m$, $0\le j<m$, also gives mean squared projection $1/2$ on every axis. The doubled-angle exponentials sum to zero. This removes the need for a random choice while still departing from a single shared line.

## Work and limitations

Known covariance matrices let a designer build the two $k$-dimensional matrices before any encoding. Dense formation using a known square root takes $O(k^2\sum_t n_t+k^3)$ arithmetic operations when summing each task's weighted moments first. An ordinary dense spectral evaluation costs order $k^3$ at numerical precision per multiplier. The variational proof is exact and gives no uniform bit-complexity or iteration bound for exact real inputs. For one-bit columns precompute $G^{-1}u$, $v$, and the scalar offsets and scales. The row and column projections then cost $O(k(m+n_1+n_2))$ arithmetic operations. The decoded matrices have rank at most one on the shared side, so materializing both predictions uses $O(m(n_1+n_2))$ more. Higher-bit scalar design and lookup must also be paid for. No timing, applicability frequency on trained weights, or end-to-end accuracy advantage is implied. The [exact fixtures](one_bit_source.py) verify the worked tradeoff and the algebra of a dual certificate. The distributional assumptions and the proof supply the converse.
