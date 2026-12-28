# Fourth moments and independent, identically distributed residuals

This corrects the isotropic estimate in the [first draft](sharp.md) under independent residual orientations. Use $0\le\rho\le1$ for the AM–GM implication in the [orientation note](orientation.md). All applications here use $\rho=4/5$. For a negative threshold and an arbitrary fixed positive $\lambda$ the implication can fail.

## The four-index count

Write $D$ for the sum of $w_e^2w_f^2$ over **disjoint** unordered edges. The substitution of $2L\le S^2-H$ in the draft leaves a coefficient $\kappa+6/d$ on $H$ when the expression is grouped by $H,S^2-H$. That line alone does not prove the stated bound. Here is a tighter method suggested by the internal review.

On four vertices put $p=w_{12}w_{34},q=w_{13}w_{24},r=w_{14}w_{23}$. The three four-cycle weights sum to $pq+pr+qr\le p^2+q^2+r^2$. Summing over four-sets gives $C\le D$. Since $T\le L$ and $S^2=H+2L+2D$, for the centered margin $M$ the isotropic estimate becomes
$$
 d^2\mathbb E M^4\le
 \kappa H+(6+12\sqrt{\kappa/d})L+(6+24/d)D.
$$
Thus (14) holds with $15\kappa$ replaced, **under isotropy**, by
$\max\{\kappa,3+6\sqrt{\kappa/d},3+12/d\}$.
For $\kappa\ge1,d\ge1$, this also proves the draft's larger claimed constant. Under central symmetry of each law the triangle terms vanish and one may use $\max\{\kappa,3+12/d\}$. Under just the pair fourth moment and centering one may use $\kappa(H+18L+30D)\le15\kappa S^2$ before dividing by $d^2$. No simultaneous spherical invariance is required.

The central-symmetry constant cannot in general be lowered across all numbers of rows and coefficients when $\kappa$ is the actual normalized pair moment for a common law. A single edge realizes $\kappa$. On the complete graph with all coefficients one, $H=\binom n2,L=3\binom n3,D=C=3\binom n4$. Each surviving four-cycle has expectation $1/d^3$ and distinct doubles expectation $1/d^2$, so the normalized moment tends to $3+12/d$. This example concerns the moment inequality, without requiring the coefficients to arise from a centered selection panel.

## What changes when the two directions have the same law?

For independent draws $u,v$ from one isotropic law, $s=u^\top v$ satisfies $\mathbb E s^3=\|\mathbb E u^{\otimes3}\|_F^2\ge0$. Since $s^2(1-s)$ is nonnegative on $[-1,1]$, for $0<a<1$
$$
              \Pr(s<-a)\le \frac{1}{da^2(1+a)}.
$$
Uniform independent draws from a signed orthonormal basis attain $1/(2d)$ for this event. This matches the limiting constant as $a\uparrow1$. The original reflected-simplex pair is independent and isotropic with different laws. The distinction matters at fixed dimension. Conditioning the signed-basis pair on $s=-1$ keeps each marginal uniform and makes failure certain.

The same third-moment reasoning has a higher-order analog. For any integer $k\ge2$ and identical independent laws, $\mathbb E s^{2k+1}\ge0$. If $\mathbb E s^{2k}\le\kappa/d^k$, define $P(z)=z^k-kz+k-1$. Multiply $P(ds^2)$ by $1-s$. Since $\mathbb E s=0$, the cost of the linear term now includes $kd\,\mathbb E s^3$. Thus simply dividing the numerator in (15) by two is not justified for an asymmetric law. For a centrally symmetric law all odd moments vanish. In that case the probability in (15) is halved by symmetry, including the Cantelli refinement at $k=2$. No claim of sharpness for those smaller tails is made here.
