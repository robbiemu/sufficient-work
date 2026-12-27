# How much can unseen gradient directions change the update?

Use this statement with the [conditional model](orientation.md). It supersedes the domain and fourth-moment argument in the [early version](sharp.md). The aim is to understand when the two **selected sets** can produce aligned updates. These results by themselves do not tell a selector which candidate dots to acquire, establish the orientation law on real tasks or bound how many full gradients a pilot can skip.

Let the visible projections, residual lengths, ranks and selections be fixed **before** applying the law. Assume independent centered unit residuals conditional on all this information. Assume their second-moment matrices have pair overlaps at most $1/d$. For nonnegative target $\rho\le1$ and a positive scale $\lambda$ fixed from these observations, let $\mu$ be the margin predicted with orthogonal residuals. Let $V_1$ be the sum of squares of the hidden pair coefficients as in [equation (13)](orientation.md). For $\mu>0$ the risk of an undefined update or cosine below $\rho$ is bounded by
$$
                         V_1/(V_1+d\mu^2).
$$

## One bad exchange can cost the entire order of this bound

At a 16-of-64 cutoff, keep the visible score ordering fixed with one adjacent exchange. Only the two exchanged candidates have hidden unit residuals. For the [explicit rows](sharp.md#almost-all-the-mass-cantelli-allows) the cosine test at $4/5$ is exactly $s\ge-a$ for the hidden dot $s$ and
$$
 a=1-(8/37)(6t-261t^2),\qquad 0<t\le1/1000 .
$$
The [strict variant](../reviews/tail-objections/review.md) preserves the two centered sums. The predictor gives about $0.89604$ at the largest $t$ while antipodal residuals yield $0.799885$. Independent draws on a regular simplex and its negative are centered and isotropic. They become antipodal with probability $1/(d+1)$. As $t\downarrow0$ this approaches the ratio-one limit against the predicted $1/(1+da^2)$. At $t=0$ equality at the threshold itself would pass. For independent draws of the same law, uniform signed basis vectors give $1/(2d)$. The assumptions distinguish the two experiments.

## Extra control of alignment

With $\mathbb E(u_i^\top u_j)^4\le\kappa/d^2$ for each distinct pair, take the smaller of (13) and
$$
             C V_1^2/(d^2\mu^4),\qquad
 C=
 \begin{cases}
  15\kappa &\text{in general},\\
  \max\{\kappa,3+6\sqrt{\kappa/d},3+12/d\}&\text{if isotropic},\\
  \max\{\kappa,3+12/d\}&\text{if isotropic and centrally symmetric}.
 \end{cases}
$$
The [four-index proof](tail-correction.md) charges a simple four-cycle against **disjoint** edge pairs. It repairs the earlier substitution in the isotropic proof. This argument handles dependence between edges sharing a hidden vector.

**Correction to (15).** Require $1/\sqrt d<a<1$ for the adverse event $s<-a$. Requiring only $a^2>1/d$ allows a negative $a$. An [exact example](../reviews/iid/review.md#three-checks-on-the-assumptions) then gives probability $23/24$ against an invalid claimed bound $625/3136$. For $a\ge1$ the event is empty. For $d\ge2$ and the corrected interval, two independent centered isotropic directions with $\mathbb E(ds^2)^k\le\kappa$ and integer $k\ge2$ give
$$
       \Pr(s<-a)\le\frac{\kappa-1}{(da^2)^k-kda^2+k-1}.
$$
Use the nonnegative convex remainder $q^k-kq+k-1$ at $q=ds^2$. It is increasing for $q>1$. For $k=2$ add $\kappa-1$ to the denominator using the one-sided variance bound. The simplex mixture in the [earlier derivation](sharp.md#a-sharp-hierarchy-for-a-single-hidden-pair) matches the leading constant as $a\uparrow1$ and odd $d$ grows.

**Independent draws of the same law.** The [tensor argument](../reviews/tail-objections/identical-laws.md) divides either last bound by $1+a$, including for asymmetric laws. At $k=2$, fixed $\kappa\ge3$, $d$ growing through powers of four and $a\uparrow1$, the sharp leading coefficient of $d^{-2}$ is $(\kappa-1)/2$. At $d=64,\kappa=3$ the construction attains $1/4032$ against an upper bound about $0.000253256$ at the displayed panel's $t=1/1000$. A factor of one half at an arbitrary interior threshold would fail on the regular heptagon. [Independent proof and checks](../reviews/iid/review.md).

**Why conditioning matters.** In dimension four, take the uniform law on eight signed axes and the sixteen half-scaled sign vectors. Its two-draw failure risk is $1/24$. Filtering by the unobserved dot as in [the audit](../reviews/iid/review.md#three-checks-on-the-assumptions) preserves each marginal, mean dot and both second and fourth dot moments. It doubles failure to $1/12$. Independence conditional on how the selection was made is a real requirement.

[Original exact replay](sharp.txt) · [Independent margin check](../reviews/orientation-tail/review.md) · [Fourth-moment review](../reviews/tail-objections/review.md) · [Independent identical-law replay](../reviews/iid/commands.sh) · [Model checks to apply to saved gradients](orientation-test.md).
