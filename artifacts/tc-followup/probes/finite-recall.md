# Recall at 30 probes with numerical replies

In the [64-candidate game](finite-keys.md), guarantee at least 12 hits among 16 with false assurance probability at most $1/20$ on each panel with five or more exchanges. Let $p_*$ be the largest worst-case assurance probability on **perfect** panels at a cap of 30 full probes. Consider the [strict 65,536-level classifier](finite-coverage.md#realizing-65536-levels-without-a-score-reversal), with one fixed input and forward behavior and all the rank assignments there. Then
$$
      \frac{32994}{33485}<p_*<\frac{32994}{33485}+2\cdot10^{-110}. \tag{R1}
$$
Here $32994/33485\approx0.985337$ is the exact infinite-domain answer. In particular one more probe really matters to **unit** coverage. The first [finite cap proof](finite-keys.md#counting-adaptive-paths) uses only 1,064 levels and suffices for that claim.

The upper bound in (R1) applies to any instance class containing the family under the same oracle. This time the optimal split is interior, so we have to hide two uncertain boundaries simultaneously. The construction gives explicit probability laws independent of the tester and avoids an infinite Ramsey argument. The perfect prior is designed to match **exactly** the clean observations from the failing prior at the optimizing split before finite truncation.

## A strict advantage at any finite number of levels

Write $k=16,n=48,r=5,b=30$. For a split $s+t=b$ let
$$
 x=\binom{k-s}r/\binom kr,\qquad y=\binom{n-t}r/\binom nr .
$$
They are the probabilities to miss the bottom $r$ insiders or the top $r$ outsiders. Let $x_*,y_*$ be the values for $8+22$. The minimum of $x+y-xy$ over splits is $q=x_*+y_*-x_*y_*=6697/131976$. A clean test on $8+22$ passes every perfect panel, and passes a bad panel only when missing at least one of the two groups. Randomly releasing on a pass with probability $\alpha/q$ for $\alpha=1/20$ yields the left endpoint.

Choose independent uniform prefixes of 7 I and 22 O. Let $Y$ be the greatest O level, in $\{1,\ldots,M\}$ in increasing order. With probability $f(Y)=3^{1-Y}$ query another O instead of an eighth I. Keep the same clean test. On a bad panel, call the bottom five I and top five O marked. Let $z$ denote the lowest marked O level. Bound the pass probability by the probability of missing at least one group.

* If only I marks have been seen, switching can expose an O mark. The benefit is at least $3 f(z)(1-x_7)y_*\,5/26$ since $Y<z$ and 26 O remain. Here $x_7=\binom95/\binom{16}5$.
* If only O marks have been seen, switching can forgo an I hit. The cost is at most $f(z)x_7(1-y_*)\,5/9$. The other cases do not change this witness event.

Thus the bound $q$ improves by at least $\eta=(6455/1055808)3^{1-M}$. Release on a pass with probability $\alpha/(q-\eta)$. This proves the strict inequality for a known finite scale, using arbitrary-precision private randomization. The gain is negligible at large $M$.

## Two clocks with positive steps

For the upper bound use an integer time axis. At any time reserve $r$ I levels followed by $r$ higher O levels. Levels increase with time. On the I side start at time $u$ and move strictly up by random positive integer steps. On the O side start at time $v$ and move strictly down. At each side's visited times, including the start, choose a uniform ordered list of $r$ distinct IDs from its stratum independently of everything else. Assign the local levels in this order. An ID takes its **first** mark and ignores all later ones. All IDs receive a level almost surely. The clocks and lists are independent given their two starts. A start with $u>v$ gives a perfect panel. With $u=v$ there are precisely five exchanges.

Let $\pi_j=(1-f)f^{|j|}/(1+f)$ with
$$
 \lambda=3/50,\quad d=23/25,\quad f=(d-\lambda d^2)/(1-\lambda)=27163/29375 .
$$
Here $f$ is a scalar, separate from the adaptive coin above. Use a distribution $a_h$ on positive integers with generating function
$$
 A(z)=(1-\lambda)z+\lambda A(z)^2
 =\frac{1-\sqrt{1-4\lambda(1-\lambda)z}}{2\lambda}.
$$
The recursion gives nonnegative coefficients, $A(1)=1$ and $A(f)=d$. In particular $\sum_{\ell=1}^{h-1}a_\ell a_{h-\ell}\le a_h/\lambda$.

At time $j$ a clock moving in direction $\pm$ takes step $h>0$ with probability
$$
      \frac{a_h\min(\pi_j,\pi_{j\pm h})}{\pi_j c_j^\pm},
 \qquad c_j^\pm=\sum_{h\ge1}a_h\min(1,\pi_{j\pm h}/\pi_j)\in[d,1].
$$
The lower bound uses $\pi_{j\pm h}/\pi_j\ge f^h$. This choice lets us compare a direct step from either end of a gap with two steps out from its interior.

Let $U,V$ act on laws of pairs of times by advancing the I or O clock once, respectively. They commute because each transition depends only on its own time. Write $\Delta$ for a common start $(j,j)$ drawn with weights $\pi_j$. At any $u>v$ put $w=a_{u-v}\min(\pi_u,\pi_v)$. At this pair the following **pointwise** relations hold.
$$
        w\le U\Delta,V\Delta\le w/d,\qquad
        0\le UV\Delta\le w/(\lambda d^2).
$$
For the joint step sum over $v<j<u$. The product of the two minima divided by $\pi_j$ is at most $\min(\pi_u,\pi_v)$. Use the coefficient convolution bound.

## Turning clean bad samples into perfect samples

Define a measure on starts by
$$
       F(x,y)=x U\Delta+y V\Delta-xy UV\Delta.
$$
Use $\Delta$ as the bad prior and $P=F(x_*,y_*)/q$ as the perfect prior. Although the formula involves subtraction, $P$ is nonnegative and has mass one. In fact
$$
 x_*+y_*-\frac{x_* y_*}{\lambda d^2}>0,\qquad
 \boxed{F(x,y)\ \ge\ F(x_*,y_*)\quad\text{at every split}.}            \tag{R2}
$$
To check the latter let $l(z)=\min(z,z/d)$ and verify
$$
 l(x-x_*)+l(y-y_*)-\frac{(xy-x_* y_*)_+}{\lambda d^2}\ge0.
$$
Only 17 rational tests are needed. At the distinguished split the difference is zero. The smallest other bound is $475/22259952$ at $9+21$.

Fix a **labelled** subset with $s,t>0$. The times of the nearest visited layers containing queried marks have distribution
$$
 (1-x)(1-y)\mathcal R_{x,y}P,\qquad
 \mathcal R_{x,y}=\sum_{i,j\ge0} x^i y^j U^i V^j
$$
under the perfect prior. Indeed at each visited layer the queried IDs are missed with probability $x$ or $y$ respectively, independent of the past. The bad prior gives the same expression with $\Delta$ replacing $P$. A sampled crossing occurs **exactly** when the two initial marks are both hit. Subtract this event. Since $\mathcal R_{x,y}^{-1}=(I-xU)(I-yV)$, the remaining measure is
$$
 (1-x)(1-y)(\mathcal R_{x,y}-I)\Delta
 = (1-x)(1-y)\mathcal R_{x,y}F(x,y)
 \ \ge\ q(1-x)(1-y)\mathcal R_{x,y}P .
$$
Both series converge in total mass. Given the first hit times the marked lists there have the same conditional distribution on both sides, namely uniform lists conditioned to hit the queried subset. Subsequent marks use the same independent rule. No earlier layer contained a queried mark. Thus every labelled reply history inherits the inequality. Distant observations, skipped layers and multiple simultaneous marks are included.

For $s=0$ only the O start matters. Under $qP$ its marginal is $x_*\pi+(1-x_*)y_*V\pi$, writing $V$ also for the one-coordinate step. We have $(V\pi)_v\le\pi_v/d$ by summing the direct step bound over $u>v$. Since $x_*+(1-x_*)y_*/d\le1$, the bad marginal dominates that of $qP$. The symmetric test works when $t=0$. Here $t$ is always positive.

The construction proves a marginal inequality for **each fixed list**. As in [the one-exchange argument](finite-coverage.md#an-explicit-pair-of-adversarial-measures), multiply by private path probabilities and sum over padded histories. This permits adaptivity and arbitrary use of the numerical replies. No split is presumed independent of the data.

## Returning to finite gradients

Keep times $-L,\ldots,L$ with $L=3269$. For times below this interval use a separate low reserve of one level per ID with all I above O. Use a separate high reserve with the same internal order for times above the interval. This is a deterministic map of each labelled reply, so the marginal inequality still holds. There are $2(k+n)+2r(2L+1)=65518$ levels. All keys remain distinct. Every perfect panel stays perfect. When the bad common start is in range the two marked sets still cross, with no further exchange. Outside the interval bound the release probability by one. Thus
$$
 q p_*\le (1-\epsilon)\alpha+\epsilon,\qquad
 \epsilon=2 f^{L+1}/(1+f).
$$
The upper error in (R1) is less than $1.29\cdot10^{-110}$. The [row-local gradient decoder](finite-coverage.md#realizing-65536-levels-without-a-score-reversal) makes this a finite classification example, including the prescribed rounding contract. Letting $L$ grow without limit gives the comparison value directly for a numerical domain with arbitrarily many levels. The lower bound concerns per-panel risk and perfect-set coverage. It poses no barrier to high average coverage on a favorable trained model, and no direction conclusion follows from 12 hits alone.

[Exact split calculations and operator checks](finite_recall.py) · [Transcript](finite_recall.txt). Run `python3.11 -B finite_recall.py | cmp - finite_recall.txt` here. At other shapes or caps the same method applies if the displayed positivity, domination and empty-stratum tests pass. It need not certify every game. In particular a gap law concentrated on unit steps alone would give negative mass at separation two in $F(x_*,y_*)$.
