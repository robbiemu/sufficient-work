# Shared residual means after both lists are supplied

The [prospective test](README.md) controls the effect of unknown exchanges. Here both lists are given. The question is whether a common source of dependence can explain their centered angle. All hypotheses below are conditional on **every observation used to choose those lists and the diagnostic**. Acquiring this information can already require full scoring.

## A finite-dimensional variance formula

Let $P$ denote the visible Gram. Write the full candidate Gram as
$$
 H=P+R W R^\top,\qquad W_{ij}=u_i^\top u_j .
$$
Each active row of $R$ has one nonzero entry, the known residual length in the column of its direction. Inactive rows are zero. Known duplicates share a column. The update coefficients retain their multiplicities. Conditional on the observations and additional latent effects, suppose the distinct unit directions are independent with means $m_i$ and covariances $C_i$. Put
$$
 F_{ij}=m_i^\top m_j,\quad v_i=1-F_{ii},\qquad
 C_i\preceq v_i I/d .
$$
Here $\operatorname{tr}C_i=v_i$. Shared class means with a common random rotation permit strong dependence before revealing the latent effects. The covariance cap controls each direction, which is stronger than a trace overlap condition in the [centered model](../orientation.md). The mean Gram can have low rank even with many examples.

For a symmetric test matrix $J$ let $A=2R^\top J R$ with its diagonal then set to zero. Define
$$
 H_* = P+R(F+\operatorname{diag}v)R^\top,\quad
 \mu=\langle J,H_*\rangle,\qquad h_i=\sum_j A_{ij}m_j .
$$
The test $\langle J,H\rangle$ has conditional mean $\mu$ and
$$
\begin{aligned}
 \operatorname{Var}\langle J,H\rangle
  &=\sum_i h_i^\top C_i h_i+
    \sum_{i<j} A_{ij}^2\operatorname{tr}(C_i C_j)\\
  &\le \frac1d\left(\sum_i v_i(AFA)_{ii}+
    \sum_{i<j} A_{ij}^2 v_i v_j\right).                    \tag{5}
\end{aligned}
$$
Indeed write $\epsilon_i=u_i-m_i$. The centered test is
$\sum_i\epsilon_i^\top h_i+\sum_{i<j}A_{ij}\epsilon_i^\top\epsilon_j$.
Distinct terms have zero covariance by integrating a centered endpoint appearing only once. The cap gives both bounds. Conditioning on unobserved effects is for the proof. One must cover the possible values of $F$ before integrating them out.

**Exact attainable variance.** Suppose $d$ is a positive integer, the hidden dimension is at least $d$ and $\operatorname{rank}F\le d$. Put all means in a common $d$-plane. There are independent laws attaining (5) for every $J$ simultaneously. More generally, any positive semidefinite covariance $C$ of trace $v=1-\|m\|^2>0$ is attainable. Draw an eigenvector $e$ from an orthonormal eigenbasis with probability its eigenvalue divided by $v$. Take $u=m+ze$ where $z$ is one of the opposite-sign roots of
$$
                  z^2+2(m^\top e)z-v=0
$$
with probabilities giving conditional mean zero. The unit norm holds pointwise and $\mathbb E[z^2\mid e]=v$. This realizes $C$. Choose $C_i$ equal to $v_i/d$ times the common plane projector. At $v_i=0$ use $u_i=m_i$.

For fixed $J$ the exact equality criterion can be weaker. Join indices with $v_i,v_j>0$ when $A_{ij}\ne0$, including isolated positive-variance indices as components. In each component the $h_i$ must span at most $d$ dimensions, and this suffices. For sufficiency use a $d$-plane per component containing those vectors. For necessity a tight edge requires the range of $C_j$ in the top eigenspace of $C_i$ at $v_i/d$. The cap and trace require rank at least $d$ for $C_j$ and at most $d$ such top eigenvectors for $C_i$. Thus the two scaled projectors coincide. Tight linear terms force every $h_i$ into that eigenspace. At an isolated vertex the span condition is automatic. This concerns the variance bound. A particular one-sided failure probability can be smaller.

## One unknown strength

Give a positive semidefinite kernel $K$ with unit diagonal, such as the Gram of normalized proxy vectors or the indicator of equal labels. Suppose $F=\theta K$, $0\le\theta\le1$. In the [scalar score model](README.md) the corresponding loading is $t=\sqrt\theta$ if the unit mean templates have the specified query cosines. Write
$$
 H_0=P+RR^\top,\quad H_1=P+RKR^\top,\quad
 \mu_i=\langle J,H_i\rangle,\quad
 D=\sum_{i<j}A_{ij}^2,\quad L=\operatorname{tr}(AKA).
$$
For centered coefficients $c,b$ of the two lists, $0\le\rho<1$ and any positive observation-fixed $\lambda$, take
$$
 J=cb^\top+bc^\top-\rho(\lambda cc^\top+bb^\top/\lambda).
$$
Positivity of the test implies a defined angle and cosine greater than $\rho$ by AM–GM. One possible scale is $\sqrt{b^\top H_0 b/(c^\top H_0 c)}$ for positive quadratic forms. Keep the same scale over all strengths in the formulas below.

The mean and the upper bound on $d$ times the variance are
$$
 \mu_\theta=(1-\theta)\mu_0+\theta\mu_1,\qquad
 V_\theta=(1-\theta)^2 D+\theta(1-\theta)L .
$$
Require $\mu_0,\mu_1>0$. The supremum of the Cantelli bounds is $B/(B+d)$, where
$$
 B=\begin{cases}
 D/\mu_0^2 & L\mu_0\le 2D\mu_1,\\
 L^2/[4\mu_1(L\mu_0-D\mu_1)] & L\mu_0>2D\mu_1 .
 \end{cases}                                                 \tag{6}
$$
Indeed with $x=\theta/(1-\theta)$ maximize $(D+Lx)/(\mu_0+\mu_1x)^2$ on $x\ge0$. Its derivative has the sign of $L\mu_0-2D\mu_1-L\mu_1x$. At $\theta=1$ the variance is zero. Thus the precise threshold for this sufficient test at 5% is $d\ge19 B$. The unobserved strength can differ by panel. The uniform comparison protects against fitting that single parameter. The kernel and the model itself require justification.

After acquiring the observations and $K$, this costs quadratic work per list pair. For instance write $A=U T U^\top-G$ with $U=[R^\top c,R^\top b]$, $T$ the two-by-two coefficient matrix of $2J$ in $[c,b]$, and $G$ the diagonal of $UTU^\top$ as a matrix. Multiplying $K U$ suffices for $\operatorname{tr}(AKA)$ after expanding and using $K_{ii}=1$. Acquiring a proxy Gram from width $p$ costs $O(pn^2)$ directly on $n$ active classes. Query projections, lengths, lists and any full comparison used for validation are extra.

## Why the two endpoint checks can both pass

Use the [two-contender panel](../sharp.md) with query $(1,1,2)$, head coordinates one and two, $z=1/1000$, $x=67/25$, $p=2x-46z$. Take 15 rows $(z,z,z)$, 47 rows $(-z,0,0)$, then $(p,z,0)+u_1$ and $(p,0,z)+u_2$. The head picks the first contender by its larger normalized sum of the first two coordinates. Full scoring picks the second by its larger full numerator and equal denominator. Both include the 15 common winners. Write $s=u_1^\top u_2$. Centering gives squared lengths and dot
$$
 X=Y=x^2+265z^2+(10-6s)/16,\qquad
 Z=x^2+264z^2+(-6+10s)/16 .
$$
Thus at $\rho=4/5$ failure is exactly $s<-a$, where
$$
                 a=(8x^2+2080z^2-35)/37=140383/231250.
$$
Let $K_{12}=-3/5$, $d=64$. The predicted means of $s$ at the endpoints are zero and $-3/5$, both above $-a$. At $\theta=0$ the bound is $1/(1+64a^2)=0.040674$ to six places. At $\theta=1$ the angle passes surely. At $\lambda=1$, (6) uses $B=1/(a^2-9/25)$ and gives risk bound $0.647030$. The first passing integer $d$ is 2,230, compared with 52 at zero strength.

To see an actual failure take $b=99/101$, $r=20/101$, $\theta=b^2$. Use unit mean templates $(1,0),(-3/5,4/5)$ and respective perpendiculars $(0,1),(4/5,3/5)$ in a hidden plane. Give each row $b$ times its template, plus $r$ times the sum of a fair signed perpendicular divided by eight and a uniform signed basis vector scaled by $\sqrt{63}/8$ in its own disjoint 63-dimensional block. Draw independently conditional on the templates. The rows are unit with covariance $r^2/64$ times a rank-64 projector. A shared fair sign multiplying both rows can make the templates random. Then with independent fair signs $s_1,s_2$,
$$
       s=-3b^2/5+br(s_1+s_2)/10+3r^2s_1s_2/320 .
$$
The two negative signs give cosine $0.799095$ and the other three draws exceed $0.8$. The actual failure probability is $1/4$. Endpoint-only approval would fail the 5% budget.

## A check that allows a different strength in every panel

This audit requires the observed Gram $W$ of distinct active residual directions. It costs the candidate information needed to form that Gram, normally full gradients and pair products. It uses no independence across panels. Choose the panels, classes, $K$ and $d$ from the conditioning information before testing $W$. Let $n\ge2$, $m=n(n-1)/2$ and use averages over $i<j$ to define
$$
 x=\operatorname{avg} W_{ij}^2,\quad c=\operatorname{avg} W_{ij}K_{ij},
 \quad f=\operatorname{avg} K_{ij}^2,\quad g=\operatorname{avg}|K_{ij}|.
$$
Let $\Lambda$ bound the top eigenvalue of each principal kernel omitting one index. One may take $\min(n-1,\sqrt{n+2mf})$ by the trace and Frobenius bounds. Form
$$
\begin{aligned}
 b(t)&=x-2ct+ft^2-(1-t^2)/d,\\
 s^2(t)&=\frac{(1-t^2)[1+2gt+(f+6\Lambda)t^2]}{md}
             +\frac{3(1-t)^2}{nd^2},\\
 Z&=\inf_{0\le t<1} b(t)/s(t).
\end{aligned}
$$
Here $t$ indexes the **squared** loading $\theta$. Include zero in the infimum if $W=K$. For any fixed convex average $\bar Z$ over panels and $a>0$,
$$
                       \Pr(\bar Z\ge a)\le 1/(1+a^2).         \tag{7}
$$

**Proof.** Work at the true $\theta<1$, conditional on the observations and latent variables. Put $v=1-\theta$ and $Y_{ij}=(W_{ij}-\theta K_{ij})^2$. By (5) on a single edge, $\mathbb E Y_{ij}\le (1-\theta^2)/d$. As $Y_{ij}\le(1+\theta |K_{ij}|)^2$, the sum of its individual variances is at most $m(1-\theta^2)(1+2g\theta+f\theta^2)/d$.

Disjoint pairs are independent. For two edges meeting at $i$, the covariance equals the covariance of their conditional means given $u_i$. Thus the total variance of the edge sum is bounded by the sum of individual variances plus
$$
       \sum_i \operatorname{Var}\left(\sum_{j\ne i}
                    \mathbb E[Y_{ij}\mid u_i]\right).
$$
This upper bound only adds the individual variances of those conditional means. The inner sum is
$$
 u_i^\top\left(\sum_{j\ne i} C_j\right)u_i+
 \epsilon_i^\top B_i\epsilon_i,\qquad B_i=\sum_{j\ne i}m_jm_j^\top .
$$
The first term lies in $[0,(n-1)v/d]$, giving variance at most $(n-1)^2v^2/(4d^2)$. The second is nonnegative, at most $(1+\sqrt\theta)^2\theta\Lambda$ and has mean at most $(n-1)\theta v/d$. Bound its variance by the product of this upper bound and mean. Apply $(a+b)^2\le3a^2+3b^2/2$ to the centered terms and $(1+\sqrt\theta)^2\le2(1+\theta)$. Summing and dividing by $m^2$ gives exactly the stated upper bound $s^2(\theta)$ on the variance of the edge average.

Consequently $Z$ is bounded above by the edge average centered at its true conditional mean and divided by $s(\theta)$. This comparison variable has mean zero and second moment at most one. At $\theta=1$ take it equal to zero since $W=K$ surely. Integrate out the effects and use convexity of the square on the fixed average of the comparison variables. Cantelli gives (7). The minimizing $t$ may depend freely on $W$. Selecting kernels or panels after viewing $W$ needs separate calibration.

**Numerical use.** A lower bound on $Z$ suffices. On a subinterval $[l,u]$ minimize the quadratic $b$ at endpoints and its vertex if inside. For a nonnegative minimum divide by an upper bound on $s$ using $l$ in decreasing factors and $u$ in increasing ones. For a negative minimum use the reverse bounds where the denominator stays positive. An always valid lower bound on that subinterval is $-\sqrt{m(1-l^2)/d}$ since the empirical squared discrepancy is nonnegative. This also handles the final interval ending at one. Round outward for a certified computation.

[Exact checks](check.py) · [Output](check.txt) · [Replay](commands.sh)
