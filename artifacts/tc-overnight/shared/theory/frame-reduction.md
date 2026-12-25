# Approximating a partial isometry by disjoint coordinate rotations

Use $f(x)=\cos x+\sin x-1$ on $[0,\ell]$, $\ell=\pi/4$, $d=\sqrt2-1$, and the definitions in [the budget note](deterministic-planes.md). All terminating decimals in this proof denote exact rational numbers.

**Frame reduction.** Let $M$ be a real partial isometry of rank $r$. There is a subspace $S'\subseteq\operatorname{im} M$ of some dimension $k$ and a matching $W$ of that dimension with
$$
 \operatorname{cost}(W)+\operatorname{dist}(W,S')+d(r-k)
 \le\|M\|_{1,e}-r . \tag{1}
$$
The distance is the sum of ordinary principal angles. A matching has a basis of unit vectors on disjoint supports of size one or two. Its cost is the sum of $f$ on the angles of those vectors to the nearest coordinate line. The proof allows any number of columns, including redundant columns.

## Paying for angular errors one basis vector at a time

Use the function
$$
 \Lambda(\theta)=
 \begin{cases}
 \theta & 0\le\theta\le .4,\\
 .4+(\cos^2(.4)-\cos^2\theta)/\sin(.8)&.4\le\theta\le\pi/2 .
 \end{cases}
$$
As a function of $t=\cos^2\theta$ this is a concave majorant $L(t)$ of $\arccos\sqrt t$. Indeed the latter is concave for $t\ge1/2$ and convex for $t\le1/2$. The continuation by its tangent at $\cos^2(.4)$ dominates also on $[0,1/2]$, since the value of the tangent at zero is $.4+\cot(.4)/2>\pi/2$. The slopes of $L$ are at most $-\lambda$ where $\lambda=1.39<1/\sin(.8)$.

For an orthonormal basis $w_j$ of $W$, and $P$ the projection onto $S'$ of the same dimension,
$$
 \operatorname{dist}(W,S')\le\sum_j L(\|P w_j\|^2).
$$
Indeed the squared principal cosines are the eigenvalues of the compression of $P$ in that basis. Apply the concave majorant and Jensen's inequality to its diagonal entries, which are averages with a doubly stochastic matrix of squared orthogonal entries. Thus a unit vector in $S'$ making an acute or right angle $\theta$ to $w_j$ bounds its charge by $\Lambda(\theta)$. Any improvement $u$ in the lower bound for $\|P w_j\|^2$ saves at least $\lambda u$.

## Selecting columns

We may rotate the columns of $M$ to minimize its entrywise norm, by compactness. This operation preserves the image, and it suffices to prove (1) for this smaller norm. For column $x$ write $Q=\|x\|_2^2\le1$. Select it if $\|x\|_1<\sqrt2 Q$. Its largest absolute entry exceeds $1/\sqrt2$ by $Q\le\|x\|_\infty\|x\|_1$. Thus it has a unique pivot, and distinct selected columns have different pivots since every row has squared norm at most one. Each selected column, normalized to unit length, has $\ell_1$ norm below $\sqrt2$ and the pivot exceeds the absolute sum of the other entries. So the pivot block is strictly column diagonally dominant and the selected columns are independent. Write $k$ for their number and $S'$ for their span.

An unselected column costs $\|x\|_1-Q\ge dQ$. Since $\sum Q=r$, it suffices to meet the budget
$$
 C=\|x\|_1-1+\sqrt2(1-Q)<d
$$
on average over the selected columns, meaning that the sum of their $C$ values bounds the total matching cost plus angular distance. Indeed this leaves $d(r-k)$ from $\|M\|_{1,e}-r$. The empty selection is allowed.

Index the selected columns by their pivots, choose pivot signs positive, and put
$$
 v_j=x_j/\sqrt{Q_j},\qquad \rho(v)=\|v\|_1/\|v\|_2,\qquad
 D_j=\rho(v_j)-1,\quad B_j=C_j-D_j,\quad \gamma_j=(1-Q_j)/Q_j.
$$
We use the following facts, suppressing $j$ where convenient.

1. Since $M^\top M$ is a projection, positivity of its complement gives
$$
 |\langle v_i,v_j\rangle|\le\sqrt{\gamma_i\gamma_j}\qquad (i\ne j).
$$
2. Selection gives $\rho(v)<\sqrt{2Q}$, so
$$
 B=(1-Q)\left(\sqrt2-\frac{\rho(v)}{1+\sqrt Q}\right)
 \ge\frac{\sqrt2(1-Q)}{1+\sqrt Q}\ge\frac{1-Q}{\sqrt2}.
$$
3. Two selected columns cannot have nonzero entries of opposite signs in the two transposed off-diagonal positions of their pivot block. Otherwise rotate those two columns toward decreasing both absolute entries. Their one-sided derivative sums to minus the sum of their two pivots. All remaining entries together have derivative bounded above by the sum of the two nonpivot absolute sums, strictly less than that sum of pivots. This contradicts the minimal right rotation. The signs here refer to the original selected columns with positive pivots, so normalization makes no difference.

## Active columns and their secondary coordinates

For each selected unit vector $v$ with pivot $e_j$ put $c=\cos\theta=v(j)$ and $s=\sin\theta$, $0\le\theta<\ell$. If $C\ge\Lambda(\theta)$ leave this column's target at the pivot. Its budget is sufficient. Call the other selected columns active. For such a column $s>0$. Write $v=c e_j+s u$, with $u$ a unit tail, and put
$$
 H=\|u\|_1-1,\qquad D=f(\theta)+sH,\quad
 A=\Lambda(\theta)-f(\theta),\qquad A_*=\min(d,\Lambda(\theta))-f(\theta).
$$
Then $B+sH<A_*$. The following bounds apply also to any unit vector with $D<\min(d,\Lambda(\theta))$, by taking $B=0$ and $Q=1$ in the scalar estimates.

* $A_*<.1$, $A_*\le.60s^2$ and $H<1/4$.
* If $\omega$ is the angle from $u$ to its nearest signed coordinate $e_l$ up to sign, then $\omega<.3$. Write $v=c e_j+b e_l+r_0$ allowing either sign of $b$, and put $R=\|r_0\|_1$, $u_0=\|r_0\|_2$. Then
$$
 |b|=s\cos\omega,\quad u_0=s\sin\omega,\quad R<.295s,\quad
 R\le T=.121,\qquad
 sH\ge R-.512 R^2/s\ge .84R .
$$
* $\gamma\le1/6$, and $B\ge b_0\gamma$ with $b_0=.60$ below $.40$, $.63$ on $[.40,.43)$ and $.64$ at or above $.43$. In particular
$$
 \tau^2=s^2-\gamma-2u_0^2>0 .
$$

Here are details of the bounds. The ratio $A/s^2$ increases on $(0,\ell]$. For the part $(\theta-f(\theta))/s^2$, the sign of its derivative is the sign of $(1+c)s+(1-c)^2-2c\theta\ge0$, using $s/\theta\ge(1+c)/2$ by concavity of cosine. For the part $(\Lambda(\theta)-\theta)/s^2$ above $.4$, the numerator is convex, vanishes with its derivative at $.4$, and $s\ge\theta c\ge 2(\theta-.4)c$. Thus $A_*/s^2\le A(.42)/\sin^2(.42)<.60$ up to $.42$, while $(d-f(\theta))/s^2$ decreases beyond $.42$. Also $A_*$ is bounded above by the larger of $A(.415)$ and $d-f(.415)$, both below $.1$, using increase of $A$ and decrease of $d-f$.

For $H<A_*/s$, up to $.42$ use
$$
 A/s\le \frac{3\theta+\theta^2}{6-\theta^2}
        +\frac{(.02)^2}{\sin(.4)}<1/4.
$$
This follows from the elementary sine and cosine bounds and $0\le\Lambda(\theta)-\theta\le(\theta-.4)^2$ above $.4$, by the second derivative. Beyond $.42$ use the decreasing $(d-f(\theta))/s$. Now $1+H\ge1/\|u\|_\infty$ gives $\omega<\ell$, so $H\ge f(\omega)$ by taking the Euclidean length of the remaining tail. Since $f(.3)>.25$, one has $\omega<.3$. Then $R=s(H+1-\cos\omega)<.295s$ and $sH=R-u_0^2/(s+|b|)\ge R-.512R^2/s$. This proves the bound by $.84R$. Up to $.42$ use $.295\sin(.42)<T$. Thereafter use $R\le(d-f(.42))/.84<T$.

Finally $B<.1$ entails $Q>1-.1\sqrt2$, so $B\ge Q\gamma/\sqrt2\ge.60\gamma$ and $\gamma\le1/6$. Also $Q>(c+s)^2/2$, hence
$$
 B\ge\frac{\sqrt2 Q}{1+\sqrt Q}\gamma
 \ge \frac{(c+s)^2}{\sqrt2+c+s}\gamma .
$$
This supplies the other two values of $b_0$. From $.60\gamma+.84R<.60s^2$ and $R\le T$ one obtains $\tau^2>0$.

**An active secondary coordinate cannot be a selected pivot.** Suppose $v_j$ has secondary coordinate $i$ which is the pivot of $v_i$. By the sign restriction on off-diagonal entries, the contributions to the dot product from rows $i,j$ do not cancel. Thus
$$
 |\langle v_i,v_j\rangle|
 \ge s_j(c_i\cos\omega_j-s_i\sin\omega_j)
 \ge (c_i-s_i)s_j\cos\omega_j.
$$
But $\gamma_i\le(c_i-s_i)^2/(c_i+s_i)^2$ by selection, even if $i$ is inactive, and $\gamma_j<s_j^2\cos^2\omega_j$ by $\tau_j^2>0$. This contradicts the dot product bound.

## A single active vector

For every unit vector $v$ with $D=\|v\|_1-1<d$, there is a unit vector $w$ supported on its two largest coordinates with
$$
 f(\alpha)+\Lambda(\angle(v,w))\le D, \tag{2}
$$
where $\alpha$ is the angle of $w$ to its nearer coordinate line. If $\Lambda(\theta)\le D$, the pivot itself works. Otherwise use the active bounds above. Put $a=f'(\theta)=c-s$, $z=\omega s$ and $\alpha=\theta-za$. This is nonnegative since $z\le.3\theta$. Rotate the pivot by $\alpha$ toward the signed secondary coordinate. To bound the angle to $v$, interpolate its polar angle linearly from $\theta$ to $\alpha$ over unit time while the tail moves at constant speed along the arc of length $\omega$. At time $t$ the squared speed is
$$
 (za)^2+\omega^2\sin^2(\theta-tza)
 \le z^2[a^2+(1-t\omega ac)^2].
$$
The length is bounded by the square root of the integrated squared speed. This is at most $z\sqrt2<.4$, so $\Lambda$ does not change the angle bound. Since $\omega ac\le.3$, the length is also at most $z(1+(a^2-.9\omega ac)/2)$.

We have
$$
 a^2(1+z)+.9\omega ac\ge\omega(1+\omega/3).
$$
For $\theta\le\arctan(1/2)$, $a^2\ge1/5$ and $ac\ge2/5$. Below $.4$ use $a^2\ge1-\sin(.8)>.28$. From $.4$ up to $\arctan(1/2)$ use $s\ge3/8$ and $.2\ge(.74-.075)\cdot.3$. Above $\arctan(1/2)$ one has $H<(d-f(\theta))/s\le\sqrt{10}-3<1/6$, so $\omega<3/16$ since $f(x)\ge.9x$ up to $3/16$. Then
$$
 a^2=(d-f(\theta))(\sqrt2+c+s)
 >((\sqrt{10}+3)/5)H\ge(27/25)\omega .
$$
This proves the displayed comparison. Using $f''\le-1$ and the length bound,
$$
 f(\alpha)+\Lambda(\angle(v,w))
 \le f(\theta)+z[1-(a^2(1+z)+.9\omega ac)/2]
 \le f(\theta)+sH=D,
$$
since $H\ge f(\omega)\ge\omega-\omega^2/2-\omega^3/6$. This proves (2).

## Several active columns sharing a secondary coordinate

Group the active columns by their secondary coordinate. Since no secondary coordinate is a selected pivot, each group may use that coordinate once without interfering with any other group. In a group retain a column $i$ with largest $\tau_i$. For the other columns $j$ use their original pivot axes as targets. If there are no others, apply (2) directly. For each other $j$ put
$$
 a_j=|v_i(j)|,\quad \beta_j=|\langle v_i,v_j\rangle|,\qquad \sum_{j\ne i} a_j\le R_i\le T .
$$
Here and below the sums are within this group. Writing both vectors as pivot plus secondary plus remainder gives
$$
 c_j a_j+c_i |v_j(i)|
 \ge |b_i b_j|-\sqrt{(\gamma_i+u_{0i}^2)(\gamma_j+u_{0j}^2)}
 \ge\tau_i\tau_j\ge\tau_j^2.
$$
The first inequality uses $\beta_j\le\sqrt{\gamma_i\gamma_j}$, Cauchy's inequality on the two residual norms and the expression for the dot product. The second follows by ordinary Cauchy on the two-vectors with coordinates $\tau$ and $\sqrt{\gamma+u_0^2}$, whose lengths are $|b|$. Consequently, now suppressing $j$,
$$
 s^2\le ca+R+2R^2+\gamma,\qquad
 b_0\gamma+.84R\le d-f(\theta). \tag{3}
$$
These imply $\theta<.48$. Indeed $b_0(1+2R)\le.84$. At or above $.48$ we would have
$s^2\le c T+(d-f(\theta))/.64$, false at $.48$ and thereafter.

The squared projection of the target $e_j$ onto $S'$ is at least $c_j^2+(a_j-c_j\beta_j)^2$. To see this, first project onto $v_j$, then use the component of $v_i$ perpendicular to $v_j$, whose norm is at most one. Thus the amount by which its angular charge can exceed its budget $C_j$ is bounded above by
$$
 A-b_0\gamma-R+.512 R^2/s-\lambda(a-c\beta)^2 . \tag{4}
$$

We free part of column $i$'s budget by using the representative
$$
 w=v_i-\sum_{j\ne i} v_i(j)v_j/c_j\quad\text{in }S'.
$$
Write $w=v_i+z$, $p=\langle v_i,z\rangle$, $N=\|w\|_2$. Then
$$
 \|w\|_1\le\rho(v_i)-\sum_{j\ne i}a_j(1-(s_j+R_j)/c_j),\qquad
 p\ge-\sum_{j\ne i}a_j\beta_j/c_j .
$$
The first inequality follows by canceling the specified pivot entries and then adding the other entries by the triangle inequality. We have $\rho(w)<\sqrt2$ since $N\ge1+p$ and $1-(s_j+R_j)/c_j>\sqrt2\beta_j/c_j$ by $\theta_j<.48$, $R_j\le T$ and $\beta_j\le1/6$. The largest two coordinates of $w$ still belong to the pivot and secondary positions of $i$. Indeed the total absolute size of the added nonpivot terms from the other columns is at most $.66R_i$. The secondary stays at least $(\cos(.3)-.66\cdot.295)s_i$ in magnitude, the pivot at least $1/\sqrt2-.66T$, and all other entries together at most $1.66\cdot.295s_i$.

We can thus apply (2) to $w/N$ for the retained target, at total charge at most $\rho(w)-1$. Since $\|z\|_2\le T/\cos(.48)$ and $|p|\le\sum_{j\ne i}a_j\beta_j/c_j\le T/(6\cos(.48))$, the denominator $N+1+p$ is at most $2+7T/(6\cos(.48))<1/.44$. Thus
$$
 N=1+p+\frac{\|z\|_2^2-p^2}{N+1+p}\ge1+p+.44(\|z\|_2^2-p^2).
$$
The off-diagonal terms of $\|z\|_2^2$ in absolute sum are bounded by $(\sum a_j\sqrt{\gamma_j}/c_j)^2\le T\sum a_j\gamma_j/c_j^2$, and $p^2$ by $\gamma_i$ times the same bound. Using $1\le\rho(w)<\sqrt2$ in $\rho(v_i)-\rho(w)=\rho(v_i)-\|w\|_1+\rho(w)(N-1)$, the available saving $C_i-(\rho(w)-1)$ is at least the sum over $j\ne i$ of
$$
 a\left(1-\frac{s+R}{c}-.74 T\frac{\gamma}{c^2}\right)
 +.44\frac{a^2}{c^2}
 -\sqrt2\,a\beta/c +\frac{.60a\beta^2}{T\gamma}. \tag{5}
$$
Here $.44\sqrt2(1+1/6)<.74$. The final terms summed over the group are covered by $B_i\ge.60\gamma_i$ since $\beta_j^2\le\gamma_i\gamma_j$ and $\sum a_j\le T$. Interpret the quotient as zero when $\gamma=0$, which forces $\beta=0$.

It remains to show that (5) is at least (4). The scalar comparison below proves this. Summing over groups and using the angular majorant for the orthonormal targets then proves (1).

## Scalar comparison and exact certificate

Continue with $0<\theta<.48$ for one of the columns $j$ in (3). Let
$$
 E=.74T,\quad K=.60/T,\quad
 D_0=\lambda+.44/c^2,\quad C_0=(2\lambda c+\sqrt2/c)^2/4 .
$$
Completing the square in $\beta$ bounds (5) minus (4) below by
$$
 \Phi=(b_0-Ea/c^2)\gamma+D_0a^2
 -\frac{C_0a^2\gamma}{\lambda c^2\gamma+Ka}
 +(1-s/c-R/c)a+R-.512 R^2/s-A . \tag{6}
$$
Take the fraction as zero if its numerator and denominator vanish. This expression increases in all three variables $a,\gamma,R$ on
$$
 0\le a\le T,\qquad 0\le\gamma\le1/6,\qquad
 0\le R\le\min(.295s,T,(d-f(\theta))/.84).
$$
Indeed $c>.886$, $s<.462$, $C_0<4.5$ since $2\lambda c+\sqrt2/c$ increases in $c$ on $[.886,1]$. The absolute partial derivatives of the fraction in $\gamma,a$ are at most $C_0a/K$ and $2C_0\gamma/K$ respectively. The derivative in $\gamma$ of (6) is positive by $.60-ET/.886^2-4.5T/K>0$. The derivative in $a$ is at least $1-(.462+T)/.886-E/(6\cdot.886^2)-9/(6K)>0$. For $R$ use $1-T/.886-1.024\cdot.295>0$. Continuity handles endpoints.

Reduce the three variables toward zero until $s^2=ca+\gamma+R+2R^2$, preserving the upper bounds. Put $\gamma_0=s^2-ca=\gamma+R+2R^2$. Then $b_0\gamma_0\le d-f(\theta)$ by (3) and $b_0(1+2R)\le.84$. We claim $\Phi(a,\gamma,R)\ge\Phi(a,\gamma_0,0)$. Indeed its derivative in $\gamma$ is at most $b_0$, so the difference is at least
$$
 R\left[1-b_0-\tan^2\theta+
 \left(\frac{1+2R}{c^2}-2b_0-.512/s\right)R\right]. \tag{7}
$$
This uses $a/c\le(s^2-R-2R^2)/c^2$.

The script `certify_planes.py` checks (7) and the final cubic with rational enclosures. Here is the precise certificate. Subdivide $[0,.48]$ into intervals of length $.01$, using the value of $b_0$ on each open interval. Endpoints at which $b_0$ changes use the interval to their right. Let $s_-,s_+$ and $c_-,c_+$ denote lower and upper bounds for the sine and cosine on the interval. Let $r$ be an upper bound for $R$ there, obtained from $T$ and $(d-f(\theta))/.84$ at the left endpoint. The bracket in (7) is decreasing in $R$ since $(1+4T)/.886^2-1.2-.512/.462<0$. Up to $.35$, use $1/c^2\ge1$, $R\le T$ and $R/s\le.295$ to bound the bracket below by $1-.60-\tan^2(.35)-.20T-.512\cdot.295$. On the remaining intervals the script uses the lower bound
$$
 1-b_0-(s_+/c_-)^2+
 \big((1+2r)/c_+^2-2b_0-.512/s_-\big)r .
$$

Finally put $t=a/s^2$. The expression $\Phi(a,\gamma_0,0)/s^2$ equals
$$
 b_0-A/s^2+
 (1-s/c-b_0 c-E s^2/c^2)t
 +(D_0+E/c)s^2t^2-
 C_0 s^2t^2\frac{1-ct}{\lambda c^2(1-ct)+Kt}.
$$
Use the right endpoint bound $k_+$ for $A/s^2$ by monotonicity, and put
$$
 u=b_0-k_+,\quad v=1-s_+/c_--b_0c_+-E(s_+/c_-)^2,\quad
 w=(\lambda+.44/c_+^2+E/c_+)s_-^2,
$$
$$
 H=(2\lambda c_++\sqrt2/c_-)^2s_+^2/4,\qquad
 J(t)=\lambda c_-^2(1-c_-t)+Kt .
$$
A lower bound after multiplication by $J(t)>0$ is the cubic
$$
 P(t)=(u+vt+wt^2)J(t)-Ht^2(1-c_-t).
$$
For the negative term this uses that $z/(b z+Kt)$ increases in $z\ge0$ and decreases in $b>0$. The interval for $t$ ends at $1/c_-$. It starts at zero or the larger lower bound $(1-(d-f(\theta))/(b_0s^2))/c$ from $b_0\gamma_0\le d-f(\theta)$, evaluated conservatively at the left endpoint. For each of four equal subintervals $[a',b']$ the script verifies positivity of $P(a'),P(b')$ and
$$
 P(a')+(b'-a')P'(a')/3,\qquad
 P(b')-(b'-a')P'(b')/3 .
$$
These are the four cubic Bernstein coefficients on the subinterval. Their positivity proves positivity throughout by the nonnegative Bernstein basis. The script uses exact fractions and alternating Taylor bounds, giving bounds on the full intervals.


## A collision on three coordinates

To illustrate the adjustment, let $(c,s)=(12,5)/13$ and $(k,t)=(399,40)/401$. Consider the orthonormal columns $(c,-st,sk)$ and $(0,k,t)$. Both are active and use the third coordinate as their secondary coordinate. Their total excess is $176/401$. The first has larger $\tau$. Adding $st/k$ times the second to the first leaves $(c,0,s/k)$ and frees the second coordinate for its own pivot. The cost of the normalized adjusted line is at most $c+s/k-1$ since its pre-normalization length is at least one. The target plane contains that line and the second axis. The original plane shares the line, and the second axis has projection onto the original plane of length at least $k$, so the remaining principal angle is at most $\arctan(t/k)\le t/k$. The resulting total bound $2126/5187$ is below $176/401$. This example checks the adjustment on a given frame. It makes no assertion about the minimizing right rotation for this example.
