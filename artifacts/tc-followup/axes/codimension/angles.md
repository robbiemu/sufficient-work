# Rounding two coordinates against several rows

This proves the planar lemma in [the supplied-width construction](README.md). Write $P=\pi/2$ and $J(x,y)=(-y,x)$. Every row of length at most one can first be normalized and then independently switched on with its length as probability. Switching a row off gives zero, and switching it on gives adjacent support of the proper sign. This preserves the factor and product means. Each nonzero private column can likewise be normalized and then switched on with probability equal to its length. Zero vectors stay zero.

Thus consider unit vectors. Up to a sign each is $u_t=(\cos t,\sin t)$ or $Ju_t$ for $0\le t\le P$. The sign and quarter turn act on labels as well. Write $s_t=\sin t$, $c_t=\cos t$, $r(t)=s_t+c_t-1$. Use three possible labels in this order,
$$
                 e=(1,0),\qquad f=(1,1),\qquad g=(0,1).
$$
The probabilities $1-s_t,r(t),1-c_t$ give the right scalar means. For two labels a determinant records disagreement with a sign. A dot product records agreement of at least one coordinate when simultaneous $f$ is excluded. In that case the only way to get zero is a pair $e,g$ in either order.

## The determinant

Draw $0\le L\le H\le P$ with density $\sin(H-L)$ off the diagonal and density $r(L)$ on the diagonal, relative to $dL\,dH$ and $dL$ respectively. The marginal densities are $\cos L$ and $\sin H$, so this is a probability law. The label $W_t$ moves from $e$ to $f$ at $L$ and to $g$ at $H$. This gives the preceding marginals. For $a\le b$ the joint table of $W_a,W_b$, with $\delta=\sin(b-a)$, is
$$
 K(a,b)=
 \begin{pmatrix}
 1-s_b & \delta-c_a+c_b & s_b-s_a-\delta+c_a-c_b\\
 0 & s_b+c_a-1-\delta & \delta-s_b+s_a\\
 0 & 0 & 1-c_a
 \end{pmatrix}.                                                   \tag{1}
$$
Indeed the middle diagonal cell integrates the off-diagonal density on $L\le a\le b\le H$ for $a<b$. The other entries follow from the marginals and the order. At $a=b$ use continuity. Thus $\det(W_a,W_b)$ is either zero or one with mean $\sin(b-a)$. Reversing the angles negates the sign. Any number of first-quadrant weight rows can therefore be used together with a private column $Ju_\theta$ by taking $JW_\theta$.

## The dot product for a common quadrant

Keep the same process for the rows. For each private angle $\theta$ we need a label $V$ such that every $W_t\cdot V$ is binary with mean $\cos(t-\theta)$. A finite list of row angles suffices. We will choose $V=f$ only on the diagonal $L=H$, so double hits never occur. We require

* $V=e$ only for $H\ge\theta$, with its mass at $H$ given by $\sin(H-\theta)\,dH$,
* $V=g$ only for $L\le\theta$, with its mass at $L$ given by $\sin(\theta-L)\,dL$.

These masses need only be correct in the bins cut out by the requested angles and $\theta$. They give the required marginals on $V$. If $t\ge\theta$, a zero dot product occurs precisely at $V=e,H\le t$ up to null sets, with probability $1-\cos(t-\theta)$. For $t\le\theta$ use $V=g,L\ge t$.

Set $a=\theta,b=P-\theta$. Off the diagonal assign $V=e$ when $L>\theta$ and $V=g$ when $H<\theta$. At $H=\theta+y$ the remaining demand for $e$ per unit length is $\sin y-(1-\cos y)=r(y)$. At $L=\theta-x$ the corresponding demand for $g$ is $r(x)$. The crossing rectangle has $0<x<a,0<y<b$ with mass
$$
                         k(x,y)=\sin(x+y).
$$
Allocate each bin pair's entire mass to its two endpoints, using the row bin for $g$ and column bin for $e$. Fill any leftover demands from the diagonal on the corresponding sides of $\theta$, with capacities $r(a-x),r(b-y)$. Use $f$ on the remaining diagonal mass.

### The two cut tests

All integrals below are over the indicated bins or their unions. Denote $\int_{X\times Y}k$ by $k(X,Y)$ and integrals over one coordinate by a single integral sign. At each endpoint the upper capacity is its demand $r$, and the lower capacity is demand minus available diagonal mass, clipped below at zero. The elementary bounded-circulation test gives exactly two conditions. Every rectangle needs enough upper capacity on its endpoints. Every set of endpoints needs enough incident mass to meet its lower capacities. Indeed, give each bin pair a vertex with fixed inflow equal to its mass, unlimited transfer to its two endpoints and bounded return from the endpoints to the source. For the upper test include all pair vertices whose endpoints are inside the cut. For the lower test use all pair vertices touching the designated endpoints. Negative lower bounds can be used in checking the latter for all sets, since deleting an endpoint with a negative bound only strengthens the test. This is the [same flow criterion](../hyperplane/cuts.md#flow-test-for-one-column) as for one row.

**Lower capacities.** Writing incident mass as the sum of the two marginal masses minus the rectangle mass gives
$$
 k(X,Y)\le
 \int_X \big(\cos(a-x)-\sin x\big)\,dx+
 \int_Y \big(\cos(b-y)-\sin y\big)\,dy .                           \tag{2}
$$
For example the $x$ marginal is $\cos x-\sin(a-x)$, from which we subtract $r(x)-r(a-x)$. Change variables to $u=a-x,v=b-y$. The kernel becomes $\cos(u+v)\le\cos u\cos v$. Let $A,B$ be the integrals of $\cos u,\cos v$ on the two sets. The corresponding sine integrals are at least $A^2/2,B^2/2$. Indeed, under $w=\sin u$, the sine integral dominates the integral of $w\,dw$ over a set of length $A$. With $p=\sin a,q=\cos a$, the right side of (2) is at least
$$
              (1-p)A+(1-q)B+q A^2/2+p B^2/2 \ \ge\ AB.
$$
Use $A,B\le1$ and $\sqrt{pq}\ge p+q-1$.

**Upper capacities.** We require
$$
                      k(X,Y)\le\int_X r(x)\,dx+\int_Y r(y)\,dy.     \tag{3}
$$
Now use $A,B$ for the integrals of cosine over $X,Y$ in the original variables, and $U,V_0$ for the sine integrals. The excess of the left side over the right is
$$
 \int_X (1-\cos x)-(1-B)U
      +\int_Y (1-\cos y)-(1-A)V_0.                                \tag{4}
$$

If $A\ge1/2$ the worst $Y$ is the entire interval. Indeed the integrand for adding $y$ to $Y$ is $1-(1-A)\sin y-(1-U)\cos y\ge0$. To see this, $U\ge1-\sqrt{1-A^2}$ by integrating $w/\sqrt{1-w^2}$ over a set of length $A$ after $w=\sin x$. Thus $(1-A)^2+(1-U)^2\le2-2A\le1$. Exchange the roles when $B\ge1/2$.

For both full intervals (3) holds since the two sides are $r(a)$ and $2-\pi/2$, and $\sqrt2-1<2-\pi/2$. If just the short interval $[0,a]$ is full with $\sin a<1/2$, the integrand for adding $y$ is $1-\cos(a+y)-\sin y$. It is convex, has endpoint values $1-\cos a$ and is nonpositive at $b/2$ because $b\ge\pi/3$. Its positive part therefore integrates to at most $b(1-\cos a)/2$ by the two chords. This is at most $\int_0^a r(x)\,dx\ge (1-a/2)(1-\cos a)$, using convexity of $1-\cos x$. These arguments and symmetry cover every case with $\max(A,B)\ge1/2$.

It remains to treat $A,B\le1/2$. Assume $a\le b$. The first two terms in (4) sum to at most
$$
           -\big(1/2-\tan(a/2)\big)U\le -A^2/25 ,
$$
since $U\ge A^2/2$ and $\tan(a/2)\le\sqrt2-1$. The last two terms are bounded above by integrating the positive part of $\sin y\,(\tan(y/2)-1+A)$. With $w=\tan(y/2)$ use $\sin y\le1$ and $dy\le2\,dw$. This costs at most $(A-h)_+^2$ for $h=1-\tan(b/2)$. In fact $h\ge4A/5$. For $p=\sin a>0$ and $q=\cos a$,
$$
        \frac{p-h}{p}=\frac{pq}{(1+p)(1+q)}\le\frac15
$$
by $pq\le1/2$ and $p+q\ge1$, and $p\ge A$. The zero case follows directly. This proves (3).

The finite flow now supplies the requested label. Inside each bin pair use the corresponding fractions of its mass, and likewise on the diagonal. Choices for all private columns can be joined given $(L,H)$. Equivalently one can condition every column on the finite list of weight labels. This finishes the case in which signs make all weight rows nonnegative.

## Two rows in different quadrants

Use unit rows $u_a,Ju_b$. The private columns may be any signed $u_\theta$ or $Ju_\theta$. We can take
$$
                     0\le a\le b,\qquad a+b\le P.
$$
A common quarter turn, a sign and a row exchange interchange $a,b$. Reflecting the two coordinates and restoring a row sign complements both angles. All these operations preserve the scalar rounding rules.

Choose labels $W_a,W_b$ for the two unsigned directions with joint table $D$, and transmit $W_a,JW_b$. Set
$$
 \begin{aligned}
 m&=1-\cos(a-b),\qquad z=(1-c_a)(4-3c_b-s_a)/4,\\
 j&=3-s_a-c_a-s_b-c_b-m-z,\\
 D&=\begin{pmatrix}
 j&1-s_a-j-m&m\\
 1-s_b-j&0&1-c_b-m-z\\
 0&1-c_a-z&z
 \end{pmatrix}.                                                    \tag{5}
 \end{aligned}
$$
The marginals have the required form. The certificate below proves nonnegativity and compatibility for every private angle. In particular the table is fixed before any private column is chosen.

For a private $u_\theta$, call $W_a$ the dot-product label and $W_b$ the determinant label. Use angles $A=a,B=b$ in this order. For a private $Ju_\theta$ swap the roles and transpose $D$. The determinant acquires a sign as appropriate. If $\theta<B$ complement $A,B,\theta$ and reverse both label orders in the current table, tracking the determinant sign. Thus it suffices to cover $B\le\theta\le P$. Require the determinant label and private label to have table $K(B,\theta)$ in (1). It remains to couple to the dot-product label so that $f,f$ is forbidden and the mass of opposite singles is $1-\cos(A-\theta)$.

For each value $i$ of the determinant label let $p$ be column $i$ of the current $D$ and $q$ row $i$ of $K$, of common mass $h$. They can be joined avoiding $f,f$ precisely when $p_f+q_f\le h$. Write
$$
 \ell_i=\max(0,p_e+q_g-h,p_g+q_e-h),\qquad
 k_i=\max(0,p_e+q_e-h,p_g+q_g-h).
$$
The attainable interval for opposite singles here is
$$
                   [\ell_i,\ h-p_f-q_f-k_i].                       \tag{6}
$$
Indeed forbidding the two opposite singles as well as $f,f$ deletes a permutation from a complete three-by-three graph. Its only possible Hall deficiencies occur at singletons, and at most one can be positive. Send that forced excess along its own missing edge, then the remaining masses pass all singleton tests. The two unaffected singleton sums each fit because together they equal the new total. The same argument minimizing equal singles gives $k_i$. Total single-single mass is fixed. Convex combinations fill the interval.

For completeness [mixed.py](mixed.py) proves the remaining inequalities using exact integer coefficients. For each of four choices of swap and reflection it checks the eighteen entries of $D,K$, the three forbiddances, and all $3^3$ linear choices in each sum of maxima for
$$
             \sum_i\ell_i\le 1-\cos(A-\theta)
                   \le 1-r(A)-r(\theta)-\sum_i k_i .              \tag{7}
$$
This is a finite polynomial proof over the full domain. To reproduce it take $x,y,w\ge0$ and write the half-angle tangents for $a,b$ as $p/q,r/t$ where
$$
 p=x,\quad q=1+(1+\sqrt2)x,\quad
 r=p(q+p)+yq(q-p),\quad t=q(q+p)(1+y).
$$
The first ratio covers $0$ to $\tan(P/4)$ and the second interpolates from $p/q$ to $(q-p)/(q+p)$. For the current $B$ take its numerator and denominator $u,v$ from these pairs, changing to $v-u,v+u$ on reflection. Use $(u+w)/(v+w)$ for $\theta$. Limits cover all endpoints. Each pair $(u,v)$ gives sine, cosine and denominator $(2uv,v^2-u^2,v^2+u^2)$. With these denominators $d_a,d_b,d_\theta$, multiply each inequality by $4d_a^2d_b d_\theta$. The resulting polynomial has degree at most two in $w$. Directly nonnegative coefficients suffice in 269 cases. In the remaining 31 write it $a_0+b_0w+c_0w^2$ and discard positive coefficients of $b_0$ to obtain $b_-$. In all cases $a_0,c_0,4a_0c_0-b_-^2$ have nonnegative coefficients in $x,y$. Thus the polynomial is nonnegative for $w\ge0$. Coefficient signs in $\mathbb Z[\sqrt2]$ use integer comparisons and squaring only for opposite signs.

Consequently (6) supplies the required conditional draw for each private column. All columns use the same two weight labels. This proves the planar lemma for two arbitrary rows.
