# A clipped three-channel product can need quadratically many budget segments

In the binary setting of [the shared-factor note](shared-correlated.md), the $O(m^2)$ bound on the number of segments of the exact expected-loss frontier is sharp in order. This holds with $m$ shared rows, inner dimension three, a single column in each input, identity transforms, and all source entries bounded by two. We give a separate pointwise lower certificate for every segment counted below.

## Matrices realizing the required row costs

Use fixed ternary words with each block clipped to $[-1,1]$ and rounded adjacently with its clipped mean. Store $5(m+2)$ bits, one five-bit word per three-coefficient row or input. The encoder may couple every rounding bit, and reuses the same realization of all the rows. Fix

$$
 B_1=(1/2,1,0)^\top,\qquad B_2=(1/2,0,1)^\top .
$$

Each input has one fair bit $Y_t$. A weight row has a first bit $X_i$ with prescribed probability $p_i\le1/2$. Prescribe two positive weights $w_{it}\le1$. Each task has a preferred event $E_{it}$, either $Y_t=1$ or $Y_t=0$. Set $z_{it}=(1+w_{it})/2$ for preference one and $(1-w_{it})/2$ for preference zero. With $h_{it}=z_{it}-p_i/2$ define the raw row

$$
 A_{i,:}=(p_i,h_{i1}+\operatorname{sgn}h_{i1},h_{i2}+\operatorname{sgn}h_{i2}),
 \qquad \operatorname{sgn}0=0 .
$$

The last two entries have absolute value at most two and clip to their signs. The entry error is $X_iY_t-z_{it}$. Its expected square equals

$$
 z_{it}^2-w_{it}p_i\,\mathbf1_{\{E_{it}\text{ prefers one}\}}
 + w_{it}\Pr(X_i=1,E_{it}^c).
$$

Each event has probability $1/2\ge p_i$, so the first two terms give the separate row minimum. Denote the task sums of these minima by $\beta_t$.

## An alternating family of supporting directions

Choose $K\ge2$ and $P\ge1$, with $m=K+P$. Put $\tau=1/(4K)$ and $\varepsilon=1/(P+1)$. Let $S(0)=0$, $S(i)=(-1)^{i+1}$ for $1\le i\le K$. Interpolate linearly and extend constantly beyond $K$. Define $b_i=S(i)-S(i-1)$, $b_{K+1}=0$, and $d_i=b_i-b_{i+1}$. Comparing slopes and the value at zero gives

$$
 S(\lambda)=\sum_{i=1}^K d_i\min(\lambda,i),\qquad 0<|d_i|\le4 .
$$

Use $E_{i1}=\{Y_1=1\}$ for every row.

* The first $K$ rows have $p_i=1/2$, $w_{i1}=\tau |d_i|i$, $w_{i2}=\tau |d_i|$. They prefer $Y_2=0$ if $d_i>0$ and $Y_2=1$ otherwise.
* The last $P$ rows, indexed by $j=1,\ldots,P$, have $p_{K+j}=a_j=j/[2(P+1)]$, both weights $\tau\varepsilon$, and preference $Y_2=1$. Write $a_0=0$ and $a_{P+1}=1/2$.

For fixed $q=\Pr(Y_1=Y_2=1)$ the first rows have shortfalls $q$ for $d_i>0$ and $1/2-q$ otherwise. The last rows have shortfalls $(a_j-q)_+$. The weighted minimum with $\lambda\ge1$ consequently equals

$$
 \min(D_1+\lambda D_2)=\beta_1+\lambda\beta_2+
 \tau\left[C(\lambda)+\min_{0\le q\le1/2}
 \left\{S(\lambda)q+\varepsilon\sum_{j=1}^P(a_j-q)_+\right\}\right],
$$

where $C(\lambda)=\sum_{d_i<0}|d_i|\min(\lambda,i)/2$. This follows either from the binary split formula or directly by putting each row bit on its higher-weight preferred event first.

For every $r=1,\ldots,K-1$ and $j=0,\ldots,P$ there is exactly one $\lambda\in(r,r+1)$ with $S(\lambda)=\varepsilon(P-j)$. The objective inside braces is then constant and minimal on $[a_j,a_{j+1}]$. Every such direction supports a **nondegenerate** segment. Indeed, keep the two endpoint values of $q$ fixed in the displayed weighted cost. Near that $\lambda$ each endpoint cost is affine since the row preferences in descending weighted order stay the same. Its slope is the attained $D_2$. The absolute difference of slopes is

$$
 \tau |S'(\lambda)|(a_{j+1}-a_j)=\tau/(P+1)>0.
$$

Distinct positive supporting weights give distinct efficient segments. Hence there are at least $(K-1)(P+1)$ segments. Taking $K$ and $P$ comparable proves the quadratic lower bound. It is a bound on the size of an explicit frontier, without a lower bound on the time for a single budget query.

## Direct lower certificates and attainment

At the direction specified by $r,j$ put $u_i=\min(w_{i1},\lambda w_{i2})$ on all first $K$ rows and the last rows with index greater than $j$. Put $u_i=0$ elsewhere. The total $u_i$ among rows preferring $Y_2=0$ equals the total among rows preferring $Y_2=1$, by the equation defining $\lambda$. Write $H$ for that common total. On every realization,

$$
 X_i\left[w_{i1}\mathbf1_{E_{i1}^c}+\lambda w_{i2}\mathbf1_{E_{i2}^c}\right]
 \ge u_i(X_i-\mathbf1_{E_{i1}\cap E_{i2}}).
$$

Summing the subtracted terms gives $H Y_1$ regardless of $Y_2$. Taking expectations certifies $D_1+\lambda D_2\ge\beta_1+\lambda\beta_2+\sum_i u_i p_i-H/2$ using only the prescribed bit marginals.

To attain both endpoints take $q=a_j$ or $a_{j+1}$ with fair input bits. On each of the first $K$ rows set $X_i$ to the indicator of the preferred event of the more heavily weighted task. On the last rows place $a_l$ mass first in state $11$ and then in state $01$, selecting fractions conditionally when needed. This gives equality above. Mixing the two endpoint laws attains every intervening budget with that lower certificate.

Run `python3 -B check_segments.py`. The standard-library replay constructs the actual clipped matrices, checks the supporting inequalities on every joint bit tuple, and evaluates both conditional policies with exact fractions. It checks $2,6,12,15$ distinct segments for $(K,P)=(2,1),(3,2),(4,3),(4,4)$ respectively. The last case checks 1,024 tuples for each of the 15 supporting lines. It makes no assertion that these counted segments exhaust the frontier for an individual example.
