# Where a counterexample to the 57-inversion rule must lie

Take a uniform sample of 32 of 64 IDs from two fixed total orders, using
the same tie priority as in the population. Write $X$ for the number of
sampled disagreements. A population with Kendall $\tau<1/2$ has at
least 505 disagreements. Keep any 505 of them as the edges of a graph
$G$. Dropping edges only increases the chance of $X\le57$. Below, $X$
counts the sampled edges of this reduced graph.

Write $d_i$ for its degrees, $\bar d=1010/64$, and define
$$
 V=\sum_i(d_i-\bar d)^2,\qquad
 H=\sum_{\{i,j\}\in E(G)}(38-d_i)(38-d_j).
$$

**If $V\le9000$ or $H\ge0$, then $\Pr(X\le57)<0.049$.**
In particular a maximum population degree of at most 38 suffices.
Any counterexample at 5% must have $V>9000$ and $H<0$ on **every**
505-edge reduction. These are population conditions. Observing just
the sampled degrees cannot certify them. The [unrestricted count
question](pilot-cover.md) remains open.

For example, reverse the first 32 rows and exchange nine disjoint
adjacent pairs among the remaining rows. This makes $496+9=505$
inversions, $V=237295/16$, and all degrees are at most 31. Even the
clique alone needs 31 rows to cover its edges. Conversely, eight
universal rows followed by a star with 29 leaves on the remaining
vertices give $V=339119/16$ and $H=-306059$. Move the last eight
rows to the front in descending order and move the last remaining row
ahead of the preceding 29. The [nine-row cover bound](pilot-cover.md)
handles that case.

## Pair a sample with its complement

Put $n=64$, $m=505$, $p_j=\binom{32}j/\binom nj$ and
$\Delta=mp_2-57$. Let $\epsilon_i$ be 1 on a uniform sample and $-1$
elsewhere. Set $z_i=d_i-\bar d$, $\rho=-1/(n-1)$ and
$\theta=3/((n-1)(n-3))$. Expanding the two inclusion indicators of
each edge gives
$$
 X=mp_2+Y+Q,\qquad
 Y=\tfrac14\sum_i z_i\epsilon_i,\qquad
 Q=\tfrac14\sum_{\{i,j\}\in E}(\epsilon_i\epsilon_j-\rho).
$$
Complementation changes the sign of $Y$ and preserves $Q$. The two
sample counts in the pair are therefore $mp_2+Q\pm |Y|$.
Also $2Y=\sum_{i\text{ sampled}}d_i-m$ is an integer in $[-m,m]$.

For parameters $a,c>0$, $b\ge0$ and $s,t$, use
$$
 F(y,q)=a(y^2-s)^2+c\big(q-b(y^2-t)\big)^2.
$$
If at least one member of the pair passes, $Q\le-\Delta+|Y|$.
If both pass, $Q\le-\Delta-|Y|$. Minimizing the second square
on each of these half-lines shows it suffices to check
$$
 a(y^2-s)^2+c\big(\Delta\pm y+b(y^2-t)\big)_+^2
 \ \ge\ \begin{cases}1/2&\text{for the minus sign},\\
                      1&\text{for the plus sign}.\end{cases}
$$
Check $y=0,1/2,\ldots,505/2$. Then $F(|Y|,Q)$ bounds the fraction of
the pair passing. Its expectation bounds the pass probability.

| Interval for $V$ | $s$ | $t$ | $10^4 b$ | $10^6 c$ | $10^{10}a$ |
|---:|---:|---:|---:|---:|---:|
| 0 to 9000 | 300 | 0 | 0 | 1103 | 451 |
| 9000 to 13000 | 400 | 700 | 59 | 672 | 102 |
| 13000 to 16500 | 500 | 920 | 59 | 945 | 49 |
| 16500 to 24000 | 500 | 1050 | 31 | 3143 | 142 |

## Computing the expectation

Write $W=\sum z_i^4$, $B=\sum_{\{i,j\}\in E}z_i z_j$ and
$J=\sum_i d_i z_i^2$. The moments needed are
$$
\begin{aligned}
 M_2=\mathbb E Y^2&=(1-\rho)V/16,\\
 M_4=\mathbb E Y^4&=((3-6\rho+3\theta)V^2+(-2+8\rho-6\theta)W)/256,\\
 R=\mathbb E Q^2&=mp_2+m(m-1)p_4+(V+4m^2/n-2m)(p_3-p_4)
                 -(mp_2)^2-M_2,\\
 C=\mathbb E[QY^2]&=((1-2\rho+\theta)B+(\theta-\rho)J
                    -m(\theta-\rho^2)V/2)/32.
\end{aligned}
$$
Indeed, products of two and four distinct signs have expectations
$\rho$ and $\theta$. Multiply $\sum_i\epsilon_i=0$ by one sign and
then by three distinct signs and take expectations. Expanding the
fourth power and grouping multiplicities $4,31,22,211,1111$ gives,
before division by 256,
$W,-4\rho W,3(V^2-W),12\rho(W-V^2/2),\theta(3V^2-6W)$.
These use $\sum z_i=0$. For $R$, $Y$ and $Q$ are centered and
uncorrelated by complementation. Compute the variance of $X$ by
counting the $\sum_i d_i(d_i-1)$ ordered pairs of distinct incident
edges and the remaining disjoint pairs.

For $C$, fix an edge $ij$ in $Q$. Pair it with the unordered
off-diagonal terms of $Y^2$. Identical pairs, pairs sharing one
endpoint, and disjoint pairs have respective sign covariances
$1-\rho^2,\rho-\rho^2,\theta-\rho^2$. The sums of their products of
$z$'s are $z_i z_j$, $-(z_i+z_j)^2$ and
$-V/2+z_i^2+z_j^2+z_i z_j$. This gives the last formula.

By Cauchy–Schwarz $W\ge V^2/n$ and $J\ge V^2/(2m)$ since
$\sum_i d_i z_i=V$. Put $r=38-\bar d$. Expanding $H$ gives
$B=H+rV-mr^2$. Thus for the rows using $b>0$ and $H\ge0$ we
may substitute $B=rV-mr^2$ as a lower bound.
Use all three lower bounds in
$$
 a(M_4-2sM_2+s^2)+c\big(R-2bC+b^2(M_4-2tM_2+t^2)\big).
$$
They give an upper bound on $\mathbb E F$ by the signs in the
moment formulas. The first row is independent of $C$.
The expression is quadratic in $V$ and convex in each table row,
so its maximum on each interval is attained at an endpoint.
The affine expression for $R$ is positive at zero and negative
at 24000, excluding $V\ge24000$.

The [exact replay](pilot_projection.py) verifies both signs for all
506 values in each row, convexity and all eight endpoint bounds,
each strictly below 0.049. It compares the four moment formulas
with direct enumeration for every six-vertex graph and every
three-subset, and checks the examples. Run the file with Python 3.11
and the -B flag and compare with [the transcript](pilot_projection.txt).
No empirical outcomes enter the argument.
