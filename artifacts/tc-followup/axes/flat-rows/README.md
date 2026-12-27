# A row bound for mixed principal cosines

Provisional partial result for [weighted reducing planes](../../plans/weighted-planes.md). Independent review pending. The proof includes a finite rational polynomial check.

Let $P,Q$ project onto two real subspaces $S,T$ of any ranks in the same finite-dimensional Euclidean space. In the given output coordinates set
$$
 D(S)=\sum_j\|Pe_j\|-\dim S,\qquad
 F(S,T)=\sum_i(c_i+s_i-1)
$$
where $c_i,s_i$ are the cosines and sines of the paired ordinary principal angles. Unpaired dimensions contribute zero.

**Claim.** At every choice of axes,
$$
 D(S)+D(T)\ \ge\ F(S,T)
 \quad\text{if every } c_i\in[0,3/5]\cup\{1\}. \tag{1}
$$
The angles can all differ. The cutoff uses ordinary principal angles before folding. The earlier [common-angle proof](../row-cost/notes.md#restoring-a-rank-constraint-for-a-common-angle) with its [repair](../../reviews/row-cost/review.md#repair-of-the-common-angle-step) permits larger identical cosines. The [graph test](../../reviews/cap-interlace/graph.md) depends on the axes. Here one rank bound at each of a nested family of thresholds works simultaneously across different cosines.

## Reduction to one row

Use principal unit vectors $u_i,v_i$ for the positive cosines. They identify orthogonal planes when $c_i<1$ and single lines at $c_i=1$. Treat zero cosines and unmatched dimensions as separate one-task lines. For a coordinate vector $e$ write
$$
 x=\|Pe\|,\quad y=\|Qe\|,\quad z=x+y,\quad t=xy.
$$
For each positive cosine use $X_i=\langle e,u_i\rangle,\ Y_i=\langle e,v_i\rangle$, and $p_i$ the squared mass of $e$ in their span. Write $p_0$ for its total squared mass on the one-task lines. The unused mass is allowed.

Put $\lambda_i=\min(c_i,1/4)$. At $0<r\le1/4$ keep the indices with $\lambda_i\ge r$. Form the two vectors $a,b$ with retained entries $X_i/\sqrt{c_i},Y_i/\sqrt{c_i}$. Define
$$
 B(e)=\int_0^{1/4}\min\left(1,\frac{\|a\|\|b\|+\langle a,b\rangle}{2}\right)\,dr.
$$
Then $\sum_j B(e_j)\ge\sum_i\lambda_i$. At any fixed threshold the matrices $(ab^\top+ba^\top)/2$ sum over the axes to the identity by the principal cross-Gram. Each has at most one positive eigenvalue, with positive part of trace $(\|a\|\|b\|+\langle a,b\rangle)/2$. Project off the positive eigendirections of the $k$ matrices whose trace of the positive part exceeds one. The remaining matrices must cover trace at least the retained dimension minus $k$, and the $k$ capped charges cover the rest. Integrate.

We prove the row inequality
$$
 z\ \ge\ p_0+\sum_i\left[s_i p_i+
 \left(1+\frac{1-s_i-\lambda_i}{c_i}\right)X_iY_i\right]+B(e). \tag{2}
$$
Summing, an interior plane contributes $2s_i+c_i+1-s_i-\lambda_i+\lambda_i=1+c_i+s_i$. A common line contributes two and each one-task line contributes one. This gives (1). For $t=0$ the products and $B(e)$ vanish. On a plane the one possible nonzero projection has length $s_i\sqrt{p_i}$. Root mean square with any unused mass given value zero proves (2).

For $t>0$ take
$$
 \mu=\begin{cases}
 1-\sqrt{1-t^2} & t\le48/73,\\
 1/4 & t>48/73 .
 \end{cases}
$$
Thus $0\le\mu\le1/4$ and $\mu\le2t/5$. Bound the integrand in $B(e)$ by one until $\mu$, and afterwards use
$$
 \frac{\|a\|\|b\|+\langle a,b\rangle}{2}
 \le\sum_{i\ {\rm retained}}
 \frac{X_iY_i+(\sqrt{y/x}X_i-\sqrt{x/y}Y_i)^2/4}{c_i}.
$$
This is the arithmetic-geometric mean inequality with ratio $y/x$.

Expand $z=z/2+x^2/(2x)+y^2/(2y)$. Distribute $z/2-\mu$ by the masses, including any unused mass. A one-task line gets at least $z/2-\mu+1/(2\max(x,y))\ge1$, since $\min(x,y)/2\ge\mu$. For one positive cosine suppress indices, take $X,Y$ for the projections of the **normalized** plane component, and put
$$
 h=1+\frac{1-s-\min(\lambda,\mu)}c,\qquad
 k=\frac{(\lambda-\mu)_+}c .
$$
It suffices to prove
$$
 z/2-\mu+\frac{X^2}{2x}+\frac{Y^2}{2y}
 \ \ge\ s+hXY+\frac{k}{4}(\sqrt{y/x}X-\sqrt{x/y}Y)^2. \tag{3}
$$
At $c=1$, $X=Y=\pm1$. Multiplying the slack by $4xy$ gives $2y(1-x)^2+2x(1-y)^2-k(x-y)^2\ge0$, using $|x-y|\le y(1-x)$ when $x\le y$, and symmetry. Below assume $0<c\le3/5$. The plane identity is $X^2+Y^2-2cXY=s^2$.

## The scalar test

First suppose $c\le\mu$. Then $k=0$, $h=c/(1+s)$. Put $m=\max(x,y)$. The left side of (3) minus its right side is at least
$$
 z/2-\mu-s+s^2/(2m)+(c/m-h)XY
 \ \ge\ \frac{m+(1+t-c)/m}{2}-\mu-s+\frac{h(1-c)}2 ,
$$
since $XY\ge-(1-c)/2$. The last bound is smallest at $m=1$ since $t\ge c$. Using $1-s=ch$ and $h\ge c/2$ leaves at least $t/2-\mu-c/4\ge0$.

Now $c>\mu$, so $h=1+(1-s-\mu)/c$. Put
$$
 j=z-2s-2\mu,\qquad l=1+c+s+\mu-z.
$$
Use the plane identity on the constant term. Twice the slack in (3) is a quadratic form on $(X,Y)$ with matrix
$$
 M=\begin{pmatrix}
 (1-ky/2)/x+j/s^2 & -cj/s^2-h+k/2\\
 -cj/s^2-h+k/2 & (1-kx/2)/y+j/s^2
 \end{pmatrix}.
$$
Expansion gives
$$
 H=ts^2\det M
 =[(z-s)^2-2\mu z](1-kz/2)+t(l-h)(l+h-k(1+c)). \tag{4}
$$

### Up to $t=48/73$

Write $u=c/(1+s)\le1/3$, $v=t/(1+\sqrt{1-t^2})\le3/8$, so $\mu=vt$. We show $H\ge0$. That suffices for positive semidefiniteness. At $x\ne y$ the diagonal difference is $(1/x-1/y)(1-kz/2)\ne0$. Along simultaneous scaling down of $x,y$ we stay in this branch with $c>\mu$, and $M$ is positive definite near zero. Nonnegative determinant and a nonzero matrix prevent its trace changing sign. Use continuity at $x=y$.

For $v\le u/16$ we have $t\le u/8$ and $\mu/c\le1/400$ by $c=2u/(1+u^2)$. Since $z\le1+t$,
$$
 l-h\ge s(1+u)-1-t=u\frac{1-2u-u^2}{1+u^2}-t .
$$
For $u\le3/10$ this exceeds $3u/20$, and $2h-k(1+c)\ge 1-2\mu/c\ge99/100$ using $2u\ge c$. For $3/10\le u\le1/3$ it is at least $3u/40$, and $2h-k(1+c)\ge9/5$ using $k\le1/(4c)$ and $c\ge60/109$. In each case the product of the two bounds exceeds $25u/192\ge2vz$. Thus the second term in (4) pays for $2\mu z$.

For $v\ge u/16$ define
$$
 r_*=\frac{\sqrt{1-t^2}-s}{c},\quad w=l-h,\quad
 L=2-kz,\quad d=t-kc,\quad A=2-k(1+c),\quad
 R=2(t-c)+A\left(c-\frac{c(1-uv)}{u+v}\right).
$$
Then (4) becomes
$$
 2H=(L+2d)w^2+2(L+R)wr_*+Ls^2r_*^2. \tag{5}
$$
Indeed $h=1+r_*$, $1+c-z=w+(1+c)r_*$ and $t-c=-c(1-uv)r_* /(u+v)$. Since $L>0$, it suffices that
$$
 (L+2d)Ls^2-(L+R)^2\ge0. \tag{6}
$$
The left side is concave in $z$ by its quadratic coefficient $-k^2c^2$. The [exact certificate](check.py) verifies both $z=0,1+t$ as detailed below.

### Above $t=48/73$

Here $\mu=1/4$, $c>1/4$, $k=0$. Put $\tau=t/(1+t)$. Completing the square in $z$ in (4) gives
$$
 H=(1+t)(z-s-1/4-\tau(1+c))^2+
 \tau(1+c)^2-th^2-\tfrac14(2s+1/4). \tag{7}
$$
The first diagonal of $M$ is positive since $s^2+j=z-3/2+(1-s)^2>0$. Up to $t=81/100$ the last three terms of (7) are nonnegative together by concavity in $t$ and the two endpoint checks below.

For $t\ge81/100$ the square is smallest at $z=2\sqrt t$ in the allowed range. Indeed
$$
 s+1/4+\tau(1+c)\le 1/4+\tau+\sqrt{1+\tau^2}<2\sqrt t.
$$
The strict inequality holds at $81/100$ by squaring. The derivative of the middle expression in $t$ is at most $2/(1+t)^2<1$ while that of $2\sqrt t$ is at least one. At $x=y=\sqrt t$ the eigenvalues of $M$ are
$$
 1/\sqrt t+(2\sqrt t-2s-1/2)/(1\pm c)\mp h .
$$
Both increase with $\sqrt t$ on $[9/10,1]$ since $2/(1+c)>100/81$. The endpoint checks give nonnegative eigenvalues there, so $H\ge0$ as required.

## Exact polynomial checks

The [replay](check.py) uses Python 3.11 integer and rational arithmetic. For (6) use $c=2u/C$, $s=(1-u^2)/C$, $t=2v/D$, $\mu=2v^2/D$, where $C=1+u^2$ and $D=1+v^2$. Clear the denominator by multiplying (6) by $(2uD^2C^2(u+v))^2$. For each $z$ endpoint the following four polynomial substitutions cover the domain.

* For $\lambda=1/4$ use $1/8\le u\le1/3$, $u/16\le v\le3/8$.
* For $\lambda=c$ take $u\le16/125$ since $c\le1/4$. If $v\le u$, use $0\le u\le16/125$ and $u/16\le v\le u$.
* In the remaining case $v\ge u$, $c>\mu$ gives $u\ge 7v^2/8$ since $u>v^2/(1+v^2)$ and $v\le3/8$. Set $u=v[7v/8+(1-7v/8)y]$. For $0\le v\le9/32$ use $0\le y\le1$.
* For $9/32\le v\le3/8$ use $0\le y\le1/2$ in that substitution, since $y\ge1/2$ would give $u\ge9/64>16/125$.

Each interval is parametrized affinely by a unit variable, with dependent endpoints substituted first. The four upper checks use $u\in[1/8,1/3]$. For the last three terms of (7) at each $t$ endpoint multiply by $(1+t)C^2(2u)^2$. For the two eigenvalues at $\sqrt t=9/10$ multiply by $(C\pm2u)2u$ respectively.

All resulting polynomial coefficients in the Bernstein basis are nonnegative. For power coefficients $p_j$ and degree $n$ the script clears rational denominators and computes
$$
 i!(n-i)!\sum_{j\le i}\binom{n-j}{i-j}p_j.
$$
These are the coefficients multiplied by $n!$, by expanding $x^j(x+(1-x))^{n-j}$. Transform each variable independently. Products of Bernstein basis functions are nonnegative throughout the unit square. The [transcript](check.txt) gives the counts tested for each polynomial.

## Two tests at given axes

For arbitrary angles there is also a short symmetric inequality
$$
 2F(S,T)\le D(S)+D(S^\perp)+D(T)+D(T^\perp).
$$
Indeed the left side is $\|P+Q-I\|_*+\|P-Q\|_*-\dim(\text{ambient space})$ by the two-dimensional principal blocks and the commuting remainder. Bound each nuclear norm by the sum of its column lengths. For an axis $e$ the two lengths are the cosine and sine of half the angle between the unit vectors $(2P-I)e,(2Q-I)e$. Fold that half-angle to $[0,\pi/4]$, giving half the acute angle between their lines. The triangle inequality via the line of $e$ bounds it by the sum of the corresponding two half-angles. On these arguments $f(q)=\cos q+\sin q-1$, extended constantly after $\pi/4$, is increasing and subadditive by concavity. The term via $P$ is $\|Pe\|+\|(I-P)e\|-1$, and likewise for $Q$. Sum over $e$. Thus (1) holds at the given axes if the combined complementary charge is no larger than the original one.

Also, if every interior cosine is at least $4/5$, it suffices that **either** space has complementary charge no larger than its own. Replace that space by its complement in (1). On the other space this replaces the compressed projector by its difference from the identity, interchanging the nontrivial cosine and sine lists and preserving $F$.

## Consequence for the leading-line family

Combine (1) with the [leading-line estimate](../polar-support/README.md#consequence-for-the-two-products) under its [reviewed hypotheses](../../reviews/leading-charge/review.md). For each product let all positive singular values equal some $a>0$ except possibly one larger $A$. The two products can have different values and different exceptional indices. The entrywise absolute sum minus nuclear norm is at least $aD(S)+(A-a)f(\eta)$, where $S$ is the full image, $f(q)=\cos q+\sin q-1$ and $\eta$ is the angle from the leading line to its nearest axis capped at $\pi/4$. Thus over singular-value thresholds each product pays $D$ on its full image, $f(\eta)$ on the isolated leading line and zero on the empty image. For a line against any image or a second line use the reviewed line comparison. For the two full images use (1). The sum of entrywise excesses therefore covers the integral of the fold sums.

On orthogonal reducing planes with both products zero elsewhere and all $0<c_i\le3/5$, this integral equals $\sum_i\min(a_i,b_i)(c_i+s_i-1)$ for positive priced scales $a_i,b_i$. Each paired fold is present for exactly that minimum length. Both lists retain their form after any positive objective pricing, and zero prices are immediate. This gives (P) for this subclass. In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) the unpriced products have operator norm at most one, a shared rounded weight, in-range adjacent unbiased rounding, conditional product means and free transforms. Integral outputs give the entrywise lower bound above the separate nuclear-minus-squared-Frobenius floors. Whole-plane assignments sorted by decreasing unpriced scale ratio and mixtures of neighbors attain the conditional polygon. This charges the original scalar fields plus one mode bit.

For an example take cosine-sine pairs $(3,4)/5,(5,12)/13,(7,24)/25$, with unpriced $a=(1,1/2,1/2)$, $b=(1/2,3/4,1/2)$. The vertices in second, first excess order are
$$
 (0,219/325),\quad(1/5,89/325),\quad(8/25,2/13),\quad(179/325,0).
$$
At second price $4/3$ the first plane contributes up to level $2/3$ and the others up to $1/2$. The resulting support $527/975$ improves the common-minimum bound by $1/15$.

**Boundary.** At $c=4/5$ a unit coordinate on the internal bisector has $X=Y=3/\sqrt{10}$. Its right side in (2) is $307/160>6/\sqrt{10}$. Thus this particular cap does overcharge beyond the proved range. The common-angle proof still handles that angle alone. Can a different choice of $\lambda_i$ or a second rank bound handle larger cosines together with arbitrarily small ones? The full row inequality, general weighted support and deterministic interiors remain open here.

## Replay

Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/flat-rows
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~
