# How close to maximal dimension can a raw flag problem be nontrivial?

In the [half-block model](lift.md#what-would-suffice) of side $N$ let the kernel dimension be $K\ge N/4$, write $D=N-2K$, and allow $E=\lfloor N^{1-\epsilon}\rfloor$ errors with fixed $0<\epsilon<1$. Given just these parameters, when can a fixed flag string handle **every** supplied table? We count scalar probes and include the linear time to print the answer. This question can be answered exactly at the length parameter $S=2K$. There is also a sharper band than the [direct leverage test](avoidance.md#a-dimension-test-and-its-boundary) uniformly in $S$.

For the **upper bounds** any real kernel with orthogonal projector $P$ and $p_i=P_{ii}\le1/2$ works. For half-blocks this last condition is automatic. Assume the [length and box promises](../hs-actions/flags.md#request).

1. At $S=2K$, output all set with no reads whenever
$$
                         D<(E+1)(1-\tau^2).                         \tag{1}
$$
Indeed, the promised vector itself has at most $E$ entries of magnitude at most $\tau$, by summing one minus the coordinate square. Gray entries may be reported set.
2. At **any** $1\le S\le N$ let $\lambda=1/8$, $m=\lceil\log_2(32N)\rceil$, $C=40960$. A sufficient condition for all set with no reads is
$$
        \tau\le\lambda^{3/2}/(4096m),\qquad
                         D<(E+1)(1-2 C\tau^2).                    \tag{2}
$$
This part does not require a supplied length witness. It uses sufficiently large $N$.
3. Conversely let $\tau$ be a reciprocal power of two of inverse-polylogarithmic size. If $1\le S\le 2K$, $S$ is near-linear in $N$ up to log factors, and
$$
                 2E+4N\tau^2<S/W_N ,
$$
then **failure of (1)** rules out every fixed answer for all sufficiently large $N$. The examples are genuine half-blocks with an absolute gap. Thus at $S=2K$ the strict boundary (1) is exact for these thresholds, for example $\tau\le 1/(8\sqrt{W_N})$. It can fail even at $D=E$. For smaller lengths in the common regime of parts 2 and 3 the two margins below $E+1$ have the same order $\tau^2(E+1)$.

Part 1 and the construction for part 3 were proposed in the independent review of the [avoidance argument](avoidance.md). Part 2 uses a distribution on the cube section to treat small leverages separately. We prove each remaining step below.

## A distribution in the section

Use Lebesgue measure on the subspace $V=\operatorname{ran}P$ and take density proportional to
$$
                f(x)=\prod_i (1-x_i^2)_+^2 .
$$
If $X$ has this distribution then for any coordinate with $p_i>0$ and interval of radius $t$,
$$
                      \Pr(|X_i-u|\le t)\le\sqrt{10}\,t/\sqrt{p_i}.
                                                                    \tag{3}
$$

Here are details to avoid an assumption of independence. The marginal density of $X_i$ is proportional on $(-1,1)$ to $(1-v^2)^2 g(v)$ for an even log-concave $g$. To see this, integrate the product of the other factors on the parallel slices $x_i=v$. Each factor is log-concave on its support and the domain of positive values is convex. Integration in one direction preserves log-concavity. In this use, the slices of positive density are bounded, since the other coordinates are bounded and the remaining integration directions have $i$th coordinate zero.

For the last integration fact it suffices to prove the midpoint inequality for two parallel line densities $f_1,f_2$ of positive integrals $a_1,a_2$. Parametrize by their normalized quantiles $x_j(t)$, $0<t<1$. Inside the positive intervals $x_j'=a_j/f_j(x_j)$. On the middle line at $(x_1+x_2)/2$ the density is at least $\sqrt{f_1(x_1)f_2(x_2)}$. The derivative of this midpoint is at least $\sqrt{x_1'x_2'}$, so integration gives at least $\sqrt{a_1a_2}$. Zero integrals require nothing. Continuity inside the support and repeated midpoint inequalities suffice here. Thus $g$ is nonincreasing on the positive half.

For any unit direction $w\in V$ use the logarithmic derivative $Z=\partial_w\log f(X)$. Integration by parts gives
$$
 \mathbb E Z^2=-\mathbb E\,\partial_w^2\log f(X)
      =\sum_i w_i^2\mathbb E\frac{4(1+X_i^2)}{(1-X_i^2)^2}\le10 .
$$
The density and its first derivatives vanish at the boundary. The differentiated products in the identity are integrable since the squared factors cancel the denominators. Each expectation is at most its value for the one-dimensional density proportional to $(1-v^2)^2$ alone. Indeed multiplying by an even decreasing weight in $|v|$ can only reduce the expectation of an increasing function of $|v|$, by the two-independent-draw covariance identity. The ratio of integrals is $(32/3)/(16/15)=10$, and a zero coordinate contributes at most four to the individual bound. The density of $w^\top X$ has total variation at most $\mathbb E|Z|\le\sqrt{10}$, by integrating the absolute derivative on parallel lines. As it vanishes at both ends its supremum is at most $\sqrt{10}/2$. Now take $w=Pe_i/\sqrt{p_i}$ to get (3).

## Using the large coordinates to control the small ones

Take any vertex $x_*$ of $V\cap [-1,1]^N$. At least $K$ coordinates have magnitude one since otherwise some nonzero direction preserves all the tight coordinates. Start from
$$
                 b=x_*/2+X/8,\qquad \|b\|_2\ge\sqrt N/8 .
$$
Use [simultaneous avoidance](avoidance.md#moving-away-from-prescribed-values) with centers zero, radius $\tau$ on $p_i\ge\lambda$, testing all $N$ coordinates. For every $b$ a perturbation exists with
$$
 |z_i|\le16m\tau\sqrt{p_i}/\lambda^{3/2}\le1/256 .
$$
Then $b+z$ is boxed, its squared length exceeds $N/100$, and all the designated coordinates are above $\tau$ in magnitude. This suffices eventually since $W_N$ tends to infinity.

Count a remaining coordinate as potentially lost when
$$
              |b_i|\le\tau+16m\tau\sqrt{p_i}/\lambda^{3/2}.
$$
For $C\tau^2\le p_i<\lambda$, (3) bounds its probability by
$$
 8\sqrt{10}\left(1/\sqrt C+16m\tau/\lambda^{3/2}\right)
                        < 1/4 \le 1-2p_i .
$$
For $p_i<C\tau^2$ use probability at most $1\le (1-2p_i)/(1-2C\tau^2)$. Thus the expected count is at most $D/(1-2C\tau^2)<E+1$. Some $b$ loses at most $E$ coordinates. The chosen perturbation works for all others simultaneously. The proof uses no sampler or computed vertex in the output routine.

A related useful criterion applies on any public set $U$ of coordinates. Use $V=\ker C'\cap\mathbb R^U$ where $C'$ is the supplied half-block. Print set on $U$ and clear elsewhere. The proof works with $|U|$ replacing $N$ in the geometry if $\dim V\ge |U|/4$, $|U|/100\ge S/W_N$ and (2) holds with deficit $|U|-2\dim V$. Leverages only decrease on passage to a subspace. Finding the set or certifying such an intersection from raw entries is a separate problem.

## Blocks with many compulsory clears

Assume $D\ge(E+1)(1-\tau^2)$. Write
$$
     M=\tau^{-2}=4^a,\qquad q=\max(0,E+1-D),\qquad
     s=D-q(M-1),\qquad k=K-q .
$$
If $q>0$ then $qM\le E+1$, so $s\ge0$. Also $qM=o(N)$, $k\ge0$ eventually. There is room for $q$ disjoint blocks of size $M$ and $k+s$ more different positions in a set of size $N$. In fact $qM+k+s=N-K$.

Take normalized Walsh $A$ of order $N$ with low $2a$ bits inside each block. Make $B$ by changing the columns of the first $q$ blocks. On those columns multiply the row with low-half labels $(x,y)\in(\mathbb F_2^a)^2$ by $(-1)^{x\cdot y}$. Then $A^\top B$ is block diagonal with identity on unchanged indices. On each changed block the orthogonal change of basis has entries of magnitude $1/\sqrt M=\tau$ since
$$
              M^{-1}\sum_{x,y}(-1)^{x\cdot y+x\cdot u+y\cdot v}
                      =(-1)^{u\cdot v}/\sqrt M .
$$
This proves $B$ is normalized sign Hadamard. Use the top half of
$$
                \frac1{\sqrt2}\begin{pmatrix} A&B\\ A&-B\end{pmatrix}.
$$
In a changed block take one $A$ column and all $M$ corresponding $B$ columns. Outside the changed blocks take $k$ complete pairs and $s$ singletons on distinct indices. The selected count is $q(M+1)+2k+s=N$.

Each changed block contributes one kernel line with one coefficient $t$ and $M$ coefficients of magnitude $\tau |t|$. This follows by applying the inverse of the orthogonal basis on that block. Those $M$ entries are forced clear throughout the box, **including at equality**. Each unchanged pair contributes one opposite pair, and singletons are zero. Thus the kernel dimension is $K$, maximum squared length $2K$ and all positive singular values at least $1/\sqrt2$, as each block contains a full orthonormal basis scaled by $1/\sqrt2$ on its output span. At least $qM+s=D+q\ge E+1$ coordinates are compulsory clears. For instance $N=16$, $K=4$, $\tau=1/2$, $E=9$ give two size-four changed blocks and two singletons, hence ten compulsory clears. These small values illustrate the count only.

The selected positions can be permuted arbitrarily behind fixed public labels. Any fixed answer with at least $E+1$ set positions can put that many on compulsory clears. An answer with at most $E$ set positions permits at most $2E$ magnitudes reaching $2\tau$, even after errors. The length is then below the required minimum by hypothesis. This proves part 3.

## A different boundary for the perturbation proof

One cannot generally improve the power $3/2$ in [the avoidance radius](avoidance.md#moving-away-from-prescribed-values) for arbitrary real subspaces when no misses are allowed. For $m\ge3$ take a two-column matrix with first two rows $I_2/\sqrt2$ and remaining rows
$$
       m^{-1/2}(\cos(\pi j/m),\sin(\pi j/m)),\qquad 0\le j<m .
$$
The columns are orthonormal by summing the double angles. The minimum leverage is $\lambda=1/m$. A boxed point in the range has parameter norm at most two by the first two rows. One remaining row direction is within $\pi/(2m)$ of perpendicular to this parameter. Its entry has magnitude at most $\pi m^{-3/2}$. This example has no high-dimensional Hadamard promise. Part 2 can afford some misses on the small-leverage coordinates.

## Replay

Run `python3 -B artifacts/hs-flags/cutoff_check.py`. The walk on $V=\operatorname{span}(1,-1)$, starting at zero with centers $(0,-2)$ and radius one, can return to its starting state after two steps. The return probability is $1/4$. Expected visits at the two live states are $4/3,2/3$ and the expected squared variation in the first coordinate is eight. For a separate small length cutoff of $1/100$ at side eight, 420 arrangements of three pairs and two singletons admit respectively 0, 0 and 38 common strings at budgets 0, 1 and 2. The script also checks the exact block geometry on four examples and 144,926 integer parameter layouts through side 65,536. These controls do not test the continuous density or asymptotic error estimates.
