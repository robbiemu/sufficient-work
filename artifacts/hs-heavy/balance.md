# Balancing the corrections to rough words

For the [two-set test](../../docs/hs-pair.md#next-investigation), let $G$ consist of the rows in $R$ of $F/\sqrt n$ and those in $T$ of $FD/\sqrt n$, so $h=2\sqrt n$ rows. The target is $\|Gz\|^2\le (1+10^{-5})h$ on one sign word. A full [panel read](../hs-pair/spikes.md) would cost $nh$. Can we correct rough words without it?

## A sufficient algorithm under two explicit hypotheses

Allow more generally $1\le h\le\sqrt n\,\operatorname{polylog} n$ rows selected from a fixed number $b$ of normalized order-$n$ sign Hadamards, with distinct row indices within each table and one fixed known column signing per table. Take $n$ sufficiently large and dyadic. Set $B=GG^\top$, so $0\preceq B\preceq bI$. Let $L\ge1$ and $0<e\le1$ with $L,e^{-1}$ polylogarithmic. Assume the following.

1. On any requested support $S$ we can deterministically obtain one sign word $s$ there, zero elsewhere, with
   $$
             \|Gs\|\le L\sqrt{h |S|/n}.                                   \tag{1}
   $$
   This is a rough **total** bound. For the two-set test it suffices to get loose ordinary peaks on single indicators for $F$ alone. Split $S$ by the two signs of $D$, get such a word on each part, and join them. If the raw peaks are at most $L_0\sqrt{|S'|}$ on either part $S'$, then (1) holds with $L=\sqrt2 L_0$. No joint signing premise is needed.
2. For known $0<\gamma\le b$ and integer $p\ge0$, both $1/\gamma$ and $p$ at most polylogarithmic, at most $p$ eigenvalues of $B$, counted with multiplicity, are in $(0,\gamma)$. **Any number of exact zeros is allowed.** Slightly more generally one may exempt from the count other eigenvalues of total sum at most $h/n$.

Then a deterministic algorithm returns a full sign $z$ with
$$
                        \|Gz\|\le e\sqrt h.                               \tag{2}
$$
It uses polylogarithmically many calls to (1) and polynomially bounded integer products through the physical raw tables and their transposes, and near-linear additional operations in the [project's exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). Two further forward products give the two reports in the original test. The cost of each primitive is separate. This also gives a probe implication when they have near-linear deterministic probe cost with free arithmetic. We have neither an unconditional algorithm for (1) at these prices nor control of the small positive spectrum in general.

The interesting point is the square-root number of rows. Directly subtracting a projection of one rough word can require a correction of order $L$ on a site. A common orientation of several corrections reduces the worst site cost, even if all the individual corrections have peaks at the same sites.

## A short deterministic balancing routine

Suppose we have $K$ known unit-bounded Euclidean columns $v_j$ (norm at most one), their Gram, and the measurements $a_{ij}=\langle u_i,v_j\rangle$ for $N$ tests $u_i$ of norm at most one. The $u_i$ need not be given. One can find signs $\sigma$ with
$$
    \max_i\big|\textstyle\sum_j a_{ij}\sigma_j\big|
            \le C_0:=\ln(2N)+8(1+\ln K)+1
$$
in $(N+1)\operatorname{poly}(K)$ exact-real operations once the measurements and Gram are available. Here is an elementary argument in the spirit of the [gradual walk](../kh-sprint-2026-12-19/h1/walk_all.md).

Start with $x=0$ in the $K$-cube, step length $d=1/(2K)$, and freeze a site when its absolute value reaches or exceeds $1-d$. For the $l$ live sites take an orthonormal family $q_1,\ldots,q_s$ supported there, $s\ge l/2$, on whose span the map $V$ with columns $v_j$ has norm at most $\sqrt2$. This exists by the Gram trace bound $l$. Compute the subspace by diagonalizing the live Gram minus $2I$ by congruence and keeping its nonpositive part. Symmetric elimination uses a nonzero diagonal pivot when available, otherwise the sum of two coordinate vectors with nonzero cross entry gives a pivot unless the remainder is zero. Orthonormalize within the retained space. These are arithmetic, comparison and square-root operations.

Put $f(x)=\ln\sum_{i,\pm}\exp(\pm(a x)_i)$. Over the $2s$ choices $x'=x\pm d q_j$, we have
$$
  \operatorname{avg} f(x')\le f(x)+4d^2/l,\qquad
  \operatorname{avg} \|x'\|^2=\|x\|^2+d^2 .
$$
Indeed $\sum_j (a_i q_j)^2\le2$ by the subspace bound, $|d a_i q_j|\le1$, and $\cosh t\le1+t^2$ on this interval. Average inside the logarithm for an upper bound. Choose a minimizer of $f(x')-(8/l)\|x'\|^2$. Its change from the previous state is at most $-4d^2/l$. The cube condition is automatic since only live coordinates move.

Up to any time, $\sum\Delta\|x\|^2/l\le 1+\ln K$. In fact each coordinate has squared value between zero and one. Summation by parts up to its freezing time (or the current step if earlier) gives at most the last $1/l$ for this coordinate, since these weights are nondecreasing. Ordering the freezes gives at most the harmonic sum, counting ties together. Hence $f$ rises by at most $8(1+\ln K)$ and the strict decrement term, together with $f\ge\ln(2N)$, limits the number of steps to $2K(1+\ln K)/d^2$. Round each frozen site to its nearer sign at the end, costing at most $Kd$ per test.

The same argument with only coordinate tests on the unknown vector sum in a **known** $p$-dimensional space yields norm at most $C_0\sqrt p$. We will use it without computing any eigenvectors of a large matrix.

## Make the corrections small on every coordinate

Use a power of two $K$ large enough below, of polylogarithmic size. If $n<K$, the finitely many such orders can be treated separately for the original near-mean test by reading the rows and choosing signs greedily by conditional expectation. Statement (2) is asymptotic in $n$.

Split the columns into $K$ equal parts and get a word $s_j$ by (1) on each. Put $Z=[s_1,\ldots,s_K]$, so $Z^\top Z=(n/K)I$. Choose
$$
  t=\left\lceil 10(b/\gamma)\ln(2n)\right\rceil,\qquad
  V=\frac1b\sum_{a=0}^{t-1}(I-B/b)^a GZ,\qquad
  E=GZ-BV=(I-B/b)^t GZ .
$$
Thus $G^\top V$ is the correction in the original coordinates and $E$ is the residual in the measured coordinates. Their columns can be obtained exactly. In particular
$$
 \|V_{:,j}\|\le (t/b)L\sqrt{h/K},\qquad
 \|E_{:,j}\|\le L\sqrt{h/K}.
$$

Use the balancing routine on the following three concatenated column families, each divided by its displayed normalization and the concatenation divided by $\sqrt3$.

| Family | Normalization |
| --- | --- |
| $V$ | $(t/b)L\sqrt{h/K}$ |
| $E$ | $L\sqrt{h/K}$ |
| $I_K$ | $1$ |

We need a small set of tests to control the residual. The matrix $EE^\top$ is dominated in positive semidefinite order by
$$
              (n/K)(I-B/b)^{2t} B.
$$
The latter has a positive semidefinite part of rank at most $p$ plus a positive semidefinite remainder of trace at most $2h/K$. Indeed the exempt part contributes at most $h/K$, zero eigenvalues contribute nothing, and all eigenvalues of $B$ at least $\gamma$ acquire a factor at most $(2n)^{-20}$ before scaling by $n/K$.

Inside the range of $E$, of dimension at most $K$, take a subspace $W$ of maximal dimension on which $EE^\top-(h/K)I$ is nonpositive by the same congruence method. Its orthogonal complement there has dimension at most $p+2$. A positive subspace of larger dimension would intersect the kernel of the rank-$p$ part in more than two dimensions, contradicting the trace bound. Also
$$
                  \|P_W E\|_F^2\le (p+2)h/K.
$$
To see this, use an orthonormal basis of $W$ beginning with a basis of its intersection with the kernel just used. The sum there costs at most the trace of the remainder. Each of the at most $p$ other terms costs at most $h/K$ by the choice of $W$.

Use three sets of tests, each on just one factor.

* The columns of $G$ divided by $\sqrt{h/n}$ on the first factor. We know these measurements from $G^\top V$.
* An orthonormal basis of $W^\perp$ within the range of $E$ on the second.
* Every nonzero row of $P_W E$ divided by its norm on the third.

All measurements and the Gram take $(n+h)\operatorname{poly}(K)$ work once the stated arrays are available. Thus $N\le n+K+h$. The same sign $\sigma$ gives
$$
 \begin{aligned}
 \|G^\top V\sigma\|_\infty
   &\le \sqrt3 C_0(t/b)L h/\sqrt{nK},\\
 \|E\sigma\|^2
   &\le 3C_0^2(p+2)(1+L^2)h/K.
 \end{aligned}                                                            \tag{3}
$$
For the second estimate, sum the squared bounds over the orthogonal complement, and use the sum of squared row norms on $W$. This treatment of small singular values is optional when the measured residual is already small.

Set $\delta=(e/(100L))^2$. Choose $K$ by doubling until the right sides of (3) are at most $\delta$ and $e^2 h/16$ respectively, using $N=n+K+h$ as an upper bound. All parameters require only polylogarithmic $K$ for large $n$. With $s=Z\sigma$ and $x=(s-G^\top V\sigma)/(1+\delta)$, we have
$$
        \|x\|_\infty\le1,\qquad \|x-s\|_\infty\le2\delta,
        \qquad \|Gx\|\le e\sqrt h/4 .
$$

## Return a sign word

Use a dyadic grid of step $2^{-q}\le\min\{\delta,e\sqrt{h/(bn)}/16\}$ with $q=O(\log n)$, rounding $x$ within the cube. This adds at most $e\sqrt h/16$ in measured norm. At each level of step $a=2^{-q},2^{-q+1},\ldots,1/2$, let $S$ consist of the odd numerators on that grid. Add $a$ times a word from (1) on $S$ with either overall sign. Both choices stay in the cube and reach the coarser grid. Choose the one for which the $\ell_1$ distance to the fixed sign $s$ does not increase. Such a choice exists since this distance is affine throughout the cube. It stays at most $3\delta n$. Each odd numerator at step $a<1$ is at distance at least $a$ from either endpoint. Thus the cost at that step in measured norm is at most
$$
                    a L\sqrt{h |S|/n}\le L\sqrt{3\delta h a}.
$$
At the integer grid the only unfinished sites are zeros. Their number is at most $3\delta n$, and one last call on these sites fills them at the same bound with $a=1$. Summing the geometric series costs less than $4L\sqrt{3\delta h}$, giving (2). Empty requests are skipped.

## Product accounting and a failure test

For $G=A/\sqrt n$ in stacked notation, $B=AA^\top/n$. Start from integer $AZ$ and use $I-B/b=(bnI-AA^\top)/(bn)$. At step $a$ carry the numerator on denominator $(bn)^a$ with a common $1/\sqrt n$ outside. All numerator components, including the sums and final transpose, have $O((t+1)\log(2bn))$ bits by direct multiplication and addition. Each is accessible by binary search in that many operations. Apply a raw table to the signed binary digits separately, charging every product and reassembly. There are only polylogarithmically many calls and each input letter can even be ternary. There is no unbounded-input product, eigensolve on $h$ variables or use of a large entry as an index.

One can dispense with the spectral promise as a **verified stopping test**. Try the chosen $K,t$ and compute the actual residual dimension, trace on $W$ and then the two left sides of (3). Any passing attempt suffices. Failure of that attempt does not rule out other words.

For a four-column example take $F$ raw Walsh with row 0 constant and rows $1,2,3$ the nonconstant characters. For the one-row tests $R=\{0\}$ and $T=\{1\}$ use $D$ equal to row 1. The two rows of $G$ coincide, with Gram eigenvalues $0,2$. Row 2 already gives zero cost. Two half-words $(1,1,0,0)$ and $(0,0,1,1)$ each project to the same vector $(1/2,1/2,1/2,1/2)$. Opposite orientations remove both corrections at once. This illustrates the mechanism, outside the asymptotic parameter choice.
