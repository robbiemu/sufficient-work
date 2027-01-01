# A constant fraction of wrong magnitude flags on a line

[The anchored line](line.md) connects a necessary condition for HS in deterministic scalar probes to the single-vector problem. Here is a noise-tolerant version. The unknown direction need never be oriented. Only a binary classification of its **small magnitudes** is needed. A fixed positive fraction of the answers can be arbitrarily wrong, changing adversarially on every call.

## Result and scope

For some absolute $C\ge1$, $\sigma>0$ and $\delta>0$, the following are equivalent at deterministic near-linear cost, both in [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement) and in scalar probes with free computation.

1. Compute $A\mathbf1$ for any supplied raw dyadic sign Hadamard.
2. Given a square half-by-half submatrix of a supplied normalized sign Hadamard of dyadic order $2n$, suppose its kernel is a line with unit vector $l$. All positive singular values are at least $\sigma$, $\|l\|_\infty\le C/\sqrt n$ and a named anchor satisfies $|l_i|\ge1/\sqrt n$. Report a bit per coordinate. For $\tau=n^{-3}$ require clear when $|l_j|\le\tau$ and set when $|l_j|\ge2\tau$. Allow up to $\delta n$ arbitrary exceptions in addition to the gray band.
3. Under the same promise orient $l$ at the anchor and report its signs where $|l_j|\ge\tau$, allowing $\delta n$ additional errors.

A magnitude solver can recover row sums even if it receives no anchor in item 2. In the opposite direction, [power iteration](line.md#from-products-back-to-a-line) from the anchor with the new fixed gap gives inverse-polynomial accuracy to any fixed exponent. Compare to $3\tau/2$ in item 2. The same proof works with polynomially bounded product inputs and fixed higher precision. No errors are required in this direction.

Here the reporting tolerance is **inverse polynomial**. The [sufficient binary problem](flags.md) has different promises and can require much coarser information, but concerns changing higher-dimensional slices. This theorem supplies neither a solver for arbitrary raw row sums nor a lower bound for HS. It shows which part of the one-direction problem can carry all the product information even when many replies are lost.

## Encoding all the sums at once

Write $d=4^h$ for the input order, doubling first by a two-point Walsh tensor if necessary. Put $u=A\mathbf1$. We will compute a collection of integers
$$
          g_{y,j}=\sum_{x\in X} f_j(1/(x+y))u_x,\qquad
          |g_{y,j}|\le d^2.                                       \tag{1}
$$
Here $X$ is the additive subgroup on the low $\log_2 d$ bits of a binary field $F$ of size $4d$ in a polynomial basis, $y\in F\setminus X$, and the values of the binary linear functionals $f_j$ are lifted to **integers zero and one**. For fixed $j$ and each of the three outer cosets, this is XOR convolution with a public binary vector. There are $L=\mathrm{polylog}(2d)$ functionals. Put $J=3dL$ for the number of integers.

**Decoding claim.** It suffices to recover (1) exactly outside $J/1000$ unmarked errors. First reduce all received integers modulo two. At a point $y$ the desired binary block encodes the field element
$$
                  \sum_{x\in X}\frac{u_x\bmod 2}{x+y}.
$$
Choose the following explicit inner code. With $b=\log_2(4d)$ let $q$ be the first power of two at least $4b$. Regard the $b$ bits of a field element as coefficients of a polynomial over $\mathbb F_q$ of degree below $b$. At all $q$ arguments give all $q$ binary linear functionals of the value, so $L=q^2$. The composite bits are linear over $\mathbb F_2$. A block with fewer than $L/16$ wrong bits can be corrected. Nearest-word decoding by exhaustive search on each length-$q$ piece costs at least $q/4$ errors to go wrong since distinct symbols disagree in $q/2$ places. Thus fewer than $q/4$ evaluations are lost, within the polynomial decoding radius. Use arbitrary defaults on decoding failure.

Consequently fewer than $d$ of the $3d$ field elements can be wrong. Multiply the received elements by $D(y)$ where $D(Z)=\prod_{x\in X}(Z+x)$. The desired values now evaluate a polynomial of degree below $d$,
$$
                    P(Z)=\sum_{x\in X}(u_x\bmod 2)D(Z)/(Z+x).
$$
Recover it by unique polynomial decoding. Then $P(x)/D'(x)$ gives every low bit, since all roots are simple. Subtract the **integer** convolution (1) of these bits from the received integers and divide by two, rounding down on corrupted positions as well. On all originally correct positions this gives the same code for $\lfloor u/2\rfloor$. Repeat, always with at most the original bad set. Once the modulus exceeds $2d$, center the recovered residues to obtain all signed sums.

This part needs only $\widetilde O(d)$ work. The further encodings of known bits use ordinary fast Walsh transforms. Floors and residues of polynomial-size signed integers use comparison searches. The following details give a self-contained cost bound for the polynomial decoding step.

### Charged polynomial decoding

For background see [Gao on fast interpolation decoding](https://www.math.clemson.edu/~sgao/papers/RS.pdf). We give the needed implementation by a two-column basis update.

At $m$ distinct points $z_i$ with received values $w_i$, seek the polynomial $P$ of degree below $k$ agreeing except for $e\le(m-k)/2$ errors. Find a nonzero pair $(U,V)$ minimizing $\max(\deg U,\deg V+k-1)$ under the equations
$$
                      U(z_i)=w_i V(z_i).
$$
Multiplying $(P,1)$ by the product of the linear factors of the bad points bounds this minimum by $k-1+e$. Then $U-VP$ vanishes on at least $m-e> k-1+e$ points, so $V\ne0$ and division recovers $P$.

Start with the identity basis of polynomial columns and impose the equations successively. Evaluate the new residual row $(1,-w_i)$ on both basis columns at $z_i$. If both vanish, skip. Otherwise use as pivot a nonzero residual of smaller shifted column degree among the nonzero residuals. Clear the other residual by subtracting a scalar multiple of the pivot, then multiply the pivot by $Z-z_i$. These columns span exactly the solutions, by divisibility of the pivot coefficient. The leading vectors after shifting the second component by $Z^{k-1}$ stay independent. Clearing from lower degree leaves the leading vector unchanged, and at equal degree it performs an elementary operation. Thus no polynomial combination can cancel the highest shifted terms and the smaller final degree attains the minimum. Use degree minus infinity for zero entries.

Batch recursively. Given residual rows in current basis coordinates and the two current shifted degrees, compute the left half's transformation $T$, update right residual rows by right multiplication by $T(z_i)$, and solve the right half with the resulting degrees. Return the product of transformations. This is the same update because only the residual rows and degrees enter the decisions. Each transformation has entry degrees at most its subproblem size. Product and remainder trees for multipoint evaluation at each level give near-linear total work.

For clarity, try all monic binary degree-$b$ polynomials, testing irreducibility by gcd with $Z^{2^i}-Z$ for $i\le b/2$ via repeated squaring modulo each candidate. This costs $\widetilde O(d)$ and works also for the smaller field. Indeed a reducible has a factor of degree at most half, and the roots of $Z^{2^i}-Z$ are precisely the elements of the size-$2^i$ field. Multiply length-$m$ polynomials by $O(b^2)$ binary coefficient convolutions, using exact complex radix-two FFT with roots by half-angle square roots. Their integer coefficients are in $[0,m]$. Reduce by comparisons modulo two and reduce in the field basis. Division uses reversal and the reciprocal update $v\leftarrow v(2-fv)$ doubling precision since the error squares even in characteristic two. This also pays for evaluating $D,D',P$ and for all field setup.

## Getting the integers from coarse tests

For each scalar $g$ in (1) we will run the same search in parallel. A test centered at $p\in[-d^2,d^2]$ with scale $r$ must accept at $|g-p|\le r/H$ and reject at $|g-p|\ge r/4$, with any intermediate answer allowed. Here $H\ge16$ is a sufficiently large **constant** power of two. Some tests can fail completely.

Initialize a center $z=0$ and dyadic radius $r=2d^2$. In one round, try centers
$$
                 p=\operatorname{clip}_{[-d^2,d^2]}(z+jr/H),
                 \qquad -2H\le j\le2H .
$$
If any accept, move to the first such $p$ and halve $r$, with a floor of $1/4$. Otherwise keep $z$ and double $r$, with ceiling $2d^2$. Record the nearest integer to the updated center. Centers stay on the grid $1/(4H)$.

Write $a=\log_2(2d^2/r)$, $a_*=\log_2(8d^2)$ and $e=|g-z|/r$. Consider
$$
                   F=a-2\log_2\max(1,e).
$$
It starts at zero and never exceeds $a_*$. A clean round accepting a center gives new relative error at most $1/2$. Hence $F$ increases by at least one or reaches $a_*$. A clean rejection requires $e>2$, because the grid covers smaller errors. It doubles the radius without hitting the upper cap from there, increasing $F$ by one. Whenever a clean round starts at $a=a_*$ with $e\le1$ it maintains the maximum and records the right integer. Even in a spoiled round the new relative error is at most $2(e+2)$, and $F$ drops by at most seven.

More explicitly every clean round starting at $a<a_*$ or with $e>2$ gains at least one. A clean round starting at $a=a_*$ and $e\le2$ records the right answer and loses nothing. In $8a_*$ rounds with at most $a_*/4$ spoiled rounds, at most $a_*+7a_*/4$ clean rounds can be of the first type. The median is correct. Thus if each of the $4H+1$ parallel tests per round has at most $\eta J$ errors, fewer than or equal to $32(4H+1)\eta J$ scalar results can be wrong. Fix $\eta$ so this is at most $J/1000$. This argument tolerates errors chosen after all previous observations.

## A constant-gap sign construction for all tests at once

Let $R$ be the first power of four at least $16\log_2(4d)$. Use a constant number of vector registers of length
$$
                   M=4LdR.
$$
The axes are coset (one dummy), functional, position in $X$, and digit lane in $[R]$. The normalized Walsh matrices on the position and digit axes are denoted by $W_d,W_R$. All requirements below hold for sufficiently large $d$. The hidden scalar is $t$.

### Computing the measurements on the line

Start with $T=t\mathbf1_M$ by requiring every nonconstant Walsh coefficient of $T$ to vanish. On the position axis select just the position zero of $T$ and apply $W_d$. This gives $t\mathbf1_d/\sqrt d$ in every block. Apply $W_d^\top A/\sqrt d$, giving
$$
                      Z=t W_d u/d.
$$
For a public convolution vector $c$ from (1), use the diagonal
$$
          \lambda=(\sqrt d\, W_dc)/(4d),\qquad
                 W_d \operatorname{diag}(\lambda)Z=tg/(4d^2),     \tag{2}
$$
by the Walsh convolution identity, with $g$ here the block of answers. Walsh computations on public $c$ cost $\widetilde O(d)$ in total. Zero the dummy block by choosing $c=0$ there.

Use the following device for all multiplications by prescribed signed dyadics of modulus less than one. Data $v$ repeat across the digit lanes. Store the bits of the absolute multiplier, padded with trailing fractional zeros, **least significant first** across the lanes. Using masks and a signed permutation get $Y_i$ equal to the signed data or zero as specified by bit $i$. Require
$$
                    2U_i=U_{i-1}+Y_i,\qquad U_0=0
$$
on lanes $1,\ldots,R$, where index zero denotes the missing input. The last lane gives the desired product. The matrix is $2I-S$ for a zero-filled shift, with inverse norm at most one. Thus a growing digit count does not produce a shrinking gap. Only a constant number of registers is needed. For example split $U=P+Q$ off and on the last lane, tie $U'=U$, and impose $U+U'=JP+Y$ with $J$ here the cyclic forward permutation of lanes.

Use this device on $Z$ with $\lambda$, retain just the last lane and apply $W_d$ there. Subtract $tp/(4d^2)$ in that lane from a parallel device on $T$. Apply $W_R$ and undo its known last-column signs. All lanes now contain
$$
                       t(g-p)/(4d^2\sqrt R).
$$
For the sign solver, use centers $p-r/8$ and $p+r/8$ instead, in two separate calls, and accept for signs indicating a point between them. The centers after this extra shift have absolute value at most $5d^2/4$. At distances at most $r/H$ or at least $r/4$ the relevant signs have margins at least $r/16$ before scaling. This gives the required test even if signs near either endpoint are arbitrary.

For the magnitude solver multiply by a further positive dyadic $\gamma_r$ separately for each test, using the repeated values just obtained. Keep the last lane only, apply $W_R$ and undo the public signs. The measured coordinate, repeated $R$ times, is
$$
                    t\gamma_r(g-p)/(4d^2R).                        \tag{3}
$$

### Why these are actual well-conditioned sign submatrices

Use the [paired slots and half-support doubling](line.md#a-constant-number-of-gates). We detail the bounds needed for uniformity.

* Split a register into masked parts by disjoint prescribed supports and a sum equation. A sign or permutation is absorbed into the coefficient of an equation. In each vector equality multiply by normalized Walsh, giving one signed normalized Hadamard per input. Use explicit ties if a term must be repeated.
* For an orthogonal gate $v=F^\top G w$ impose $Fv=Gw$ with normalized sign matrices $F,G$. On an axis of size $a=d$ or $R$ one may realize $W_a$ by the two bent matrices from [the line construction](line.md#a-constant-number-of-gates). To realize $W_d^\top A/\sqrt d$ use $W_d,A/\sqrt d$. Tensor each pair with the same normalized Walsh on all complementary axes, so these are genuine order-$M$ sign matrices and the other axes are left unchanged.
* The number of registers and equations is bounded by an absolute constant, since the digit recurrences are simultaneous vector equations. Fix a constant outer Walsh order $B$ large enough for all paired slots, the copy checks and logical rows, in either mode. Use pair checking by reversing one pair at a time as in the line construction. Then the specified half submatrix has side $n=2B^2M$. Each read costs at most one original sign and polylogarithmic work.
* At $t=1$, every register is bounded in peak by an absolute constant. For (2) use $\|u/d\|_2=1$ and $\|\lambda\|_\infty\le1/4$. The recurrences are averages, and the last Walsh on each single active lane distributes its magnitude. The line is unique since $T$ determines everything. Its full norm at $t=1$ is between $\sqrt M$ and $C_0\sqrt M$ for a known absolute $C_0$, including all copies. For example take ten times the number of registers including ties, and increase $B$ if needed so $2B^2\ge C_0^2$. Thus $T$ supplies a valid anchor, the coordinate bound holds for a fixed $C$, and at unit normalization
$$
                   1/(C_0\sqrt M)\le |t|\le1/\sqrt M.              \tag{4}
$$
* For the gap, copy pair differences cost at most $B$ times the inner residual norm each by subtracting the reversed equations. After restoring ties, each logical residual is bounded by a constant times the original residual. Correct $T$ to its mean by orthogonality. Recompute all gates in order. Mask splits use disjoint supports, ordinary gates have bounded norms, and each digit system has a bounded inverse even after eliminating copies. Explicitly the three equations for $U,U',P+Q$ with errors at most $e$ give error at most $3e$ in $(2I-S)U-Y$, by substitution. This proves distance to the inner kernel at most a constant $K$ times the inner residual. As in [the gap calculation](line.md#the-gap-and-decoding), restriction of the doubling involution to the first support is the inner Gram. Its positive spectrum is at least $K^{-2}$, so the doubled distance costs at most $(2K^2+1)\sqrt2$ times the final residual. This gives one fixed $\sigma>0$. All constants are independent of the thresholds and the digit count.

### Scale and fraction of unreliable answers

Fix $H$ a power of two at least $32C_0$. For the magnitude test choose a power of two
$$
       8 C_0\,\tau\,4d^2 R\sqrt M/r
        \ \le\ \gamma_r\ \le\ H\,\tau\,4d^2 R\sqrt M/r .
$$
This choice depends only on public data. It is less than one at all scales eventually since $M\ge dR$, $\tau=n^{-3}$ and $r\ge1/4$. Since $r\le2d^2$ and $M=d\,\mathrm{polylog}(2d)$ it is larger than $d^{-4}$ eventually. Thus $R$ bits suffice for this and the previous dyadics, even with the fixed grid constant $H$. By (3) and (4) a clear answer is forced at distance at most $r/H$ and a set answer at distance at least $r/4$. For the sign version the unit margin on the required comparisons is at least $r/(64 C_0 d^2\sqrt{RM})>\tau$ eventually.

Vote on the $R$ measured copies, using even just one physical slot per lane. At most $2\delta n/R$ required decisions per call can be wrong. Allowing two calls for the sign version, take $4\delta n/R\le\eta J$, possible with an absolute positive $\delta$ since $n/(RJ)=8B^2/3$. This is why the simultaneous digit recurrence and the final distribution over lanes matter. Using only the last coordinate in each chain would lose the constant fraction.

All searches, circuit masks and field data cost $\widetilde O(d)$ work including the $O(H\log d)$ calls under the hypothesis. Small bounded orders may use direct scans. The absolute constants in this argument are large. The construction addresses worst-case asymptotic work, not practical code rates.

## A small example and the boundary

Take $d=4$ and $u=(2,2,2,-2)$. In the field with defining polynomial $Z^4+Z+1$ and $X=\{0,1,2,3\}$ in binary labels, $D(Z)=Z^4+7Z^2+6Z$ with field labels for the coefficients. The four low-bit vectors are $0000,1111,0001,0001$. In particular reducing (1) modulo two only once would miss every nonzero sum. The four recovered polynomials are $0,6,Z^3+3Z^2+2Z,Z^3+3Z^2+2Z$. Digit subtraction works unchanged on the negative coordinate.

Run `python3 -B artifacts/hs-actions/code_check.py`. The [component check](code_check.py) uses all binary linear forms on the small field directly, exhaustive outer decoding, and an alternative interval tree with endpoint checks for signed comparisons. It checks the digit arithmetic and the convolution at twice the gain in (2), with the comparison computed separately.

Run `python3 -B artifacts/hs-actions/unsigned_check.py` for the [magnitude search](unsigned_check.py). The test enumerates allowed transitions, including wrong final answers, and checks both normalization extremes at sample scales. Neither script constructs the full lifted table or benchmarks the asymptotic algorithm.

For higher-dimensional kernels a new call can select a different vector. The scalar $g$ being searched for then need not stay fixed. The argument here cannot decode such changes as a small set of corrupted bits. In the other direction, a product routine with a constant fraction of wrong **ordinary outputs** in both orientations need not determine the table or even its sums, by the [rectangle example](correction.md#endpoint). It is the extra choice of coded linear forms on the lifted line that permits this error level.
