# Checking a sparse bank only on large predicted outputs

Suppose the raw sign Hadamard $A$ of order $n$ has a fast sign predictor
$B$ at distance at most $nK$ with the [charged circuit and scalar access
assumptions](orthogonal.md), $K\le\operatorname{polylog}(2n)$.
Let $J$ be the columns on which $B$ makes any error and let $I(S)$
be the rows on which it makes an error in a set of columns $S$.
Neither set is supplied.

Fix $b\ge1$ and put $\alpha=(1+2\sqrt b)^{-2}$. For every row of the
real bank let $S$ be its support. Suppose
$$
          |S|\le (mn)^\alpha\operatorname{polylog}(4mn),
          \qquad |I(S)|\,|J|\le bn.                                \tag{1}
$$
Then deterministic [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
for all $m$ rows together costs $\widetilde O(mn)$, including all
observations and setup. For instance, errors anywhere in an **unknown**
rectangle of area at most $n$ allow supports up to $(mn)^{1/9}$ times
log powers. A single legal rectangular switch has this area. The circuit
may be nonorthogonal, and the algorithm needs no Walsh coordinates.

## Two exponential weights for one bank

At a [mask proposal](prediction.md#one-bank-on-one-supplied-table)
the current circuit $C$ is Hadamard and its errors are a subset of
the original ones. Write $\lambda=\sqrt{2\ln(4mn)}$,
$T=\lambda/(1+2\sqrt b)$, and normalize the nonzero inputs to $u$.
We can choose signs $s$ with
$$
 z=C\operatorname{diag}(s)u,\qquad
 |z_i|\le\lambda-\ln(7/6)/\lambda,\qquad
 \sum_u |\{i:|z_i|>T\}|\le24mn\exp(-T^2/2).                         \tag{2}
$$
Zero inputs can use the zero vector. The sum counts bank indices.

Use [the circuit walk](../kh-sprint-2026-12-19/h1/circuit.md) on two
copies of each input, $u$ and $(T/\lambda)u$, **without renormalizing
the second copy**. Keep the exponent parameter $\lambda$. Give each
signed test in the first copy initial weight $(7/8)/(2mn)$ and in the
second $(1/8)/(2mn)$. To see that this modification suffices, take the
[scan parameters](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions)
for $4mn$ signed tests. The derivative bounds use only the norm upper
bound one and $\lambda\le\sqrt{2\ln(8mn)}$. The initial weights sum
to one, so the same potential argument gives final sum below $1.5$.
For either copy with effective exponent $a=\lambda$ or $T$, the
individual sign-factor inequality gives
$$
              W_{i,\sigma}^{\rm final}\ge
              W_{i,\sigma}^{\rm initial}
                      \exp(a\sigma z_i-a^2/2).
$$
Here the quadratic term uses the actual squared norm bound of the
scaled input. The first weight gives the stated margin. Each pair
above $T$ costs at least $\exp(T^2/2)/(16mn)$ in the second copy.
This proves (2). Evaluating $C$ on the signed bank afterwards and
listing the pairs takes $\widetilde O(mn)$ work.

## The effect of a miss

For each bank row read $A$ on $H\times S$, where
$H=\{i:|z_i|>T\}$. The total size is $\widetilde O(mn)$ by (1) and
(2). Compare with $C$ by [packed singleton queries](../hs-actions/repair.md#extracting-the-two-lists)
in batches of at most $n$. On any difference return that row for the
retry. Otherwise put
$$
  D=(C-A)/2,\qquad v=\operatorname{diag}(s)u,\qquad y=Dv.
$$
Then $y$ vanishes on $H$ and outside $I(S)$. Since $z-2y=Av$ has the
same norm as $z$, we have
$$
       \|y\|_2^2=\langle y,z\rangle\le T\sqrt{|I(S)|}\,\|y\|_2 .
$$
Also $D=-CD^\top A/n$, so $y$ belongs to the span of the columns of
$C$ indexed by $J$. Each row of these columns divided by $\sqrt n$
has norm $\sqrt{|J|/n}$, and the columns so divided are orthonormal.
Consequently
$$
        \|y\|_\infty\le\sqrt{|J|/n}\,\|y\|_2\le T\sqrt b .
$$
On $H$ the actual outputs already agree with the prediction. Elsewhere
they have magnitude at most $T+2T\sqrt b=\lambda$. The mask is safe to
return. This is precisely the required verification or differing-row
interface. The [scalar repair](orthogonal.md#why-an-interruption-pays-for-a-pass)
only patches confirmed errors, so (1) remains available throughout
its polylogarithmic number of retries.

## A sharp factor in the estimate

Take binary Walsh and a coordinate subspace $R$ of size $r\ge2$.
Negate $R\times R^\perp$. This preserves orthogonality by character
cancellation. Take $z$ equal to $+1$ when the row projects to zero
on the coordinates of $R$, and $-1$ otherwise. Then $v=C^\top z/n$
has unit norm and support in $R$. For the zero row, $y_0$ equals the
average of $z$ over $R$, namely $2/r-1$. The actual output is
$3-4/r$, approaching three times the predicted peak. This tests the
transfer estimate with threshold one, independently of the walk.

The product in (1) concerns the entire set $J$ even for a small
support $S$. A total of $n$ errors alone allows both projections of
the error set to have size $n$, as in the [diagonal example](../kh-sprint-2026-12-19/h1/trade_rank.md#two-boundary-cases).
