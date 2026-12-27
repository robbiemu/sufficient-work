# Internal check of the finite-shift product frontier

26 December 2026. This independent Codex check supports the matrix claims
of [the note](../../lattices/finite-shifts.md) at SHA-256
`86a8e7c6a61aba26c7438978a15c0ae1ecde57b0d96e86a181bb247e155b1d3c`
and reproduces the [planned norm screens](../../plans/finite-shifts.md).
I take the scalar optimum and the pairwise shift generator as premises for
this check. This is an internal AI review. It provides no outside-author
review or settlement decision.

## Contract and lower bound

Condition on the two supplied batches, the weight, the header, output
signs and encoder maps. All are fixed before the state words and private
draws. Each scalar guarantee averages over **both** kinds of randomness.
For example at $N=4$, weight center zero and shift index zero, (24)
decodes $1/8$ for every allowed private draw. Unbiasedness conditional
on that word would be too strong. Conversely a scheme allowed to choose a
state law after seeing the center or to lower the variance at just that
center cannot use the uniform scalar converse without further argument.

Write $E,F_i$ for weight and activation errors and let
$P=\mathbb E[E^\top E]$, $Q_i=\mathbb E[F_i F_i^\top]$. The scalar
lower bound $a/12$ applies in fine units. Uncorrelated coordinates in
each weight row and each activation column give $P\succeq pI$,
$Q_i\succeq qI$ with $p=ma/12$, $q=32ad^2/12$. Different rows or
columns may be dependent. The two tasks may share activation shifts.
With $U,Y_i$ the centers, the three random terms $EY_i, UF_i, EF_i$
have zero means and zero mutual expected inner products by independence
of $E$ from each entire $F_i$ and centering. Their expected squared
norms are

$$
\operatorname{tr}(P Y_iY_i^\top),\quad
\operatorname{tr}(Q_i U^\top U),\quad
\operatorname{tr}(P Q_i).
$$

The last identity follows by conditioning on one side. Replacing the
two matrices by their lower bounds decreases the sum weakly since the
trace of a product of two positive semidefinite matrices is nonnegative.
The transmitted shifts and separate private draws in (24) attain both
matrix bounds. No independence across output entries is needed.

## Optimum and boxes

Use $U=O\sqrt p M$, $Y_i=X_i/\sqrt p$, $\sigma^2=pq$. Minimizing
$\|X_i\|_F^2+\|MX_i-C_i\|_F^2$ gives the common ridge operator
$(I+M^\top M)^{-1} M^\top$ applied to each $C_i$. Use it also for
the unpriced task at either endpoint. With $G=MM^\top$ the resulting
loss pair is

$$
D_i=64\sigma^2+\sigma^2\operatorname{tr}G+
\operatorname{tr}\big[C_i C_i^\top(I+G)^{-1}\big].
$$

Let $T=tC_1C_1^\top+(1-t)C_2C_2^\top$. In a basis diagonalizing $T$,
each diagonal entry of $(I+G)^{-1}$ is at least the reciprocal of the
corresponding diagonal entry of $I+G$, by Cauchy–Schwarz. Minimizing each
diagonal term $\sigma^2 z+\tau^2/(1+z)$ over $z\ge0$ gives
$z=(\tau/\sigma-1)_+$. Taking $G$ diagonal there attains all those
bounds. Its rank is at most 64 by the column count, so (27) follows
even at singular-value ties. Every positive direction lies in the image
of $A$. Thus $L=\sqrt p A^+M$ and
$R=(I+M^\top M)^{-1}M^\top A/\sqrt p$ implement both centers with
the required shared maps. A common right orthogonal rotation of $M$
and its inverse on $X_i$ preserve the losses.

For $Z=\operatorname{tr}G$, the active count $j$ gives
$Z\le\sqrt j F/\sigma-j$. At $F/\sigma\ge16$ the maximum is
$8F/\sigma-64$. If $W^2\ge pu$, evaluate this bound at
$\sigma=\alpha F$ and use monotonicity for larger steps. Otherwise
$Z\le8F/\sigma$ gives the replacement threshold. For $F=0$, $Z=0$.
After a signed Hadamard rotation from orthogonal columns, each weight
column has squared length $pZ/64$. The output signs bound squared
entries by $upZ/64\le W^2$. For the inputs the ridge filter has norm
at most $1/2$. The inner signs therefore give the bound
$\sqrt v\,c/(2\sqrt p)\le Vd$, precisely the second inequality of (26)
since $\sigma=d\sqrt{p\,32a/12}$.

The sign choices exist in that order. For a nonzero input column the
normalized sign sum has squared coefficient sum $1/64$, and for an
output coordinate it is at most $2/m$ by the DCT entry bound. The
respective union bounds $2\cdot64^2 e^{-64v/2}$ and
$2\cdot64m e^{-mu/4}$ are at most $1/2$ when the relevant threshold
is below one by the logarithm constants in [the paid test](../../lattices/rotation.md).
Use the deterministic norm bound at one. This argument gives a legal
representative at each price. It need not make arbitrary unpriced
centers legal.

## Every budget

$G=(\sqrt T/\sigma-I)_+$ varies continuously with $t$, so both losses
are continuous through threshold crossings, rotations and ties. Comparing
the two weighted optima at $s<t$ gives $D_2(s)\le D_2(t)$. Consequently
each $B$ from $D_2(0)$ to $D_2(1)$ occurs. For $B=D_2(t)$ with $t>0$
the supporting lower bound is attained, and $t=1$ covers any larger
budget. At $B=D_2(0)=h(0)$ the bound from any $t>0$ satisfies

$$
\frac{h(t)-(1-t)B}{t}
=D_1(t)+\frac{1-t}{t}(D_2(t)-B)\ \ge D_1(t).
$$

Taking $t\downarrow0$ and using feasibility at zero proves equality
there too. Lower budgets are infeasible. The concave function
$x-(\sqrt x-\sigma)_+^2$ and 64 padded eigenvalues give
$h(t)\le16\sigma\sqrt{\operatorname{tr}T}$ when
$\operatorname{tr}T\ge64\sigma^2$. The quarter test implies this and
$h(t)\le\operatorname{tr}T/4$ for all prices. Apply the budget result
with $B=\|C_2\|_F^2/4$.

For a check let $m=k=2$, $A=I$, and give $B_i$ first column $15e_i$
and 31 zero columns. The passing header $d=1$ with $N=4$ gives
$\sigma=3/4$. At $t=9/25$ the two axis lengths are 9 and 12, so
$G=\operatorname{diag}(11,15)$. Thus $B=1035/16$ has minimum first
loss $555/8$ and weighted loss $531/8$. At $t=0$ the axis coefficients
are 0 and 19, giving $(4347/16,927/16)$. They swap at $t=1$.

## Two failures outside the stated hypotheses

Use $N=4$, $m=1$, $d=1$ and zero factors. All centers are zero.
The floor is $64pq=18$ per task. Keep both independent public words
and the individual scalar distributions in (24). In pairs of adjacent
coordinates, write the four private mesh offsets in the order weight 1,
weight 2, activation 1, activation 2. Each offset is a fair sign times an
independent Bernoulli indicator of probability $1/4$. The indicators are
independent of all signs. These couplings extend to all centers by using
the signs to choose halves of uniform private quantiles, with fresh
uniforms inside each half, and the ordinary ordered three-outcome law.

* **Across factors.** For the first column of the first task only, choose
  each block's four signs uniformly subject to product $-1$. Use independent
  blocks and fresh independent private draws for all other activation
  columns. Each side still has independent private draws internally. Any
  three signs in a block are independent. In particular every cross-side
  pair of scalar errors is independent. Full independence of the error
  matrices fails.
* **Within vectors.** Use identical weight signs in each block and
  opposite activation signs there in every column. Use independent sign
  choices across blocks, across columns and across the two sides. Now
  within-vector uncorrelatedness fails.

Let $w_1,w_2,x_1,x_2$ denote the four decoded errors. In each example
the four shifts in a block are independent. Conditional on the private
offsets the mean of each error is its offset divided by four.
The diagonal contributions to $\mathbb E(w_1x_1+w_2x_2)^2$ are
$2(3/32)^2$. The mixed term is $-2/4^8$ since the product of the signs
is negative and all indicators must be one. Exact enumeration in
[check.py](check.py) gives $575/32768$ per affected block, versus
$576/32768$ independently. Terms from distinct blocks have zero cross
expectation because only two shifts from each side occur, with independent
private blocks and centered coordinate products. Thus the first example
has $(D_1,D_2)=(18-1/1024,18)$, and the second has
$D_1=D_2=575/32$. All these losses scale by $d^2$ at any other header,
including the smallest. These failures show why independent public words
and scalar marginals alone do not imply the claimed product floor.

## Screen and accounting

Using the [saved scalar metadata convention](../../calibration/lattice.py),
I independently computed the required squared step from $m$, the two
energies and the largest squared column norm, including the shared power
of two. An integer square root and rounding up to the next representable
significand select the header. Each selected header and its predecessor
were checked directly in (26) with rational comparisons. The eligibility
test is $4096pq\le\min_i E_i$ with both energies positive. The separate
continuous reference uses (21) and (23).

| Shifts per coordinate | Shift bits | Development passes of 14 | Other passes of 154 | All passes of 168 | Total bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 16 | 14 | 154 | 168 | 83,671,296 |
| 1 | 0 | 0 | 0 | 0 | 83,668,608 |
| 2 | 14 | 14 | 150 | 164 | 83,670,960 |
| 8 | 18 | 14 | 154 | 168 | 83,671,632 |
| 64 | 24 | 14 | 154 | 168 | 83,672,640 |
| Continuous shared source | 0 | 14 | 154 | 168 | 83,668,608 |

There were zero abstentions. Every packet was smaller than the corresponding
raw 16-bit outputs. At $N=4$ the worst $4096pq/\min E_i$ was about
0.595320639. After all decisions the checker matched the 15 finite
aggregate rows of [the report](../../calibration/finite_shifts.txt),
including the displayed extrema and median of $16\sigma/\sqrt{\min E_i}$
to absolute tolerance $10^{-14}$. A failed sufficient test leaves the
actual minimum open. This is repeated use of the same 168 pairs.

For each preinstalled convention the charged fields are the 16-bit step,
$m$ signs, $64m$ four-bit weight labels, $64^2$ eight-bit activation
labels and the two words. The shape, chosen convention and transform
definitions are public. The maps and inner signs need no decoder field.
Choosing a convention per packet without prior agreement would require
signaling it. Private probabilities, sign search and precision require
encoder work. The screen alone cannot certify cheap encoding, numerical
realization or serving later inputs.

This addresses a restricted expected-loss case of
[GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
Arbitrary codebooks, general coupling, overload, and optimizing the
header remain open here. [C4](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md)
asks for product-preserving transforms, and [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
asks about sketch calibration costs. Neither follows from the packet
comparison. A narrower next question is which mixed fourth moments
suffice for the same matrix bound when the encoder's private randomness
is coupled.

## Reproduction

From the repository root with Python 3.11.15 and its standard library,
run the commands below. No seed is needed. [The transcript](check.txt)
hashes each comma-separated sequence of decimal headers without a newline,
in development-first layer order and projection order from
[the task plan](../../../tc-overnight/plans/shared.md). I used no saved
Gram or factor computations, new acquisitions, timing trials or external
verification. The replay takes the archived scalar norms as given.

```sh
shasum -a 256 -c artifacts/tc-followup/reviews/finite-matrix/inputs.sha256
cd artifacts/tc-followup/reviews/finite-matrix
shasum -a 256 -c SHA256SUMS
python3.11 -B check.py | diff -u check.txt -
```
