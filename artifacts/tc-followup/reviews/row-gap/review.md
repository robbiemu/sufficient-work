# When even the permanent loser must be read

**Supported.** This internal Codex audit checks the [65 arrays](../vector-cost/row-gap.md)
and [random orientations](../vector-cost/review.md) at the [pinned revisions](inputs.sha256).
For any announced **distinct** mask pair choose one endpoint $a$ and
its library. At $\rho=4/5$ and gap $1/320$, exact answers require all
64 individual rows in the worst case. The library can depend on $a$.

## Recover the changed row from the desired comparisons

Use the [public scales](../../information/margin.md), $K=4V$,
$A=(V^+)^\top$ and $S=15360 V^\top GV/\gamma$. The initial diagonal is
960 at $a$ and 15360 elsewhere. The off-diagonal entries are 3060 on
edges at $a$ and 12240 elsewhere. Every off-diagonal cosine is $255/320$.

For row $u$ set $z=-12 K^\top e_u/K_{ua}$ and change $S$ by
$e_a z^\top+z e_a^\top$. Under [unit-diagonal restoration](../../information/three-queries.md)
the entry change in $15360G/\gamma$ is
$$
(A_{ia}-A_{ja})((Az)_j-(Az)_i).
$$
Since $AK^\top=4(I-\mathbf1\mathbf1^\top/64)$, $Az$ is constant off
$u$. The [independent check](check.py) solves for $A$ by elimination
and projects all 4,032 restored row changes back onto the masks. The
new diagonal at $a$ is 936 and the incident entries are 3048, 3064 or
3096. The permanent loser has membership code $-1$ in every mask,
giving 3048 on every incident edge. Even here
$3048/\sqrt{936\cdot15360}>257/320$. Centering gives this row weight
$-1/4$ in every update. A single weighted squared norm at $a$ separates
the two answer strings on this library.

## Fixed queries and actual gradients

The check covers the cutoff intervals including ties and the 3,969
strict ordered pairs. Even giving the three query vectors and prescribed
candidate blocks $P$ leaves the same uncertainty. Put $p=2\epsilon^2$,
$y=\gamma(1923/16)^2$. Each prescribed squared norm is below $p$, so
$PP^\top\preceq64pI$. The off-diagonal change before diagonal scaling
has operator norm at most $3\sqrt{62}/320$. Thus $S/15360$ has eigenvalue
floor $(1-255/320-1/40-24/320)/16=33/5120$.

Test $G-64pI$ in the basis $[\mathbf1/64,V]$. The centered Gram diagonal
lies in $[0,y]$ by the inverse row bound. Each contrast has positive
and negative masses 12, so each mean cross term has magnitude at most
$6y$. With $\operatorname{tr}(V^\top V)=63\cdot12$, the Schur test gives
$$
(1-y-p)(33\gamma/5120-64p\cdot63\cdot12)>15\cdot63(6y)^2>0.
$$
Hence the residual hidden Gram is positive definite. Fix the unchanged
63 hidden rows. Their dots with the new row determine its projection,
and the positive Schur complement supplies its perpendicular length.
This realizes every alternative in the same 64 hidden coordinates.

For readout and remaining blocks $(h_i,u_i)$, use the bias-free logit
$2r^\top(h_i+(w^\top u_i)e_*)$ with $e_*$ orthogonal to the readout
features. At $r=e_*,w=0$ the label-zero logistic gradient is exactly
$(h_i,u_i)$, including for queries. Direct access to the active candidate
feature table would violate the observation rule.

## Hard caps and independent coins

Let $\alpha$ be baseline false-positive probability and $\beta$ the
worst alternative false-negative probability on the announced pair.
Whenever the baseline answers no, the same coins miss at least $64-q$
alternatives under a cap of $q$ row replies. Thus
$$
\beta\ge(1-q/64)(1-\alpha).
$$
Uniformly sample $q$ distinct rows. Output the changed string on a
detected difference. Otherwise choose it with probability $\alpha$.
This attains equality, even for the entire table. The exact minimax
error is $(64-q)/(128-q)$, giving $1/65$ at 63 rows. Forbid false
positives and the optimum is $1-q/64$. Forbid false negatives and
$\alpha=1$ below 64 rows. Both errors vanish at 64. An expected cap
changes the latter limit. Reading everything with probability $q/64$
and otherwise predicting the changed string has $\beta=0$, $\alpha=1-q/64$.

## Random orientation and scope

For a fixed positive definite hidden Gram, rotate one factor by an
independent Haar orthogonal map. Freeze the strategy coins. Given a
prefix, the earlier weights are determined and the map on their hidden
span is fixed. The remaining map is Haar between the complements
by invariance under rotations fixing those images. The next residual
therefore has uniform direction, with
no draw for zero length. After fixing that image the same conditional
law holds on the smaller complements. The [scalar simulator](../three-query-lower/vectors.md)
knows the projection and length, so reproduces this law through stopping.
Always choosing a fixed first axis could force a null event. Gaussian
first weights give probability zero of that axis for each invertible
hidden factor.

With joint measurability and every hidden rotation allowed, Fubini
transfers pointwise error guarantees to the simulator. At most
$q(q+1)/2$ scalar replies suffice, or $q(q-1)/2$ for individual
rows with public norms. The
[scalar argument](../three-query-lower/review.md) rules out almost-sure
exact preprocessing below 63 arbitrary weighted vectors on its open
family at an existential gap. It gives no matching bounded-error curve
for that family. At $1/320$ the row lower bound extends to all compatible
arrays. The matching guessing rule uses the library. All scores are
already known, so [T's cutoff savings](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
remain separate.

## Replay

Both submitted outputs matched. From the repository root, reproduce
them and the [independent output](check.txt) with Python 3.11.15.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/row-gap
v=artifacts/tc-followup/reviews/vector-cost
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$v/row_gap.py" | cmp - "$v/row_gap.txt"
python3.11 -B "$v/check.py" | cmp - "$v/check.txt"
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
