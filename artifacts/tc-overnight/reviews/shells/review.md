# Independent review of the shell test for centered updates

**Verdict.** I support the [direction result](../../t/theory/direction-shells.md) at SHA-256 `4b1eeb6ca6e597b8d450723ed17fb5765276f127419be1269ddcf3d6b61b353d` under its product-of-shells model. The [supplied replay](../../t/theory/direction_shells.py) reproduced the [saved output](../../t/theory/direction_shells.txt) exactly. I checked the argument independently in a fresh Codex context. The [input manifest](inputs.sha256) pins the evidence, the [earlier argument](../../t/theory/direction-general.md) and [question T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

T asks for a fixed score and cutoff, exact evaluation of ambiguous examples, and a count of evaluations saved. This result addresses the related direction question for a single checkpoint with exact pool centering. The family certifies a direction with no candidate side reads under promised bounds. On one panel exact top-set selection needs all $2m$ A and B reads. That comparison uses two different outputs. The separate fixed-cutoff argument in the earlier note has its own accounting. The direction result alone leaves T open.

## What makes the test exact

* At the actual last winning row, set the pivot to its score and ID. Every required strict inequality has a positive gap, and there are finitely many. Conversely a tied winner and loser must have IDs on opposite sides, in the correct order. A fixed universal positive slack could lose arbitrarily close completions. Allowing zero slack could admit the wrong winner. The squared failure test separately catches zero norms and negative dots, including an antiparallel pair.
* For each class the lengths of the perpendicular vector sums fill the interval in the note. Adding length $w$ to a resultant in $[l,W]$ gives minimum distance from $w$ to that interval and maximum $W+w$. The angle and old length range over a connected rectangle, so intermediate lengths occur. A rotation realizes any requested direction in the plane. Distinct classes use disjoint rows.
* An actual failure with positive squared norms $A,B$ remains an affine strict failure on the slice $B=(B_0/A_0)A$ of Gram matrices. A zero norm needs just its own affine equality. There are at most five linear restrictions including the four diagonal entries. For rank at least three the symmetric perturbation space has dimension at least six. The diagonal equations force any nonzero admissible perturbation to have both signs, since the factor rows span and would otherwise all lie in its kernel. Both singular endpoints exist. At least one preserves the strict failure by affinity. Factor rank drops and the row scores stay exactly fixed. This argument needs no nonvanishing head update.
* In the [independent replay](check.py) a rank-three example has $(A,B,C)=(26,104,48)$ with $C=x^\top y$. At $\rho=19/20$ this fails. Two planar endpoints give $(18,72,28)$ and $(34,136,68)$. Only the first still fails. Another example has $A=0$ throughout. Body dimensions one and two require the specified zero or signed perpendicular components, respectively.

## Repetition and projections

For a fixed cut, negating the score and reflecting the axial coordinate handles upper bounds. With a nonnegative lower threshold, the score at the least allowed radius determines axial feasibility. The right-hand side is convex as a maximum of convex functions. Removing the inner radius makes the feasible set convex, and restoring it retains the maximal perpendicular length at each feasible axial coordinate. For a negative threshold the outer sphere achieves the least right-hand side. Thus the upper boundary is concave in both cases. Averaging rows gives the required upper bound. Equal copies at that boundary produce the whole perpendicular disk for two or more rows, even at fixed radius.

For a singleton the disk relaxation can reverse the test. Take two identical unit heads, query equal to that head, zero validation body, $k=1$, and fixed body radii zero and one in ID order. Both selections are the first row. The two centered norms are always $1/2$. A spurious zero is possible if the second row has axial coordinate zero and its unit perpendicular vector can be replaced by zero.

For fixed winner counts the body witness can be permuted within each block split by type, head status and priority side. It leaves $x$ and the body of $y$ unchanged. At each passing vertex, $x^\top y\ge\rho\|x\|\|y\|>0$. Hence the dot stays positive at every convex combination. The triangle inequality gives the required angle there, including equality at the target. This relies on $\rho>0$.

A common exposing direction orders each block. Perturb it off the finitely many hyperplanes for distinct within-block heads. Independent columns preserve the comparison space. After scaling all signed gaps to at least one, moving in the null space of tight differences can decrease some slack gap until the first new constraint becomes tight. Its normal increases the span. This yields the stated signed systems, with one order at rank zero. The replay checks every count pattern on an eleven-row repeated type, comparing to a direct planar hull including duplicate heads.

For $h$ types there are at most $4h$ blocks before assigning counts and $8h$ after splitting winners from losers. Per nonempty final block use an axial average, perpendicular length, positive score denominator and two sum coordinates. Together with threshold, slack and query length this uses at most $40h+3$ real variables and degree at most four. Squared lengths handle zeros directly. For rational inputs sorting the head scores takes signs and squared comparisons. All head products and fixed-rank linear systems have polynomial bit cost. Thus for fixed $h$ and affine head dimension, fixed-variable real feasibility gives the stated polynomial bound in body dimension at least three. I used this standard theorem as a premise and did not check the external citation.

An uncertain query length needs an effectively semialgebraic permitted set for the stated algebraic decision method. A rational interval suffices. The existential characterization still makes sense with a general permitted set. Correlations that remove completions retain sufficiency and can prevent a converse.

## Separate derivation for the C radius

Use the note's scaled logistic gradients. The validation body has length $1/3$. C has negative numerator throughout, and every A beats zero. In the favorable axial orientation for B of length $r$, the sign comparison against the least A reduces to

$$
11(17+2r)^2-289(10+r^2)=(17-5r)(17+49r).
$$

The tie favors A. Any entering B therefore has length strictly below $17/5$. The extremes for unwanted A and B and zero for requested winners realize every A/B subset of size $m$.

For a full exchange, let $o$ be the common body center, $\Delta=b-a$, $\delta=\|\Delta\|$, and $D=(\delta-2-2R)_+/4$. Projecting $4o=2a+\Delta-2d$ gives $|o^\top\Delta|\ge\delta D$ and $\|o\|\ge D$, also valid for $\delta=0$. Set

$$
t=\|o\|^2-D^2,\quad L=135-\delta^2/4+D^2,\quad Q=144(36+\delta^2)+36D^2.
$$

The dot product is $L+t>0$. Expanding the squared norms and subtracting the squared dot gives

$$
\frac{1}{\cos^2(x,y)}
\le 1+\frac{Q+(36+\delta^2)t}{(L+t)^2}.
$$

The right side decreases with $t\ge0$ since $(36+\delta^2)L<2Q$. At $t=0$, $Q$ increases with $\delta$ while $L$ decreases, since $D\le\delta/4$ and its slope is zero or $1/4$. Hence use the limit $\delta\uparrow22/5$. This gives exactly equation (1) for every $0\le R\le2$. At fixed $\delta$, $Q/L^2$ decreases with $D^2$ because $36L<2Q$. The squared limits at zero and on the plateau in [the transcript](check.txt) thus bound all intermediate values.

For a partial exchange use $x_1,y_1,z$ as in the note, with $o$ the body center of $x_1,y_1$ and $z_b$ the body of $z$. The arithmetic-geometric mean inequality gives

$$
\|z\|(\|x_1\|+\|y_1\|)
\le 306+\|z_b\|^2+\|o\|^2+\delta^2/4 .
$$

The common C average cancels from $z_b-o=(3a'-b'-a-b)/4$. The difference has norm at most $(3+10+1+17/5)/4=87/20$. As $\rho=\gamma(R)<413/500$, the mixed coefficient in the note is at least

$$
288-\rho(306+\delta^2/4)-\|z_b-o\|^2
>288-\tfrac{413}{500}(306+121/25)-(87/20)^2
=616183/50000>0 .
$$

Here $2z_b^\top o=\|z_b\|^2+\|o\|^2-\|z_b-o\|^2$, and the discarded term $(1-\rho)(\|z_b\|^2+\|o\|^2)$ is nonnegative. This works over the entire radius range. The unchanged endpoint has nonzero head and cosine one. The full-exchange endpoint has strict margin by the strict B bound. The expansion therefore keeps strict margin at every mixture.

Taking axial A at $-1$, B approaching $17/5$ from below and C at $\min(R,6/5)$ attains the bound in the limit. Equality of the B length restores A, explaining nonattainment. At $\rho=33/40$ the change occurs for $0.185725<R<0.185726$. At $R=0.19$, B length $3.399999$ already gives a strict violation. All radii still pass at $0.80$.

The [one-row flips](../../t/theory/direction-general.md#what-the-information-saves) remain valid since C can be zero for every radius. With all A at $-4/5$ and B at $-1/4$, lowering any A to $-1$ or moving any B to zero changes the answer. This forces all $2m$ reads on that panel given independent fields and no aggregate oracle. Reading or establishing the promises, measuring the validation gradient and computing the actual update need separate accounting. No timing, training, workload prevalence or floating-point claim follows. A useful follow-up is to measure the cost of producing valid repeated types on a real adapter, including fallback.

## Reproduction

From the project root after placement, use Python 3.11 with assertions enabled. I used Python 3.11.15 and the standard library. The checks are deterministic. The eight-row replay uses two body coordinates and compresses the C assignments by their sum, since all C rows lose. The finite cases exercise the proofs and the two signs of the score constraints.

```sh
set -e
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/shells
theory=artifacts/tc-overnight/t/theory
(cd "$review" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$theory/direction_shells.py" | diff -u "$theory/direction_shells.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```
