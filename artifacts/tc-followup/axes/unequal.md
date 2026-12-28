# Unequal ranks and spare singular directions

The [isoclinic formula](isoclinic.md) also gives an explicit class containing one arbitrary flat interaction and *any number* of higher-amplitude directions outside it. Keep the same ternary model and notation. Let the second product have rank $p$, exactly $p$ columns and all positive singular values $d_2$. Let the first have any width, rank $q\ge p$, and smallest positive singular value $d_1$. The upper bound one on all singular values stays in force. Write $P$ for the image projector of the first product and $V$ for an orthonormal frame of the second image.

Suppose $V^\top P V=\cos^2\theta\, I_p$. Normalize the budget as in the equal-rank formula, now with $N_1=\|C_1\|_*-\|C_1\|_F^2$. Then (1) of that note is a **lower bound**. It is exact at every budget if $PV$ lies in the left singular subspace of the first product at $d_1$. This includes a flat first product of any rank at least $p$. One may reflect an exact curve to handle the exchanged roles. For $p=1$ the second width restriction is unnecessary, since a right rotation of the single row direction to one axis weakly decreases every entrywise row cost, and all entrywise floors in the construction are attainable. In particular, a line against a flat projector of arbitrary rank has a complete answer at every budget.

## Proof

The two-projection estimates for $R,S,W,X,Y$ in the [equal-rank proof](isoclinic.md#why-mixing-the-planes-cannot-help) only use the common-angle identity on $V$ and retain $g\le p\le q$ orthonormal columns. It suffices to replace their first estimate by
$$
 \|T\|_{1,e}-\|T\|_* \ \ge\ d_1(X+Y-g)
$$
for the actual oriented first product $T=U\Lambda Z^\top$, with $U,Z$ thin orthonormal frames. Let $M=U^\top SS^\top U$. The nuclear norms of the two row restrictions sum to
$$
 \|M^{1/2}\Lambda\|_*+\|(I-M)^{1/2}\Lambda\|_*
 \ \ge\ \operatorname{tr}\big((M^{1/2}+(I-M)^{1/2})\Lambda\big).
$$
This follows from the right Grams and the trace bound. Subtract $\operatorname{tr}\Lambda$. The matrix $M^{1/2}+(I-M)^{1/2}-I$ is positive semidefinite. Its trace is $X+Y-g$, using the matching nonzero spectra of $M$ and $S^\top P S$. The trace against $\Lambda\succeq d_1I$ proves the inequality. All subsequent steps giving (1) and the mixture line as lower bounds apply without change.

For attainment first treat $0<\theta<\pi/2$. The frame $PV/\cos\theta$ lies in the smallest positive singular subspace by hypothesis. Use its $p$ columns as left singular vectors. The remaining $q-p$ left singular vectors can be chosen orthogonal to the whole second image, since the projection of that image into $P$ is already spanned by the chosen frame. Use the $p$ independent plane rotations from the formula, and put the spare directions on their own coordinate axes. They incur just their individual nuclear floors. The same lift and private rotations realize the result. When $\theta=0$ the second image is contained in an eigenspace, and when $\theta=\pi/2$ the images are orthogonal. In either case use a simultaneous singular basis. The size of the spare singular values changes the baseline and does not change this frontier of excesses.

## Why the eigenspace hypothesis matters

In two output dimensions let $A=I$, $C_1=\operatorname{diag}(1,1/2)$ and $C_2=(1,1)^\top/\sqrt2$. Here $p=1$, $q=2$ and $\theta=0$ since $P=I$. The projected line is not a singular line. The lower bound predicts zero necessary excess. Simultaneous attainment is impossible because the two output Grams do not commute. The [two-dimensional frontier](../../tc-overnight/shared/theory/nuclear-axes.md#exact-budget-law-when-the-products-together-have-rank-at-most-two) gives first loss $6/\sqrt{10}-5/4$ at the second floor, strictly larger than $1/4$.
