# Independent review of the rank-three solver and the unequal-rank frontier

**Verdict.** Both results hold under the stated product-unbiased, in-range ternary model with deterministic free real axes. Joint image rank at most three admits exact algebraic budget decisions and witnesses. The unequal-rank formula gives the claimed lower bound, with equality throughout the stated eigenspace class. At a strictly interior principal angle the eigenspace condition is also necessary for that formula to be sharp at every budget. The proof below identifies the gap at the second floor. [Rank-three statement](../../axes/rank-three.md) · [Unequal-rank statement](../../axes/unequal.md)

This internal automated review checks the two source files at SHA-256 `ff3792eb158164e96336393b43ee1b7446de4d4b3de0d0c447f37e47aae21dfe` and `118a8cf2ed3b4f9cf79cfedd2fb81dddea155ca23fc4ea0b1c2d80024563e2f7`, respectively. The shared-factor model matches revision `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. [Input manifest](inputs.sha256) · [Model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)

## Rank reduction and the outer decision

Factor an arbitrary oriented product as $JZ_iK_i^\top$, where $J$ is a common isometric embedding of the joint image and $K_i$ embeds the private row space. For $r\le3$, deleting a dependent coordinate by the reflection in the compression proof increases the other coordinates' $\ell_1$ sum by at most the magnitude of the deleted coordinate. This follows from $\sqrt{r(1-a)/(1+a)}\le1$ for $a\ge1/2$. Apply the resulting contraction to every column at once. Next apply it to the rows separately for each $K_i$. These operations give one $U\in O(r)$ and independent private rotations with both true entrywise costs weakly smaller. Conversely, extend the common axes first within $\operatorname{im}A$ and then to the ambient space. Lifting these axes through $A$ and enlarging a kernel basis gives a deterministic shared partial identity. The active input entries are in range since $\|C_i\|_{\rm op}\le1$. This construction realizes both entrywise costs. The integer-output second-moment bound and product means give the converse for every allowed rounding coupling. [Compression argument](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection)

The reduced objective and constraints are continuous minima over compact orthogonal groups. An empty factor costs zero and uses the unique element of $O(0)$. Feasible budgets start at $N_2=\|C_2\|_*-\|C_2\|_F^2$ by the singular basis construction. Encoding each absolute value by $z\ge0$ and $z^2=(UZ_iR_i)_{ab}^2$ fixes it uniquely. The formula for feasibility at $x$ together with infeasibility at every smaller $y$ therefore describes the exact minimum, including isolated feasible orientations and budget ties. Sampling at its value returns attaining axes.

Per feasibility test the counts are at most $3^2+3^2+3^2=27$ rotation entries and $2\cdot3^2=18$ absolute values, with degree at most four. The second test quantified over $y$ doubles those rotation and absolute-value counts. For explicitly represented rational matrices, unnormalized rational Gram–Schmidt needs at most three vectors in each of three spaces. Normalizing adds at most nine square roots of rationals of polynomial bit length. They can equally be represented by a fixed number of quadratic equations with positive-root constraints. Fixed-dimensional real quantifier elimination and sampling support the stated polynomial bit bound for the reduced graph and witnesses. Exact evaluation at a specified budget needs an exact representation, such as a rational or isolated real algebraic number. Completing the complement bases and applying dense transforms still incur work. The rank-four counterexample concerns ten independently capped one-column tasks. Its ten right rotations are signs, while grouping these columns into two products permits additional rotations.

## The private calculation

At a local minimum two columns free of zeros in nonzero rows would have variable cost $a\cos t+b\sin t$ with $a>0$ near zero. The mean at $t$ and $-t$ is $a\cos t<a$. Thus there are zeros in at least $q-1$ different columns. In two columns this gives the finite row-alignment test. In three, fix the rows $a,b$ of the prescribed zeros. For $u\perp a$ with $b\times u\ne0$, the second and third axes are forced up to signs. If $u\parallel b$, the projected two-column objective plus the fixed first-column cost gives the exact answer on that stratum. The ordered pair may repeat a row. The circle parameter misses only $u=-e$, included separately.

The vector triple product gives the manuscript's three numerators. On a fixed-sign interval the derivative of $(A+B/\sqrt Q)/d$, multiplied by $2d^2Q^{3/2}$, is exactly $a_0Q^{3/2}+b_0$. Squaring can add candidates, all of which give feasible costs when evaluated at their actual frames. If the squared polynomial is identically zero, the sign of $b_0/a_0$ determines whether the derivative vanishes on each connected piece where $a_0b_0\ne0$. Common zeros, sign boundaries, parallel choices and the missing pole are covered separately. If both polynomials vanish identically, the cost is constant on the whole sign interval.

The stated degree bound 18 is safe. In fact $\deg a_0\le2$ since the candidate cubic terms cancel. In $b_0=2Q(dB'-d'B)-dBQ'$, the only possible degree-nine terms have coefficients $4Q_4B_4$ and $-4Q_4B_4$. Hence $\deg b_0\le8$ and the squared polynomial has degree at most 16. This degree counts the parameter over the coefficient field. For arbitrary algebraic data the output can have arbitrarily high degree over $\mathbb Q$, already for $h([2^{-1/n}])$.

For an exact degree-16 example use rows $(0,0,21/4),(1,3,4),(5,-4,4)$, take the first two as $a,b$ and choose $e=e_1,f=e_2$. At $t=0$ the signs of the three columns are $(0,+,+),(-,0,-),(+,+,+)$. The replay checks the three signed polynomials as identities. Here $Q(0)=25$, $a_0(0)=-4$, $b_0(0)=500$. The unsquared equation holds, the value is $99/4$, and the second derivative is $-464/25$. This stationary point is a strict local maximum on the curve. The squared polynomial's leading coefficient is $-7040000$. Scaling all rows by $1/16$ puts the example in range and preserves its stationary axes. As a separate parallel case, rows $e_3,e_1,e_2+e_3$ and fixed $u=e_1$ give residual planar candidate costs $3,2\sqrt2$. Including the fixed row gives $1+2\sqrt2$.

## A full-rank budget with all three axes coupled

Take $A=I_3$ and

$$
C_1=\frac1{100}\begin{pmatrix}50&0&0\\1&2&0\\1&1&2\end{pmatrix},
\qquad C_2=\operatorname{diag}(1,1/2,1/4).
$$

At $D_2=N_2=7/16$, equality with the nuclear norm forces the common axes to diagonalize the simple spectrum of $C_2C_2^\top$. These axes are coordinate axes up to signs and ordering. All three off-diagonal entries of $C_1C_1^\top$ are nonzero. The remaining private minimum has the following direct certificate.

Work with the unscaled first matrix. If its largest row forms angle $\delta>0$ with its nearest signed coordinate, then $\delta\le\arccos(1/\sqrt3)<\pi/3$. Rotating it onto that coordinate saves at least

$$
50(\cos\delta+\sin\delta-1)
=2\sin(\delta/2)\,50\big(\cos(\delta/2)-\sin(\delta/2)\big).
$$

The bracket exceeds $1/3$. A rotation by $\delta$ changes any other row's $\ell_1$ cost by at most $2\sqrt3\|m\|_2\sin(\delta/2)$. Their Euclidean norms sum to at most $3+4=7$, and $50/3>2\cdot7>\sqrt3\cdot7$. Hence every minimizer aligns the largest row. The remaining projected rows are $(2,0),(1,2)$, with candidate costs $5$ and $11/\sqrt5$. The fixed column contributes $52$. Columns proportional to $(1,0,0),(0,1,2),(0,-2,1)$ attain the smaller cost. Subtracting $\|C_1\|_F^2=2511/10000$ gives the exact minimum

$$
D_1=\frac{2689+220\sqrt5}{10000}.
$$

In the rank-three source's floor-threshold example, the first floor is also $7/16$. Its axes force second loss at least $2/5$ and the identity axes attain it. Compactness and $399/1000<2/5$ give the reported strict first-loss penalty.

## Unequal ranks and the eigenspace at the second floor

Write the oriented first product as $U\Lambda Z^\top$. For a selected signed coordinate frame $S$ with $g$ columns, $M=U^\top SS^\top U$ lies between zero and $I_q$. The nuclear norms of the two coordinate row blocks equal $\|\sqrt M\Lambda\|_*$ and $\|\sqrt{I-M}\Lambda\|_*$ by their right Grams. Adding their trace lower bounds gives a bound on the first excess by $\operatorname{tr}(K\Lambda)$, where $K=\sqrt M+\sqrt{I-M}-I_q\succeq0$. The nonzero eigenvalues of $M$ agree with those of $S^\top P S$, and the $q-g$ additional zeros in $M$ contribute zero to $\operatorname{tr}K$. Thus $\operatorname{tr}K=X+Y-g$ and $\operatorname{tr}(K\Lambda)\ge d_1(X+Y-g)$ even when the factors do not commute.

The retained second columns are orthonormal in the width-$p$ case. Their dominant signed coordinates are distinct and their angular deviations satisfy $f(\alpha_i)\le h_i<\beta$. The two projection trace bounds use only the scalar compression of $P$ to the second image, including the choice $W=I-P$ when $\theta>\pi/4$. They give $X+Y-g\ge\sum_{\rm retained} f(\phi-\alpha_i)$. The decreasing, concave $G$ then concentrates the available normalized budget into full planes and at most one intermediate plane. The chord gives the corresponding conditional mixture bound. For a rank-one second product of any width, its entrywise cost factors as $d_2\|v\|_1\|z\|_1$ for unit left and right directions, and a private rotation realizes $\|z\|_1=1$. For equality with the manuscript's eigenspace hypothesis, the $p$ paired directions of amplitude $d_1$ and their orthogonal spare singular directions fit in a common singular-frame construction. [Isoclinic estimates and formula](../../axes/isoclinic.md#why-mixing-the-planes-cannot-help)

Reflection of an exact curve is legitimate. The one-plane normalized map $G$ is a decreasing involution because $x\mapsto\phi-x$ is one. For $0<u<\beta$ the full map sends $j\beta+u$ to $(p-j-1)\beta+G(u)$ and a second application returns $j\beta+u$. At the knots its values follow by continuity.

**A necessary condition at the endpoint.** Suppose $0<\theta<\pi/2$ and $D_2=N_2$. The nuclear equality support condition makes the second image a coordinate $p$-plane in the proposed output axes. Use its axes as $S$. In original coordinates write $U_0$ for the first left singular frame, $P_2=VV^\top$, and $P_E$ for the projector onto $E=\operatorname{im}(PV)$. Then $M=U_0^\top P_2U_0=(U_0^\top V)(U_0^\top V)^\top$. Since $V^\top P V=\cos^2\theta\,I_p$, $M$ equals $\cos^2\theta$ times the projector onto $U_0^\top E$, and $K$ equals $\beta$ times the same projector. The sharper trace bound before applying $\Lambda\succeq d_1I$ reads

$$
D_1\ \ge\ N_1+\beta\,\operatorname{tr}(P_E H_1^{1/2}),\qquad H_1=C_1C_1^\top .
$$

The trace exceeds $p d_1$ whenever $E$ has any component in a larger positive singular eigenspace. Since $\beta>0$, sharpness of the claimed coarse value $N_1+p d_1\beta$ at the second floor forces $E$ to lie in the $d_1$ eigenspace. The manuscript's construction proves the converse, and then equality at every budget. At $\theta=0$ the coarse formula reduces to the separate floors. Their simultaneous attainment is equivalent to invariance of the second image under $H_1$, since $H_2=d_2^2 P_2$. At $\theta=\pi/2$ the images are orthogonal, so both floors are attainable. In the source's $\theta=0$ example the private planar minimum at the second floor has squared entrywise cost $18/5$, giving $6/\sqrt{10}-5/4>1/4$ as stated.

**One rational interior budget.** Let $C_1$ have columns $e_1/2,3e_2/4$ and let $C_2=(2/3)vz^\top$ with $v=(4/5,0,3/5)$ and $z=(3/5,4/5)$. Here $p=1$, the second width is two, and $E$ is the smallest first singular line. Choose $x$ with $(\cos x,\sin x)=(24/25,7/25)$. A common axis at $\theta-x$ from $e_1$ has cosine and sine $(117/125,44/125)$. The normalized excesses are $36/125$ and $6/25$, giving $D_1=1163/2000$ at $D_2=86/225$. A direct angular converse uses the budget to find a signed coordinate within angle $x$ of $v$. Its angular distances to $P$ and $I-P$ are each at least $\theta-x$, since $\theta\le\pi/4$. The one-coordinate trace bound therefore gives first excess at least $d_1 f(\theta-x)$, attained by the displayed axes. If the two singular amplitudes are exchanged, then at $D_2=N_2=2/9$ the projected line has weight $3/4$. The sharper bound gives $59/80$, attained by axes $v,e_2,(-3/5,0,4/5)$. The coarse value is $51/80$, an exact gap of $1/10$.

## Reproduction and reach

From the repository root run `python3.11 -B artifacts/tc-followup/reviews/rank-three/check.py` and `shasum -a 256 -c artifacts/tc-followup/reviews/rank-three/inputs.sha256`. From this directory run `shasum -a 256 -c SHA256SUMS`. The Python 3.11.15 replay uses rational arithmetic for the witnesses, chart and comparisons. The general quantifier-elimination construction was checked as a proof. [Replay](check.py) · [Expected output](check.txt) · [Directory manifest](SHA256SUMS)

These results characterize deterministic distortion for specified ternary, in-range models with product means and uncharged real axes. General clipping, optimally correlated biased products, vector or nested-lattice codebooks, charged transform descriptions, and the full OP4 settlement criterion remain open. The sharper endpoint asks what happens at positive budgets when $E$ contains first singular directions of several amplitudes. [Criterion revision](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
