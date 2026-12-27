# If the products need be right only on average

The [conditional theorem](../../tc-overnight/shared/theory/nuclear-axes.md) requires the correct product mean **given the chosen axes**. Removing that requirement changes the invariant. [An internal challenge](../reviews/slope-check/review.md#examples-and-scope) supplied the small counterexample that motivates this question. Here are a general obstruction, a dimension-free positive regime and an exact criterion under an explicit width condition.

## Contract

Let $C_i=AB_i$ be $m\times n_i$ with $\|C_i\|_{\rm op}\le1$, for $i=1,2$. Put $n=n_1+n_2$ and $k=$ the inner width. First choose a mode. Each mode specifies $L,R_i$ orthogonal and $G$ invertible. All entries of $X=LAG$ and $Y_i=G^{-1}B_iR_i^\top$ are in $[-1,1]$. Given the mode round each entry to adjacent levels of $\{-1,0,1\}$ with its correct mean. Allow arbitrary joint dependence. Use the **same** draw $U$ of the weight for both rounded inputs $V_i$. Restore $W_i=L^\top UV_i R_i$. Require

$$
  \mathbb E W_i=C_i,\qquad D_i=\mathbb E\|W_i-C_i\|_F^2.
$$

The conditional products may be biased. This is an ex ante promise on a known pair of inputs. The sender chooses the mode before drawing the coefficients. Charge $2k(m+n)$ bits for all scalars and $\lceil\log_2 M\rceil$ for one of $M$ preinstalled modes. The tables, design of their real entries, random sampling at the sender and real transform application have separate costs, with no uniform table for unseen inputs. There is no clipping. Changing what is shared or who knows the inputs can change the answer.

## The invariant at both floors

Write $S_i=(C_iC_i^\top)^{1/2}$, $C_i=S_i Q_i$ using the canonical partial isometry, and $N_i=\operatorname{tr}S_i-\|C_i\|_F^2$. Every policy has $D_i\ge N_i$. Simultaneous equality requires

$$
  (S_1,S_2)\ \in\
  \operatorname{conv}\{(P_1,P_2): P_i=P_i^\top=P_i^2,\ P_1P_2=P_2P_1\}.
  \tag{29}
$$

In particular one must represent the two positive contractions as **averages of paired commuting projections with the same mixing weights**. The contractions themselves can fail to commute. Condition (29) is sufficient for full row rank $A$, full column rank $[B_1\ B_2]$ and $k\ge8m+n$. These are simple sufficient capacity conditions, with no assertion of minimality. The zero product is included.

**Lower bound.** In each outcome $Z_i=UV_i$ is integer. In sequence,

$$
  \|W_i\|_F^2=\|Z_i\|_F^2\ \ge\ \|Z_i\|_{1,e}\
  \ge\ \|W_i\|_*\ \ge\ \langle Q_i,W_i\rangle .
$$

The middle norm sums absolute entries. Use the nuclear triangle inequality on single entries, then the operator norm of the partial isometry. Taking expectations and subtracting $\|C_i\|_F^2$ proves the bound. At equality all inequalities are equalities almost surely. Every nonzero integer then has magnitude one, and the matching entries of $LQ_iR_i^\top$ must equal those signs. A contraction has each row and column norm at most one, so $Z_i$ is a signed partial permutation. Its nonzero rows equal the corresponding rows of $LQ_iR_i^\top$. Thus $W_i=P_iQ_i$ with $P_i=L^\top Z_iZ_i^\top L$ an orthogonal projection supported on $\operatorname{im}S_i$. The two projections commute, and $\mathbb E P_i=C_iQ_i^\top=S_i$. The set of projection pairs is compact in finite dimension, so taking expectations gives membership in its convex hull.

**From projections to integer outputs.** Use a convex combination in (29). At most $m(m+1)+1$ terms suffice by Carathéodory's theorem in two copies of the symmetric matrices. For each positive-weight term, $P_i$ kills $\ker S_i$ by nonnegativity of each quadratic form on that kernel. Hence $P_iQ_i$ has orthonormal nonzero rows after a common diagonalization of $P_1,P_2$. Choose the two private axes to send those rows to coordinate vectors. The desired integer matrices in this mode are
$Z_i=L P_iQ_i R_i^\top$. Their restored means are exactly $C_i$ and their squared norms are $\operatorname{tr}P_i$. The following lift implements each such mode with $H=1$.

## A lift with correct scalar means and prescribed integer products

Suppose $A$ is onto, $B=[B_1\ B_2]$ is injective and $k\ge 4m(1+H)+n$ for an integer $H\ge1$. In any chosen axes prescribe **any** integer pair $[Z_1\ Z_2]$ with entries of magnitude at most $H$. One can make this the deterministic rounded product conditional on the mode, while keeping $XY_i=T_i=LC_iR_i^\top$ and every conditional scalar mean correct. Only use this when the restored means across modes are correct.

For each output row $a$ allocate $4(1+H)$ private inner coordinates. On those columns of $X$ use $e_a/2$. On the remaining columns use zero. Index columns of $T=[T_1\ T_2]$ and $Y=[Y_1\ Y_2]$ together.

* Four coordinates transmit the real center with **zero** actual product. On each use $Y_{j,:}=T_{a,:}/2$, so these four outer products sum to $e_aT_{a,:}$. Round the sole weight by a fair bit. When it is one, output a zero input row. When it is zero, round the input adjacently with mean $T_{a,:}$. Each marginal is correct since $|T_{ab}|\le1$.
* Each remaining group of four adds one signed integer layer with **zero** real center product. Split it into a positive pair and a negative pair. The corresponding input rows are constant $+1/2,+1/2,-1/2,-1/2$. In each pair round the two weights to a uniformly chosen one-hot vector. In each column use the same one-hot position in the input to contribute the pair's sign, or the other position to contribute zero. These choices are prescribed by $Z$, independent of the weight bits. Each input entry has the correct fair marginal even when the choices vary across columns. For column $b$ activate just the sign of $Z_{ab}$ in the first $|Z_{ab}|$ layers. All real center products in the group cancel. The integer products sum exactly to the desired row.
* In $n$ unused rows of $Y$ put $I_n$ and use zero elsewhere. These rows cost bits and make $Y$ injective. There is no rounding error on their zero weights.

This gives an onto $X$, injective $Y$ and $XY=LAB'$ where $B'=B\,\operatorname{diag}(R_1^\top,R_2^\top)$. The map $Yv\mapsto B'v$ is an isomorphism of the two column spaces intertwining $X$ and $LA$. It matches their intersections with the two kernels. Extend it first to an isomorphism between those kernels, consistent on the intersections. On the sums this gives an isomorphism still intertwining $X$ and $LA$. Complete it by choosing matching lifts of a basis of a complement to $\operatorname{im}T$ in the common codomain. This constructs an invertible $G$ with $LAG=X$ and $GY=B'$. Thus the specified centers really come from the original factors. This width-expensive construction uses only scalar adjacent rounding and dependence.

## Two exact consequences

**Small products, any factors.** For $\max_i\|C_i\|_{\rm op}\le1/4$ both minima are achievable with two modes, even without either rank or width assumption. Choose the active task $i$ uniformly. In that mode bring $C_i$ to singular axes. Extend $L$ to send the rest of $\operatorname{im}A$ to the next coordinate lines. As in the [partial identity construction](../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions), lift the first $r=\operatorname{rank}A$ axes with scale $1/2$, then append a sufficiently enlarged kernel basis. Thus $X$ is half the rectangular partial identity and the first $r$ rows of $Y_j$ are twice the first $r$ rows of $T_j$ for either task. Every other row can be brought into range and rounded normally. Use one fair bit to round all nonzero weights together. At bit one, round the first $r$ rows of the active input from $4T_i$ and those of the other to zero. At bit zero interchange these assignments, using $4T_j$ for the inactive input. All conditional scalar means and neighboring levels are correct. The active product has conditional mean $2T_i$ and expected squared norm $2\|C_i\|_*$. The other product vanishes. Averaging establishes the claim.

For $A=I_2/2$, $B_1=(1,0)^\top/2$ and $B_2=(3,4)^\top/10$, both distortions are $3/16$ with a one-bit mode. Requiring correct product means in each mode would force at least $23/80$ on the first at this second budget. Both conclusions concern $16$ scalar bits and free real tables.

**Two lines.** For nonzero rank-one products write $S_i=d_i u_i u_i^\top$. If the two lines are neither equal nor orthogonal, (29) is equivalent to $d_1+d_2\le1$. The support argument forces each projection to be zero or its prescribed line. Both lines cannot be used in the same outcome, so their probabilities sum to at most one. Conversely use the first alone with probability $d_1$, the second alone with probability $d_2$ and neither otherwise. The lift makes this exact at the stated width. Just above $d_1=d_2=1/2$, take $d_1=1/2+\epsilon$ on the same two lines. The two floors are now impossible at **every** width. Equal or perpendicular lines retain the original common-axis construction for all admissible lengths.

See [the bounded integer optimization](averaged-prices.md) for every intermediate second budget under the wide hypothesis. These statements concern this averaged, uncharged-axis version of [OP4](https://arxiv.org/html/2609.05641v1#S10). They leave the costs of designing a common table, transmitting unknown axes, implementing the transformations and deploying to new private inputs open.
