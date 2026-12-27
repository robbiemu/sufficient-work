# Two groups of opposite amplitudes at arbitrary angles

Proposed partial result for [weighted support](../../plans/weighted-planes.md). This internal Codex AI calculation is separate from the [audit of the projection charge](review.md). Independent checking is pending.

Suppose the pairs of positive amplitudes on orthogonal reducing planes belong to
$$
                 (a_H,b_L),\quad(a_L,b_H),
 \qquad a_H\ge a_L>0,\qquad b_H\ge b_L>0.                  \tag{1}
$$
Allow arbitrary multiplicities, arbitrary interior ordinary angles and no extra active directions. One list can be constant. Then the conditionally randomized minimum in the [free-axis shared-weight model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) is the polygon from whole-plane assignments. On the declining boundary deterministic axes attain exactly the costs of assigning whole planes in ratio order, including every subset at a tie. The argument uses one product's entrywise norm and the other product's row lengths.

## A dual bound for one projection

Let $P$ be any orthogonal projector in the output coordinates of a real rectangular matrix $M$. Write $D(P)=\sum_j\sqrt{P_{jj}}-\operatorname{rank}P$, $e(M)=\|M\|_{1,e}-\|M\|_*$ and $\|M\|_{\max}=\max_{jk}|M_{jk}|$. Write $F(P,Q)$ for the sum of cosine plus sine minus one on the ordinary principal angles, with unmatched directions contributing zero. Put
$$
             C(P)=\max_{J} F(P,P_J)
$$
where $P_J$ is projection onto any subset of the coordinate axes, including the empty set. Then
$$
 \boxed{\quad
 \|PM\|_*+\|(I-P)M\|_*-\|M\|_{1,e}
       \le \|M\|_{\max} C(P) \le \|M\|_{\rm op}D(P).
 \quad}                                                        \tag{2}
$$

Take contractions $A,B$ attaining the nuclear norms of the two projected matrices. With $G=PA+(I-P)B$, their sum equals $\langle G,M\rangle$ in the Frobenius pairing. Orthogonality of the two images gives $\|G\|_{\rm op}\le\sqrt2$. Every row and column thus has at most one entry of magnitude strictly greater than one.

Let $S$ have the signs on these exceptional entries and zeros elsewhere, and let $J$ be their rows. Their positions form a matching. Thus $SS^\top=P_J$, and
$$
 \begin{aligned}
 \langle G,M\rangle-\|M\|_{1,e}
 &\le \|M\|_{\max} \sum_{|G_{jk}|>1}(|G_{jk}|-1),\\
 \sum_{|G_{jk}|>1}(|G_{jk}|-1)
 &=\langle G,S\rangle-|J|\\
 &\le\|PS\|_*+\|(I-P)S\|_*-|J|=F(P,P_J).
 \end{aligned}
$$
The last equality follows by compressing $P$ to the matched axes. An eigenvalue $x$ contributes $\sqrt x+\sqrt{1-x}-1$, zero at either endpoint. Compressing $P_J$ to the image of $P$ gives the same sum, since the nonzero spectra agree. Thus if $V$ is an orthonormal frame for that image,
$$
 F(P,P_J)+\operatorname{rank}P
    =\|P_J V\|_*+\|(I-P_J)V\|_*
    \le\sum_j\|V_{j,:}\|_2.
$$
This proves (2). In particular if $Y$ is any partial isometry then
$$
                 F(P,YY^\top)\le C(P)+e(Y).
$$
The entrywise cost on the right matters. This argument leaves the [general comparison using two row costs](../../axes/row-cost/notes.md) open.

## A price for separated spectra

Use full active singular frames
$$
 M=U\operatorname{diag}(a)R^\top,\qquad
 N=V\operatorname{diag}(b)T^\top,\qquad
 U^\top V=\operatorname{diag}(c_i)
$$
with $c_i\in(0,1)$, $s_i=\sqrt{1-c_i^2}$, $w_i=c_i+s_i-1$ and arbitrary rectangular orthonormal private frames $R,T$. Both lists may already include positive objective multipliers. Let $P=VV^\top$. In each of the two projections of $M$ the left directions stay orthogonal, with lengths $c_i,s_i$ respectively. Thus (2) gives
$$
           \sum_i a_i w_i \le e(M)+\|M\|_{\max} C(P).             \tag{3}
$$
Also $e(N)\ge(\min_i b_i)D(P)$. Indeed with $p_j=P_{jj}>0$ the $j$th row length is at least $\sum_i b_i V_{ji}^2/\sqrt{p_j}$ by Cauchy. Subtract $\sum_i b_i V_{ji}^2$ before lowering every coefficient to the minimum. Zero rows contribute zero.

Consequently [(P)](../../plans/weighted-planes.md) holds at every orientation whenever
$$
 \max_i a_i\le\min_i b_i\qquad\text{or}\qquad \max_i b_i\le\min_i a_i.   \tag{4}
$$
For the first order the target is $\sum_i a_i w_i$. For the reverse order exchange the products. There is no restriction on rank, private widths, angle multiplicities or spacing of distinct scales in this test.

For (1), return to unpriced $a,b$ and give task two price $\lambda$. At the lower switch $\lambda=a_L/b_H$ all $\lambda b_i\le a_i$ and in fact $\max_i\lambda b_i\le\min_i a_i$. At the upper switch $\lambda=a_H/b_L$ the other order applies. Hence
$$
          e(M)+\lambda e(N)\ge\sum_i\min(a_i,\lambda b_i)w_i    \tag{5}
$$
at both switches. Between switches use affinity at fixed axes and include zero by nonnegativity. Past the last switch the right side is constant. This also works if either group is absent or the switches coincide.

## Equality at a switch

Prove the claim in the order $\max a_i\le\min b_i$ of (4), with objective prices absorbed. Assume equality in (5) in these units. Put $m=\max a_i$. If $D(P)=0$, (3) forces $e(N)=0$ and $e(M)=\sum_i a_iw_i$. Otherwise equality forces $m=\min b_i$ and
$$
 e(N)=mD(P),\qquad
 D(P)=F(P,P_J)=\sum_{|G_{jk}|>1}(|G_{jk}|-1).                     \tag{6}
$$
Take the specific maximizing dual
$$
 G=\left(PU\operatorname{diag}(1/c_i)+(I-P)U\operatorname{diag}(1/s_i)\right)R^\top .
$$
Each summand is a partial isometry and gives its own projected nuclear norm. Use its exceptional rows $J$ in (6).

Equality in the row bound for $N$ forces at most one nonzero per row. Its normalized nonzero columns therefore form a disjointly supported singular frame $V'$ for the same image. Every column supported on two or more rows has scale $m$. Indeed those rows have $0<p_j<1$ and lowering the amplitudes in the row bound must have been exact. In the split of $V'$ on $J$ and its complement the columns stay orthogonal in each part. Equality $F(P,P_J)=D(P)$ says that on each part every column's Euclidean length equals its absolute sum. Thus every column has at most two coordinates, and each two-coordinate column has one on either side of the split.

For an exceptional position $(j,k)$, equality in (2) requires $|M_{jk}|=m$. The column has no other entry because its length is at most $m$. Hence the coordinate vector $e_j$ is a left singular vector of $M$ at $m$, and $R^\top e_k=\pm U^\top e_j$ with the sign of $M_{jk}$. This follows by equality in $\|M e_k\|\le m\|R^\top e_k\|\le m$. Write $d=U^\top e_j$. It is a unit vector and
$$
 |G_{jk}|=\sum_i d_i^2(c_i+s_i)
 \le\sqrt{p_j}+\sqrt{1-p_j},\qquad p_j=\sum_i d_i^2 c_i^2.
$$
In particular $0<p_j<1$, so each exceptional row meets a two-coordinate column of $V'$. The right sides minus one sum over $J$ to $D(P)$ because each such column appears exactly once. By (6) every displayed inequality is an equality. Strict concavity of the square root forces one common $c_i$ on the support of $d$.

It follows that $P e_j/\sqrt{p_j}=Vd$ is the corresponding normalized column of $V'$ up to sign. This is a singular vector of $N$ at $m$. So $d$ is supported entirely on indices with $a_i=b_i=m$ and $c_i=\sqrt{p_j}$. Distinct exceptional rows give orthogonal $d$'s. Within each tied angle and scale group there are therefore enough actual indices to assign one plane per exceptional row to task two. They account for exactly $e(N)=mD(P)$. Equality in (5) assigns the remaining cost to task one. Exchanging tasks proves the reverse order. This argument characterizes costs, allowing rotations within repeated joint eigenspaces.

## Shared-weight interpretation

Take $C_t=AB_t$ with $A$ of shape $m\times k$ and $B_t$ of width $n_t$, both products of operator norm at most one before pricing. Use a common orthogonal output transform, private orthogonal input transforms and a common invertible inner change, all free. Round in range adjacently to ternary values with correct scalar means and product means, reusing one decoded weight. Impose these conditions in every supplied mode. Let $E_t$ be expected squared Frobenius loss less $\|C_t\|_*-\|C_t\|_F^2$. Integer products have second moments at least their absolute means, so (5) transfers to the expected excesses.

In $(E_2,E_1)$ start at $(0,\sum_i a_iw_i)$ and add $(b_iw_i,-a_iw_i)$ in decreasing $a_i/b_i$ order. Connect successive points by segments and continue at zero first excess. These segments have the supporting prices in (5). A negative second excess budget is infeasible. For attainment align one task in each plane and isolate every positive singular direction in a private column. The [partial identity construction](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) lifts these common axes through $A$, first extending inside its image and scaling a common kernel basis to keep both inputs in range. This gives one deterministic shared weight and achieves the entrywise costs by adjacent input rounding. A mixture of adjacent assignments uses one supplied mode bit in addition to $2k(m+n_1+n_2)$ scalar bits. The budget is unconditional.

For deterministic axes, contact on a declining segment forces equality at its positive switch price. By (6) and its consequences the possible second excesses there come exactly from whole-plane assignments with any subset of that tied group. The same holds for infima. A sequence tending to contact has a convergent subsequence of outer rotations, and its entrywise excesses must tend to the target pair by the positive supporting price. Apply the equality proof to the limiting orientations. This does not compute the deterministic minimum between contacts.

## Example and scope

Take four planes with
$$
 (c_i,s_i)=(3,4)/5,\ (12,5)/13,\ (7,24)/25,\ (20,21)/29,
 \qquad a=(1,1,3/4,3/4),\quad b=(4/5,4/5,1,1).
$$
Write $U_0=46/65$ for the first two charges and $V_0=474/725$ for the last two, each summed. The floors are $3/8,8/25$. The randomized excess vertices after merging ties are
$$
 (0,U_0+3V_0/4),\qquad(4U_0/5,3V_0/4),\qquad(4U_0/5+V_0,0).
$$
The midpoint of the first segment has second excess $2U_0/5$. Neither singleton subset spends exactly this much. A fair mixture attains it on the segment, strictly below the deterministic infimum.

The factor in (2) is sharp. Take columns $e_1,e_2/4$ in three dimensions and project onto $(4e_1+3e_3)/5$. Only the first column contributes a gap, exactly $2/5=D(P)$. Replacing the factor by the least positive singular value would lose three quarters of that amount.

[The earlier weighted formula](../../../tc-overnight/shared/theory/weighted-planes.md) gives stronger deterministic answers for a common fold in opposite order and certain two-plane lists. [Its dual variant](../../../tc-overnight/shared/theory/weighted-dual.md) treats a final deterministic interval. [The equality note](../../../tc-overnight/shared/theory/weighted-equality.md) tests the opposite ordering at a common fold. The [two-plane argument](../../axes/superlevels/README.md) covers arbitrary scales in rank two. The [leading-line route](../../axes/polar-support/README.md) uses a comparison of two full-image row costs, while [separated switch prices](../../axes/ratio-support/README.md) and [separated planes](../../axes/polar-support/separated-planes/README.md) impose different numerical restrictions. The four-plane example has unequal folds, both top scales repeated, close switch prices and mixed angles.

Can (2) be localized to a spectral threshold of $M$ to treat a flat partner against three arbitrary levels? At an interior switch of that family (4) can fail in both directions. The [integrated $K$ question](../complement/review.md#a-smaller-charge-from-nuclear-norm-duality), general (P) and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

For local reproduction see the [replay instructions](review.md#replay).
