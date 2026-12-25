# When shared vector words attain the loss bound

Three questions have different answers even with public real codebooks and finite indices.

* **Can a bounded-loss sequence be replaced by bounded books?** A test using local singular values and shared slots gives an explicit cap and attainment at positive budgets. The local rank threshold is sharp for the two separate error allowances.
* **Can zero error be approached but never attained?** With a square width-two decoder, arbitrary joint encoding and disjoint nonzero task output sets with no parallel distinct labels, this is impossible for any fixed field sizes costing four bits or fewer. A **five-bit split** admits such a gap. An eleven-draw example uses strictly positive sources and approaching books. Its first optimum is attained at every positive second budget. At zero budget the infimum is zero. With a cap $A$ the exact limiting frontier appears on the $A^{-4}$ scale.
* **How do we tell a perfect fit from a limiting one on a given support?** For full local spans, exact fitting at any width reduces to linear algebra. At width two a finite tree criterion characterizes the entire closure, including vanishing minors. It gives approaching words when the fit exists only in the limit.

## Contract

Use the [free-book product decoder](source-rank.md). The two private fields have disjoint slots, including the task identity in a slot $j$. The shared field selects a matrix $U_i$ of size $m\times k$. The prediction in slot $j$ is $U_i v_j$, with $v_j\in\mathbb R^k$. Charge $\lceil\log_2 p\rceil+\lceil\log_2 h\rceil+\lceil\log_2 q\rceil$ bits for the three field sizes $p,h,q$. No sample-dependent transform, additional selector, clipping or further receiver action is available.

At a fixed encoding, let $w_{ij}$ be the probability of cell $(i,j)$ for its task, $Q_{ij}$ the conditional mean target there, and $N_i$ the positive slots in row $i$. On that support write $X_{ij}$ for predictions. With $t(j)$ the task, squared errors satisfy
$$
 D_t=R_t+\sum_i\sum_{j\in N_i,\ t(j)=t}w_{ij}\|X_{ij}-Q_{ij}\|^2,
$$
where $R_t$ is the expected conditional squared error about those means. A **fit** of $X$ means one set of real words realizing all its observed columns. A **limiting fit** means entrywise convergence there. The rate boundary below allows the encoder to change. The algebraic fit tests take a specified support and table.

## A positive-budget test from shared columns

Suppose $m\ge k$. Take a finite first-loss ceiling $H$ at second budget $B$ achieved by a feasible code, using the fixed encoding when one is prescribed. Use the excess allowances
$$
 d_1=H-R_1,\qquad d_2=B-R_2 .
$$
A negative allowance excludes this encoding. For a nonempty set $S\subseteq N_i$ with $|S|\le k$, let $Q=Q_{i,S}$, $G=Q^\top Q$. Call the set **safe in this row** if $G$ is positive definite and
$$
 \eta=\inf_{0<\theta<1}
 \lambda_{\max}\left(\frac{P_1}{\theta}+\frac{P_2}{1-\theta}\right)<1,\qquad
 P_t=G^{-1/2}\operatorname{diag}_{j\in S}
 \left(\mathbf1_{t(j)=t}\frac{d_t}{w_{ij}}\right)G^{-1/2}. \tag{1}
$$
A zero term can be dropped with the full denominator given to the other term. For a strictly passing test it suffices to exhibit one $\theta$ with the matrix below $I$. Equivalently, test positive definiteness of $G$ minus the diagonal with entries $d_{t(j)}/(w_{ij}\theta_{t(j)})$, where $\theta_1=\theta$, $\theta_2=1-\theta$. This version uses no square roots.

**Sharp local guarantee.** Every allowed perturbation on these columns has
$$
 \sigma_{\min}(X_{i,S})\ge (1-\sqrt\eta)\,\sigma_{\min}(Q)
$$
when the test passes. If it fails, some perturbation within the two allowances makes the columns dependent, considering these columns alone. Additional decoder constraints could exclude that perturbation.

For a coefficient vector $x$, the possible perturbations applied to $x$ from task $t$ form a Euclidean ball of radius
$$
 b_t=\sqrt{d_t\sum_{j\in S,\ t(j)=t}x_j^2/w_{ij}} .
$$
Cauchy–Schwarz gives the bound. Errors in a common direction with coefficients proportional to $x_j/w_{ij}$ realize every length up to the bound. The two balls add. For $G\succ0$ the largest squared relative cancellation is therefore
$$
 \max_{\|u\|=1}\left(\sqrt{u^\top P_1u}+\sqrt{u^\top P_2u}\right)^2,\qquad
 u=G^{1/2}x/\|Qx\|.
$$
It equals (1). Indeed, for fixed $u$ the expression is the infimum over $\theta$ of the corresponding Rayleigh quotient in (1). This gives one inequality. When both matrices are nonzero, the largest eigenvalue diverges at both ends. At an interior minimizer the derivative quadratic form on the top eigenspace has minimum at most zero and maximum at least zero on its unit sphere. To see this, the right derivative of a maximum of smooth Rayleigh quotients is the largest active derivative, and the left derivative the smallest. Testing active vectors gives one bound in each direction. Taking convergent subsequences of maximizing vectors for nearby parameters gives the reverse bounds. Thus some top unit vector has zero derivative by diagonalizing the restricted form. Its quotient is convex in $\theta$, so this same parameter minimizes it. This proves equality, including ties. A zero matrix gives the formula directly. If $G$ is singular, zero perturbation already suffices.

### From the local test to an attaining code

Partition the occupied rows into groups with these properties.

1. In each group connect the rows by a tree. Across each tree edge choose $k$ common slots safe at both endpoints. A single row is allowed.
2. Order the groups. For each group, take **all** slots it shares with the union of earlier groups. If nonempty, this set must have size at most $k$ and be contained and safe in one row of the new group and one earlier row. Connect these two rows by an edge carrying this set.

This gives a forest. In particular, a chain of overlapping bases need not be a complete bipartite support. Groups meeting at a single nonvanishing slot can also be joined. One implementation first merges rows connected by passing $k$-sets, then tries removing groups whose whole interface with the rest passes step 2. Reverse a successful removal order. Failure of this sufficient test leaves the budget question open.

**Bounded replacement.** If the two steps pass, every fit with $D_1\le H,D_2\le B$ has equivalent books on the support with an explicit uniform bound. Consequently the best first loss at this budget is attained for this fixed encoding.

Take $L\ge1$ bounding each $\|X_{i,N_i}\|_F$, for instance the maximum of 1 and
$$
 \|Q_{i,N_i}\|_F+\sqrt{(d_1+d_2)/\min_{j\in N_i}w_{ij}}
$$
over occupied rows. Let $\rho$ be the minimum of 1 and all the positive singular-value bounds above at both ends of forest edges. Root each tree at any row and let $s$ be the maximum depth. Every matrix and vector in the replacement has operator or Euclidean norm at most
$$
 L(L/\rho)^s. \tag{2}
$$

To prove this, use an orthonormal $m\times k$ frame $F_i$ containing the observed columns in its span, possible by the fit. Write $Z_i=F_i^\top X_{i,N_i}$. On an edge from parent $a$ to child $b$ with slots $S$, choose an invertible $T$ taking $Z_{b,S}$ to $Z_{a,S}$. On their spans this map and its inverse have norm at most $L/\rho$. Extend by any isometry between orthogonal complements. Set $G_i=I$ at roots and $G_b=G_a T$ along edges.

Within a group, all $G_i Z_{ij}$ for a slot $j$ agree. Indeed a group with an internal edge has full local rank throughout. For the original fit $X_{ij}=U_i v_j$, the matrices $F_i^\top U_i$ are then invertible. Each internal transport is forced on a basis, hence $G_i F_i^\top U_i$ is constant within the group. A singleton needs no such argument. Across groups the joining edge aligns every shared slot with the preceding union by induction. Thus $v'_j=G_i Z_{ij}$ is well defined and $U'_i=F_iG_i^{-1}$ gives the same predictions. Multiplying the norm bounds proves (2). Unused words may be zero. Compactness now gives the optimum.

For optimization over a compact, book-independent family of encoding kernels on a finite source, use a single feasible incumbent in that family. The same existence conclusion holds if every limiting encoding with nonnegative allowances passes the test. Pass to a convergent subsequence of kernels and keep slots of positive limiting mass. Predictions there are bounded by the loss bounds. Conditional means converge and the residuals are continuous, since a vanishing cell contributes at most its mass times the largest squared target norm to the explained energy. With any sufficiently small increase in both allowances the strict tests on the limiting support still pass. On that support the tail predictions obey the enlarged allowances measured against the limiting weights and means. Apply the replacement there and extract a bounded subsequence. The discarded cells have zero limiting mass and their squared errors were nonnegative. This preserves the budget and gives an optimum. There is no claim of one cap uniform in all kernels.

### A nonzero optimum on an incomplete support

Take three equally likely rows. The first task uses slots $a,c$ equally in rows 1 and 2, and only $c$ in row 3. The second uses $b$ in rows 1 and 2 and $d$ in row 3. The targets are constant within cells. Every $a$ is $e_1$, every $b,d$ is $e_2$, and the three $c$ targets are
$$
 (1,1)^\top,\quad (2,1)^\top,\quad (3/2,1)^\top .
$$
These are actual products with matrix sources $[e_1\ \ e_2+x e_1]$ for $x=0,1,1/2$, first inputs $e_1$ or $(1,1)^\top$, and second input the inverse matrix applied to $e_2$. Use the indicated fixed encoding.

Take $B=1/12$. Identity row words and one common midpoint prediction for $c$ give $H=1/12$. For the overlap $a,b$ in rows 1 and 2, (1) is $\max\{1/(2\theta),1/(4(1-\theta))\}$ minimized at $2/3$, giving $3/4$. Attach row 3 through $c$ in rows 2 and 3, with values $1/10,1/13$. Thus a minimum exists. Perfect first output would force the map from row 1 to row 2 to be $T=[e_1\ \ e_1+e_2]$. Their contribution to second error would be at least
$$
 \min_y(\|y-e_2\|^2+\|Ty-e_2\|^2)/3=2/15
$$
by completing the square. So the optimum first error is strictly positive. At the local threshold, raising the first allowance to $1/8$ makes $\eta=1$ for $a,b$. Replacing the identity there by the rank-one projector perpendicular to $(\sqrt3,1)^\top$ consumes exactly $1/8,1/12$ in those cells.

## A sharp five-bit boundary for joint encoding

Now let $m=k=2$. The source is finite, the tasks have disjoint sets of nonzero output labels, and **any two distinct output vectors are linearly independent** across the entire law. Repetitions of a label within a task are allowed. A joint encoder sees the draw and may choose any triple of indices, with or without randomization.

**Rate theorem for prescribed field sizes.** At total rate at most four bits, simultaneous zero in the closure of the two losses implies simultaneous zero is attainable. At five bits it can fail, even with all three fields using their full binary capacities. The general position assumption matters. The [four-draw three-bit obstruction](positive-vectors.md) has distinct parallel labels.

For the implication, choose one index triple per draw from a sequence approaching zero, with both predictions approaching their targets. This is possible by taking a triple minimizing the sum of squared errors among those used on the draw. Pass to a subsequence with a fixed assignment. In each row and task, repeated copies of a label can use a single representative slot because the encoder is joint. Different labels in a row necessarily use different slots in the same task. Thus every row contains a basis and every two distinct observed slots there are independent at the limit.

Rows sharing two slots have convergent invertible relative maps. Indeed the map from one row to another is the second row's predicted pair matrix times the inverse of the first. This gives a common limiting fit in each component linked by such pairs, by the basis transport in (2).

* For at most two occupied rows, different components meet in at most one slot. Align its two nonzero representatives by an invertible change of basis in one component.
* If either private field has one word, different components can meet only in that word. Make its representative equal in all components.
* In the remaining cases at four bits, each private field has exactly two words. Every two rows using at least three slots share at least two. Fit them together. Each remaining row uses one slot per task. Reassign it to any independent first and second pair from the fitted rows and map this pair to its two targets. With no fitted rows start from two basis vectors.

The last step works with any number of matrix words. It uses freedom to reassign within a row, so the four-bit implication does not assert the same for separate encoders.

### Eleven draws at five bits

Use $(p,h,q)=(4,2,4)$. Let $e=e_1$, and set
$$
 M_1=\begin{pmatrix}3&7\\2&6\end{pmatrix},\quad
 M_2=\begin{pmatrix}7&5\\11&9\end{pmatrix},\quad
 M_3=\begin{pmatrix}5&5\\11&14\end{pmatrix},\quad
 M_4=\begin{pmatrix}5&4\\17&19\end{pmatrix}.
$$
Write vectors as columns, with
$$
 c_1=(13,37),\quad c_2=(11,7),\quad c_3=(59,17),\qquad
 f_1=(17,23),\quad f_2=(43,31),\quad b=(f_1+2f_2)/200.
$$
Put $f_l=(\gamma_l,\beta_l)$ and $(a_1,a_2,a_3)=(1,2,1)$. Each draw in the following table has probability $1/11$. The source matrix is $M_i E^{-1}$ and the two inputs are $Ey_1,Ey_2$, where $E$ has diagonal 1 and off-diagonal $1/10$. All source entries are strictly positive and every source matrix is nonsingular.

| Draw | $y_1$ | $y_2$ | First target | Second target |
| --- | --- | --- | --- | --- |
| Main $1\le i,j\le3$ | $\gamma_{a_i} e$ | $c_j$ | $F_i=M_i\gamma_{a_i}e$ | $C_{ij}=M_i c_j$ |
| Exceptional $i=4,\ 1\le l\le2$ | $f_l$ | $b$ | $G_l=M_4f_l$ | $Z=M_4 b$ |

There are five distinct first labels and ten distinct second labels. The [exact check](check_vector_closure.py) verifies all $\binom{15}2$ independence tests.

**Loss law.** For both joint and separate encoders the first infimum is zero at every $B\ge0$. It is attained exactly for $B>0$. Under an absolute entry cap $A$ the best first loss at $B=0$ and the best sum of losses are both $\Theta(A^{-4})$ as $A\to\infty$.

For the construction let $D_\epsilon=\operatorname{diag}(1,\epsilon)$, $0<\epsilon\le1$. Use rows $M_i$ for $i\le3$ and $M_4D_\epsilon^{-1}$ for the last row. The two first words are $D_\epsilon f_l$. The four second words are $c_j$ and $D_\epsilon b$. Send the first index $a_i$ on main draws and $l$ on exceptional ones, using the evident other indices. This is a deterministic separate code because the repeated first input on main groups 1 and 3 has the same index. All entries of these books are strictly positive. The second task and both exceptional draws are exact, while
$$
 D_1=\frac{3\epsilon^2}{11}\sum_{i=1}^3\beta_{a_i}^2\|M_i e_2\|^2
 =\frac{791220}{11}\epsilon^2 .
$$
Multiply the row words by $\sqrt\epsilon$ and divide the private words by it. Every entry is at most $59/\sqrt\epsilon$, giving the cap upper bound. For a positive second budget instead replace each main row by
$$
 M_i\left(I-\epsilon\,\frac{\beta_{a_i}}{\gamma_{a_i}}e_2 e^\top\right).
$$
This gives perfect first outputs with second loss tending to zero.

**Changing the split.** The five-bit example concerns the prescribed field sizes. Reallocating the same five bits to $(8,1,4)$ permits a perfect joint code on this law. Keep one first word $\gamma_1 e$ and the three $c_j$ as second words. Use $M_1,M_3$ on their respective main groups. Devote a separate row to each of the five remaining draws, mapping $\gamma_1 e,c_1$ to its two labels. This uses seven of the eight rows. A joint encoder can select the row using the entire draw.

### Why joint reassignment cannot remove the singularity

Suppose along $A\to\infty$ a capped sequence has $D_1+D_2=o(A^{-4})$. Any perfect finite code would give such a sequence. As before, select one triple per draw and pass to a fixed assignment. Coalesce repeated uses of each label within its row and task. The prediction error of every resulting vector is at most $\delta=\sqrt{11(D_1+D_2)}=o(A^{-2})$. Every used row matrix is eventually invertible. A row using both first slots is called mixed. All other occupied rows are called pure.

We use a short finite comparison. The three signed minors
$$
 \big(\det(y,z),\det(z,x),\det(x,y)\big)
$$
give the coefficients of the unique relation of an ordered triple of distinct labels $x,y,z$, up to common scale. An invertible map between two ordered triples must preserve these ratios. For the fifteen labels, the 455 unordered triples yield 450 distinct relations modulo scale and permutation. All relations have distinct coefficients and none has a nonidentity permutation preserving it up to scale. The only coincidences are as follows, with the indicated correspondence forced.

* The three triples $(C_{i1},C_{i2},C_{i3})$ match in slot order $1,2,3$.
* For each $j<k$, the triples $(F_1,C_{1j},C_{1k})$ and $(F_3,C_{3j},C_{3k})$ match in the displayed order.

The script checks every ordered correspondence with integer determinants. In particular no accidental freedom to permute a matching triple is assumed.

Two decoder rows sharing any pair of slots have an invertible limiting transition, with error $O(\delta)$ by the inverse formula for that pair. Each shared triple must therefore give a match in the comparison. Identical physical triples cannot occur in different rows. Each second label except $Z$ occurs in just one draw. If the triple uses only $Z$ and two first slots, the two exceptional draws would be separated, and each of their first labels occurs only once. Consequently two mixed rows share no second slot. A mixed and a pure row sharing two or more second slots require the second kind of match on their common first slot and any two common second slots.

**Counting rows.** A row with four distinct second labels is mixed since a single first label occurs at most three times. The two exceptional draws must be together. Indeed if separated, there are eleven occupied second cells. With a four-cell row, every other row is pure, since another mixed row would meet it in a second slot. One pure row then contains an exceptional draw alone. The other two pure rows must have three cells each and hence contain two whole main groups. The four-cell row would have to match both by the second kind of triple. It has space for only one whole counterpart group. Without a four-cell row the counts must be $3,3,3,2$. Both rows containing exceptional draws are mixed and their second sets intersect, again impossible.

Together the exceptional draws fill both first slots of a row, excluding all other draws there. The nine remaining draws occupy three rows. A four-cell row would leave two pure rows with three and two cells. The three-cell row forces its whole counterpart from groups 1 and 3 into the four-cell row. The two-cell row would then be from group 2, for which there is no match with the four-cell row. Thus all three counts are three. At most one is mixed since second sets of size three intersect. The other two rows take two whole groups, leaving the third whole group too. This forces the original four groups up to row permutations. As a check, of the 4,567 partitions respecting the row capacities, only this one survives testing the minimum overlaps in every pair of rows.

**Two common slots or three.** The rows for groups 1 and 2 each use three second slots out of four. Their first slots must differ, since a common first and two common seconds would require the second kind of match. Name the first words $v_1,v_2$ accordingly. Write $U_i$ for the decoder rows after relabeling.

If all three second slots coincide, the comparison gives $U_1U_2^{-1}=M_1 M_2^{-1}+O(\delta)$. Hence
$$
 U_1(v_2-(\gamma_2/\gamma_1)v_1)=O(\delta).
$$
Two independent predicted columns of row 1 have bounded inverse pair matrix. Their two private vectors are $O(A)$, giving $\|U_1^{-1}\|=O(A)$. Thus the same difference applied through $U_4$ is $O(A^2\delta)=o(1)$, contradicting the independent exceptional first labels. This is the step where the cap controls a product in an unobserved cell.

It remains that exactly two second slots coincide. Put $V=[v_1\ v_2]$, invertible by the exceptional outputs, and $T_i=M_i^{-1}U_iV$ for $i=1,2$. For some two ordered pairs of distinct indices we have
$$
 T_1T_2^{-1}\longrightarrow P=[c_j\ c_k][c_l\ c_m]^{-1}.
$$
Using $T_1e_1\to\gamma_1 e$ and $T_2e_2\to\gamma_2 e$ gives
$$
 T_1\longrightarrow [\gamma_1 e\ \gamma_2 P e],\qquad
 T_2\longrightarrow [\gamma_1 P^{-1}e\ \gamma_2 e].
$$
Let $w$ be the second word used by the exceptional draws. From $U_4V$ and $U_4w$ we get $V^{-1}w$ tending to $(1,2)^\top/200$ in some order. The two main rows together use all four second slots. Thus one of $T_i V^{-1}w$ must tend to some $c_j$. But the second coordinate of $P e$ and of $P^{-1}e$ has absolute value at most $37^2/226$. Its numerator is a difference of products of positive second coordinates and the smallest absolute pair determinant is 226. The limiting second coordinates in question are bounded by $43\cdot37^2/(100\cdot226)<7$, below every $c_j$ second coordinate. This final contradiction proves the lower bound for the sum of losses, hence also for first loss at zero second budget.

### The exact transition at small budgets

The same forced assignment gives the limiting coefficient for arbitrary real books under the cap, for joint and separate encoding alike. Use $r=\gamma_2/\gamma_1=43/17$ and
$$
 S_l=\sum_{i:a_i=l}M_i^\top M_i,\qquad
 h_l=e_2^\top S_l^{-1}e_2,\qquad
 (h_1,h_2)=(3/70,85/32).
$$
Let $\sigma=r^2h_1+h_2$, $\nu=h_1+h_2$. In the coordinates of the three second words put
$$
 q_0=(1,-1561/1707)^\top,\quad
 \kappa=\sum_j(q_0^\top c_j)^2=3771-1561^2/1707.
$$
Thus $q_0$ minimizes this sum under $q_0^\top e=1$. Define
$$
 R=\tfrac{37}{2}\|G_2-rG_1\|_\infty=162393/17,\qquad
 a_*=\sqrt{11\sigma/3},\qquad b_*=\gamma_2\sqrt{11\nu/\kappa}.
$$
The opposite order of $G_1,G_2$ gives a larger norm. For the best first loss $F_A(B)$ and every $\tau\ge0$,
$$
 \boxed{\displaystyle \lim_{A\to\infty}A^4 F_A(\tau/A^4)
 =\frac{(R-b_*\sqrt\tau)_+^2}{a_*^2}.} \tag{3}
$$
The minimum sum of losses times $A^4$ tends to $R^2/(a_*^2+b_*^2)$. Both constants come from the sharp inequality
$$
 a_*\sqrt{d_1}+b_*\sqrt{d_2}\ \ge\ R \tag{4}
$$
for any finite limit $(d_1,d_2)$ of $A^4(D_1,D_2)$.

**Lower bound.** First consider deterministic joint assignments with bounded scaled losses. Coalescing repeated label uses in a row by their least-error slot cannot raise either loss. Pass to fixed assignments and limits on subsequences. The row count and the exclusion of exactly two common second slots use only convergence of the observed predictions. Thus groups 1 and 2 use the same three second slots. The same reasoning applies to groups 3 and 2 because $\gamma_{a_3}=\gamma_{a_1}$. The triple comparison fixes their order. In particular groups 1 and 3 both use the first word $v_1$ because each uses a different word from group 2. Write $w_j$ for the common second word for $c_j$, and introduce the invertible matrix
$$
 D=[w_1\ w_2][c_1\ c_2]^{-1}.
$$
The $O(A^{-2})$ prediction errors give bounded coefficients in these expansions. Pass to a subsequence and write their limits as $K_i,y_j,z_l$ for $i,j\le3$ and $l\le2$.
$$
 U_i D=M_i(I+A^{-2}K_i)+o(A^{-2}),\quad
 D^{-1}w_j=c_j+A^{-2}y_j+o(A^{-2}),\quad
 D^{-1}v_l=\gamma_l e+A^{-2}z_l+o(A^{-2}).
$$
Indeed the first follows from the defining pair of $D$, and inverting $U_iD$ on the observed columns gives the others.

Set $H=U_4D$. The cap gives $\|H\|=O(A^2)$ and $\|Hc_1\|_\infty=\|U_4 w_1\|_\infty\le 2A^2$. From $U_4v_1=O(1)$ we get $He=O(1)$. Since $(c_1)_2=37$, we obtain $\|He_2\|_\infty\le 2A^2/37+O(1)$. Applying $H$ to $D^{-1}(v_2-rv_1)$ and allowing either exceptional order now gives
$$
 |e_2^\top(z_2-rz_1)|\ge R.
$$

Write $\|x\|_S^2=x^\top Sx$. For each $l$ put $J_l=S_l^{-1}\sum_{i:a_i=l}M_i^\top M_i K_i$. The squared errors on the main draws give
$$
 d_1\ge\frac3{11}\sum_l\|p_l\|_{S_l}^2,\quad p_l=z_l+\gamma_l J_l e,\qquad
 d_2\ge\frac1{11}\sum_{l,j}\|J_l c_j+y_j\|_{S_l}^2 .
$$
These bounds follow by replacing each $K_i$ by its group mean $J_l$. Expanding the squares leaves a nonnegative sum of deviations with zero cross term. Relax the anchoring conditions $y_1=y_2=0$ and minimize the second bound over all common shifts $y_j$, obtaining $y_j=-Jc_j$ for $J=(S_1+S_2)^{-1}(S_1J_1+S_2J_2)$. With $u_l=(J_l-J)e$ this gives
$$
 d_2\ge \frac{\kappa}{11}\sum_l \|u_l\|_{S_l}^2 .
$$
Indeed among matrices with first column $u_l$, the matrix $u_l q_0^\top$ minimizes the sum over the three $c_j$ by completing the square in the second column. Finally
$$
 z_2-rz_1=p_2-rp_1-\gamma_2(u_2-u_1).
$$
Cauchy–Schwarz bounds the absolute second coordinate of the first difference by $\sqrt{\sigma\sum_l\|p_l\|_{S_l}^2}$ and of $u_2-u_1$ by $\sqrt{\nu\sum_l\|u_l\|_{S_l}^2}$. This proves (4).

At fixed books any stochastic encoder is a mixture of finitely many deterministic joint assignments, by sampling decisions for all possible draws in advance. Pass to limiting mixture weights. Every assignment of positive limiting weight has bounded scaled losses, so after extraction it satisfies (4) at its limit. The concavity of square root preserves the inequality on averaging. Terms from vanishing weights can only add nonnegative contributions to the limiting scaled losses.

**Local construction.** Split $R=s+t$ with $s,t\ge0$. For $l=1,2$ choose
$$
 p_l=(s/\sigma)(-r,1)_l S_l^{-1}e_2,\qquad
 u_l=(t/(\gamma_2\nu))(1,-1)_l S_l^{-1}e_2 .
$$
Put $L=A-\sqrt A$, $B_l=I+u_l q_0^\top/L^2$, and
$$
 x_l=B_l^{-1}(\gamma_l e+p_l/L^2),\qquad
 D=\begin{pmatrix}1&L/37\\-1&L/37\end{pmatrix}.
$$
Use first words $D x_l$ and main second words $D c_j$. Use main row words $M_iB_{a_i}D^{-1}$ and exceptional row word $[G_1\ G_2][x_1\ x_2]^{-1}D^{-1}$. The exceptional second word is $D(x_1+2x_2)/200$. The exceptional outputs are exact. The two main error vectors are $M_i p_{a_i}/L^2$ and $M_i u_{a_i}(q_0^\top c_j)/L^2$. Summing gives
$$
 D_1=\frac{s^2}{a_*^2 L^4},\qquad D_2=\frac{t^2}{b_*^2 L^4}.
$$

To check the cap, $x_l=\gamma_l e+(p_l-\gamma_l u_l)/L^2+O(L^{-4})$. The second coordinate of $x_2-rx_1$ is $R/L^2+O(L^{-4})$ by the choices above. Thus $H=[G_1\ G_2][x_1\ x_2]^{-1}$ has bounded first column and second column $L^2(G_2-rG_1)/R+O(1)$ by the pair inverse. Each entry of $HD^{-1}$ is at most $L+O(1)$ in absolute value since the second row of $D^{-1}$ is $(37,37)/(2L)$. The $D c_j$ entries cost at most $L+59$. All other entries stay bounded, uniformly in the split.

Take $t=\min\{R,b_*\sqrt\tau(L/A)^2\}$ to respect the exact budget in (3). Together with (4) applied to a subsequence realizing the lower limit, this proves (3). Minimizing the sum on the line in (4) gives the stated sum constant. In particular $B=0$ has a strictly positive leading coefficient even though the uncapped infimum is zero.

## Exact fits by linear algebra

Return to a fixed table $X$ on any finite support. Let $J$ be the union of observed slots. For any proposed subspaces $W_i\subseteq\mathbb R^{N_i}$ form the scalar solution space
$$
 L=\{z\in\mathbb R^J:z|_{N_i}\in W_i\ \text{for every }i\}.
$$
A width-$k$ fit exists exactly when one can choose $W_i$ of dimension at most $k$ containing the row space of $X_{i,N_i}$ and satisfying
$$
 L|_{N_i}=W_i\quad\text{for every }i. \tag{5}
$$
In particular, when every observed row matrix has rank $k$ there is **no subspace search**. Use its row space, stack the linear equations from the orthogonal complements, take a nullspace and check the local ranks of a basis. A larger observed rank rules out even a limiting fit.

For necessity, take the row spaces of the private book restricted to each $N_i$. Its $k$ scalar rows, viewed globally, belong to $L$ and attain all the local spans. Conversely, select $k$ elements of $L$ whose restrictions span $W_i$ simultaneously. This is possible since for each individual $i$, (5) makes at least one maximal minor a nonzero polynomial in the coefficients of the $k$ choices. A finite product of these polynomials is nonzero somewhere over the reals. Put the chosen elements in the rows of the private book and solve each local linear system for $U_i$. One can sample rational coefficients in a basis and verify the ranks, or search a grid with more entries per coordinate than the sum of the local dimensions by univariate interpolation.

### A hidden dependence on just four slots

Take slots 1 and 3 in the first task, slots 2 and 4 in the second, and three rows with the following observed columns. Set $a=e_1+e_2$.

| Row | 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- |
| 1 | $e_1$ | $e_2$ | $a$ | |
| 2 | $e_1$ | $e_2$ | | $a$ |
| 3 | | | $e_1$ | $e_2$ |

Here $z_3=z_1+z_2=z_4$ for every $z\in L$. Its restriction to row 3 has rank one. The first two rows force slots 3 and 4 to agree in their common coordinates. Yet every pair **seen together** in each row is independent. Use private columns $e_1,e_2,a,a+t(e_2-e_1)/2$ with identity maps in the first two rows and $[a\ \ a+t(e_2-e_1)/2]^{-1}$ in the third. This is a limiting fit. The obstruction concerns the assignment shown. The five-bit proof above also excludes changing assignments.

## A complete width-two test for limiting fits

This test treats arbitrary real observed columns, including zeros and parallel pairs. The width is two and $m$ may be any positive integer. The use of a tree for the orders of two-by-two minors has classical context in [Speyer and Sturmfels, *The Tropical Grassmannian*](https://arxiv.org/abs/math/0304218). We give the argument here for partial real columns, including signed leading coefficients, the row restrictions and the recovery of actual books. The orders alone would miss the target ratios.

Ignore empty rows. If $|J|<2$ every table fits at this width. Otherwise apply these steps.

1. For each row of degree at least two choose a rank-two real matrix $B_i$ of shape $2\times |N_i|$ whose row space contains that of $X_{i,N_i}$. When the observed rank is two, use any basis. A rank larger than two is impossible. Write $m_{i,jl}=\det(B_{ij},B_{il})$ in a fixed order $j<l$.
2. Choose a rooted tree with leaves $J$, each internal vertex having at least two children. Assign a nonnegative integer $u_j$ and a real nonzero $a_j$ to each leaf. Give each internal vertex $v$ a height $r_v$, with root height zero and integer heights strictly increasing down each internal edge. Give the children $D$ of $v$ pairwise distinct real coordinates $\xi_{v,D}$.
3. For a pair $j<l$ take its lowest common ancestor $v$ and the two children $D_j,D_l$ on the paths to the leaves. Compute
$$
 d_{jl}=u_j+u_l+r_v,\qquad
 c_{jl}=a_j a_l(\xi_{v,D_l}-\xi_{v,D_j}).
$$
For each row in step 1 let $b_i$ be the minimum of $d_{jl}$ over pairs in that row. Require
$$
 m_{i,jl}\ne0\ \Longleftrightarrow\ d_{jl}=b_i,\qquad
 m_{i,jl}=s_i c_{jl}\quad\text{on those minimum pairs} \tag{6}
$$
for a single real $s_i\ne0$ in each row.

**Closure criterion.** A limiting fit exists if and only if these choices exist. This is a finite test for algebraic inputs. Enumerate tree shapes and zero patterns. Feasibility of the orders uses homogeneous linear equalities and strict inequalities over the rationals, with nonnegative orders obtained by shifting all leaves equally. Scaling clears denominators. The remaining real conditions are polynomial, including the row-space containments by writing $X_{i,N_i}=H_i B_i$. They can be decided by real quantifier elimination. The general test carries no fast runtime guarantee.

**Construction.** Along the path to $j$ put
$$
 z_j(t)=\sum_{v\text{ internal on path to }j}
       t^{r_v}\xi_{v,D_j},\qquad
 v_j(t)=a_jt^{u_j}(1,z_j(t))^\top .
$$
In a difference of slopes the terms above the first branching cancel, so
$$
 \det(v_j(t),v_l(t))=t^{d_{jl}}(c_{jl}+O(t)).
$$
In each row of degree at least two choose a pair $j,l$ with $m_{i,jl}\ne0$. Map its private columns exactly to $X_{ij},X_{il}$ using their inverse pair matrix. By Cramer's rule and (6) the coordinates of every other slot in this pair basis converge to those of the corresponding column of $B_i$, with error $O(t)$. Applying $X_{i,N_i}=H_i B_i$ proves convergence to all targets. A singleton row maps its one nonzero private vector to its target.

For the hidden pair example take $u_j=0$ throughout, leaf amplitudes $(1,1,2,2)$ and slopes $(0,1,1/2,1/2+t/4)$. The root has children $1,2,\{3,4\}$ and the last child branches at height one. Only slots 3 and 4 have a determinant tending to zero, equal to $t$. Normalizing the first two columns to the standard basis gives precisely the private words above.

This also gives a cap bound. Let $\Delta$ be the maximum of the row minima $b_i$ and the $u_j$ on singleton rows, including zero in the maximum. The private words are bounded and the row maps can be chosen $O(t^{-\Delta})$ by the inverse formula. If $\Delta=0$, take a limit for an exact fit. Otherwise a common rescaling by $t^{\Delta/2}$ on matrices and its reciprocal on private words gives squared approximation error $O(A^{-4/\Delta})$ at cap $A$. This exponent belongs to the chosen witness. Optimality need not follow from it.

**Necessity.** Take a sequence of fitting tables converging on the observed cells. Perturb each finite private book so that all vectors are nonzero and all pairs independent, changing the observed products by $o(1)$. This is possible by density, with the perturbation size chosen after the row maps at that step are known. Pass to a subsequence on which the restricted private row spaces converge for every row of degree at least two, by compactness of their orthogonal projectors. The limiting planes contain the observed row spaces. Choose the $B_i$ accordingly. There exist invertible $2\times2$ row maps $H_{i,n}$ taking the restricted private books to matrices tending to $B_i$. For example project both basis rows of $B_i$ onto the nearby planes. They are eventually independent.

Use a common change of coordinates so each private vector is $\lambda_{j,n}(1,z_{j,n})^\top$ with finite slopes. One can first take limits of the finitely many lines and choose the vertical direction outside those limits, absorbing the change in $H_{i,n}$. To construct the tree, start with all leaves. In a set $v$ of at least two leaves let $\delta_{v,n}>0$ be the diameter of its slopes. Subtract the slope of any fixed representative and divide by $\delta_{v,n}$. Pass to a subsequence where all normalized slopes converge and group equal limits into children. At least two limits differ. Repeat on each nonsingleton child. The tree is finite, child diameters are $o(\delta_{v,n})$, and for a pair branching at $v$ we have
$$
 z_{l,n}-z_{j,n}
 =\delta_{v,n}\big(\xi_{v,D_l}-\xi_{v,D_j}+o(1)\big).
$$

Pass to constant signs of all $\lambda_{j,n}$ and $\det H_{i,n}$. Collect the natural logarithms of their absolute values and of the diameters into a vector $y_n$. For each nonzero desired minor, the sum of its row log determinant, its two leaf logs and its branching diameter log tends to
$$
 \log\left|m_{i,jl}/(\xi_{v,D_l}-\xi_{v,D_j})\right|.
$$
For a zero minor the same sum tends to $-\infty$. The log diameter of an internal child minus that of its parent tends to $-\infty$ too. Write the finite-limit equations as $P y_n\to b$ and all the divergent ones as $Q y_n\to-\infty$ coordinatewise.

The range of $P$ is closed. Take a linear right inverse $R$ on this range. From $Rb$ obtain the constant multipliers by exponentiation. Restore the signs of the leaf and row factors, and absorb each positive diameter multiplier into all child coordinates at its vertex. This gives the signed equalities in (6). Meanwhile $-(y_n-RP y_n)$ is in $\ker P$ with all $Q$-coordinates eventually positive. The matrices have integer entries, so a rational vector in this kernel still satisfies the strict inequalities. Multiply to obtain integers. Its leaf and diameter coordinates give the orders. Its row coordinates cancel the common minimum order in each row. Subtract the root height from all heights and shift all leaf orders up together if needed, adjusting the row coordinates to compensate. This proves all order requirements, without assuming the original sequence had power-law scales.

### Checks and scope

Run `python3.11 -B check_vector_closure.py` here and compare the [transcript](check_vector_closure.txt). The checks use integer and rational arithmetic for the examples, the comparison of all ordered triples, the finite assignment cases and ten splits and caps in the construction for (3). The existence and limiting arguments are mathematical proofs. For a fixed encoding these tests concern posterior predictions, so the variance terms remain even for a perfect posterior fit. The results concern [the finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) under the stated multiplication and information rules. A remaining question is whether the best possible cap exponent can be read from the orders after accounting for cancellations in the inverse pair maps.

