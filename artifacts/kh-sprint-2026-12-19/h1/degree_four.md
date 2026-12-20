# Adaptive probe lower bound for degree-four sum of squares

There are sign Hadamards of every sufficiently large order $d=4^b$ on which any adaptive mask selector using degree-four sum of squares to certify its answer from both Gram identities, the sign squares and the observations needs
$$
 \Omega\big(d^{25/24}/(\log d)^{1/6}\big)
$$
scalar observations. The input is one all-ones vector. The conclusion holds even for allowed normalized peak $n^{1/3}$ with $n=\lfloor c d^{1/4}/\log d\rfloor$ as in [the joint Gram construction](joint_gram.md), above $\sqrt{2\ln(4d)}$ for large $d$.

More precisely, for any proposed mask on a shorter transcript we construct a degree-four pseudoexpectation with a violating first moment. It gives every equation times every polynomial within the degree budget its prescribed value, and is nonnegative on all squares of quadratics. Moreover the **same moments** are realized on all sets of at most $\lfloor c_* n^{1/3}\rfloor$ cells by consistent local sign distributions. Thus both Gram equations hold in expectation after conditioning simultaneously on any two cells of positive joint probability. The local conclusion also allows the addition of any nonnegative polynomial test of degree at most four supported on one such set.

These are certificate lower bounds. No scalar completion, global law, unrestricted signing lower bound or time bound for H1 follows. A selector exploiting higher-degree consequences or other structural information could evade them.

## Input from the degree-two proof

Use the table and the notation $M=M_0+N,\ P,Q,\Pi,W$ of [joint_gram.md](joint_gram.md). In its probe budget $\delta d n^{1/6}$ take $\delta$ a sufficiently small fixed positive constant, at most $2^{-32}$. Its estimates hold unchanged with this smaller choice. If the true table already violates the claimed peak use the point mass there. Otherwise that note gives means with a violating score and a covariance $W$. In the bulk of $p=|I|$, $q=|J|$ remaining rows and columns write the variables as $X=M+Y$, with $\mathbb E Y=0$ and $\mathbb E YY^\top=W$ when $Y$ is viewed as a cell vector. We use formal expectations. Outside the bulk take the prescribed strip signs deterministically.

Let $H=\mathbb R^{p\times q}$. Each centered index will be supported on $\Pi H$, the matrices $Z=PZQ$ vanishing on the remaining observations $\Omega$. Write
$$
 \epsilon=C\sqrt{(a+n+h+l)/d}=O(n^{-1/3})
$$
with $a,h,l$ from that note and a sufficiently large absolute $C$. Its (7),(8) give the projection hypotheses of [the symmetric lifting lemma](symmetric_lift.md). For any sufficiently small fixed $\eta>0$, by first taking $\delta$ sufficiently small and then $d$ sufficiently large,
$$
 \max\big(\max_{\rm free}|M_f|,\ \|N\|_{\rm op}/\sqrt d,\
                   \|W-\Pi\|_{\rm op}\big)\le \eta.                 \tag{1}
$$
Indeed the means obey the two estimates in the planting step of that note, and its covariance correction is $O(\delta)+o(1)$ in operator norm. All implicit constants below can be chosen independent of sufficiently small $\eta,\delta$.

For the quadratic contractions $\mathcal C=(L,A,B)$ of the lifting lemma the constraints on $Y$ read
$$
 \mathcal C(Y\otimes Y)=g-\mathcal B(Y),
 \quad g=(w,F,G)=(\operatorname{diag} W,\ dP-NN^\top,\ dQ-N^\top N),
$$
$$
 \mathcal B(Z)=\big((2M_f Z_f)_f,\ NZ^\top+ZN^\top,\
                                  N^\top Z+Z^\top N\big).           \tag{2}
$$
Indeed $w_f=1-M_f^2$ and $\mathcal C W=g$ by construction. Products between $M_0$ and $Z$ on either axis vanish. The other Gram equations involving the strips hold by the support condition and the given means.

## Exact third moments

For symmetric centered third moments $D$ impose
$$
 \mathcal C D=-\mathcal B W,                                       \tag{3}
$$
using each column $W_c$ as a bulk matrix. At free cells the diagonal is $-2M_f W_{fc}$ and the Gram data are the two linear terms of (2) with a minus sign. They are supported as required by the lifting lemma. The diagonal sums agree because one may replace $N$ by $M$ against any matrix in $\Pi H$. In (1) of the lemma the difference of the two sides is
$$
 (FN-NG)_{uv}=0.
$$
The terms containing $N_{ij} W_{uj,iv}$ cancel by symmetry of $W$, leaving its two partial traces. This is the balance used in [the one-cell argument](conditional_grams.md).

The size (2) of the lifting lemma is $O(\eta)$ here. Indeed $M$ multiplies only free coordinates, and $\|NZ^\top\|_F\le\|N\|_{\rm op}\|Z\|_F$. The projected lift gives $D$ supported on $\Pi$ in every index, with $\|D\|=O(\eta)$. Support in all indices is needed when a strip equation is multiplied by a quadratic.

## Fourth moments and compatibility

For symmetric centered fourth moments $V$ require
$$
 \mathcal C V=g W-\mathcal B D,                                    \tag{4}
$$
where $(gW)_{\alpha;c,e}=g_\alpha W_{ce}$ and $D_{\cdot;c,e}$ serves as a bulk matrix. Support and diagonal sums hold as in (3). Commuting any two quadratic contractions gives
$$
 g_\alpha g_\gamma+\mathcal B_\alpha W \mathcal B_\gamma^\top
$$
in either order, using symmetry of $D$ and (3). For the remaining balance (1) of the lemma fix the last cell $e$ and write $Z=W_e$, $A_e=-(NZ^\top+ZN^\top)$ and $B_e=-(N^\top Z+Z^\top N)$. Expanding the difference of its sides in (4) gives
$$
 (FZ-ZG-NB_e+A_eN)_{uv}=d(PZ-ZQ)_{uv}=0.
$$
Here the terms with $N_{ij}D_{uj,iv,e}$ cancel. Thus (4) is compatible.

An arbitrary solution to (4) need not be positive on quadratic squares. Start instead with the symmetric tensor
$$
 V_0=\operatorname{Wick}(W)-\Pi^{\otimes4}U,\qquad
 \operatorname{Wick}(W)_{f,g,c,e}=W_{fg} W_{ce}+W_{fc} W_{ge}+W_{fe} W_{gc}.
$$
Take $U$ equal to $2$ on four equal cells, $1/d$ when its four cells are the four distinct corners of a rectangle, and zero otherwise. In any two-against-two grouping it has bounded operator norm by absolute row sums. At $W=I$ the three contractions of $U$ reproduce the contractions of the two crossed Wick terms up to $O(\epsilon^2+1/d)$ in the data norm (2) of the lemma. To see this, the cell diagonal is exact. For the row contraction the desired array is
$$
 A^I_{iu;c,e}=\sum_j\big({\bf1}_{ij=c}{\bf1}_{uj=e}
                       +{\bf1}_{ij=e}{\bf1}_{uj=c}\big).
$$
The diagonal $i=u$ is exact and the off-diagonal is reproduced with factor $(q-1)/d$. The column version has factor $(p-1)/d$. These factors differ from one by $O(\epsilon^2+1/d)$, and deleting the diagonal costs a bounded factor by the masking argument in the lemma.

For clarity, the contractions of the two crossed Wick terms at a general covariance $W$ are denoted by $\mathcal K(W)$. Their data norm is $O(\|W\|_{\rm op}^2)$, with the corresponding bilinear bound when the two factors are different. The diagonal and ordinary Gram bounds follow by applying the two contractions to $W\otimes W$ and its output swap. In the crossed grouping of
$$
 A^W_{iu;c,e}=\sum_j(W_{ij,c}W_{uj,e}+W_{ij,e}W_{uj,c})
$$
the first term is a Gram matrix of the map $z\mapsto(\sum_j z_j W_{ij,c})_{ic}$ of norm at most $\sqrt p\,\|W\|_{\rm op}$. Indeed sum the squared norms of $W^\top(e_i\otimes z)$ over $i$. The second term is a sum over $j$ of a tensor product of two restricted matrices with a swap and has norm at most $q\|W\|_{\rm op}^2$. The column case is identical.

By the compression estimates in the lifting lemma, the contractions of $\Pi^{\otimes4}U$ agree up to $O(\epsilon)$ with the contractions of $U$ compressed on the last two indices by $\Pi$, and on the first outputs by restriction to free cells, $P\otimes P$, or $Q\otimes Q$ respectively. Those compressions of $\mathcal K(I)$ give exactly $\mathcal K(\Pi)$ since $\Pi\le P\otimes Q$. Therefore
$$
 \|\mathcal C(\Pi^{\otimes4}U)-\mathcal K(W)\|_{\rm data}
    =O(\epsilon+1/d+\eta) .                                       \tag{5}
$$

Finally $\|\mathcal B D\|_{\rm data}=O(\eta^2)$. For its diagonal and ordinary Gram bounds apply (1),(2) to $D$ viewed as a map on two input cells. For the crossed row bound, each matrix with entries $D_{uj;c,e}$ grouped as $(j,c)$ against $(u,e)$ has norm at most $\sqrt q\,\|D\|$. Indeed for each fixed $j$ one has a restriction of the grouping $c$ against the other two cells, then one stacks $q$ such maps. Multiplication by $N$ on the $j$ index costs at most $\eta\sqrt d$. The summand with $i,u$ exchanged uses the transposed grouping and symmetry in $c,e$. This gives the required bound after division by $d$, and the column bound follows the same way.

The first Wick pairing contracts to $gW$. By (5) the residual of (4) at $V_0$ is compatible, supported and of size $O(\epsilon+1/d+\eta)$. The projected lifting lemma gives an exact solution
$$
 V=V_0+E,\qquad \|E\|=O(\epsilon+1/d+\eta),\qquad
 E=\Pi^{\otimes4}E.                                                 \tag{6}
$$

## Positivity on all quadratic squares

The moments $1,0,W,D,V$ on the centered cells define a linear functional through degree four. Equations (2)–(4) give all multiples of the quadratic equations through degree four. Support gives the same for the linear equations, including observations. For positivity, project the variables onto $\Pi H$ and their symmetric quadratic coefficients onto $\operatorname{Sym}^2(\Pi H)$. This does not change any tested expectation. By subtracting multiples of (2), one can arrange for the quadratic coefficient $T$ of a test polynomial to satisfy
$$
 \mathcal C T=0.
$$
Indeed the orthogonal complement of this kernel within $\operatorname{Sym}^2(\Pi H)$ is spanned by the projected quadratic coefficients of (2). Subtracting one such equation alters the affine part too and preserves the expectation of the square by (2)–(4).

On this kernel the quadratic mean $\langle W,T\rangle$ can be absorbed into the constant term. The centered quadratic variance is
$$
 2\langle T,(W\otimes W)T\rangle-\langle T,U T\rangle
                    +\langle T,E T\rangle .
$$
Here $\|U T\|_F\le(2/d)\|T\|_F$. Diagonal pairs give zero. For cells sharing a row, the other side of the rectangle runs over all other rows, and their sum is minus the original entry by the zero column contraction. Shared columns use the zero row contraction. For two cells sharing neither coordinate, the other diagonal of their rectangle is uniquely determined. In each case there are two orderings.

Thus for sufficiently small fixed $\eta$ and then sufficiently large $d$, the quadratic variance is at least $\|T\|_F^2$, the linear variance is at least $(1-\eta)\|z\|^2$ for a linear coefficient $z\in\Pi H$, and the absolute covariance is at most $O(\eta)\|z\|\,\|T\|_F$ by (3) and the lift bound. These imply positivity including arbitrary constants. This proves the degree-four assertion. In particular the second moment of the peak witness is at least the square of its violating mean.

## Consistent local sign distributions for these moments

Set $t=n^{-1/3}$ so $\epsilon=O(t)$ and $d^{-1/2}\le t^6$. On distinct free cells the bounds are
$$
 W_{fg}=O(t^2),\qquad D_{fgc}=O(t^2),\qquad V_{fgce}=O(t^3).          \tag{7}
$$
We give the details since operator norm alone would not give these pointwise rates.

**Covariance.** Write $\Pi e_f=e_f+h_f$ on free cells. Then $\|h_f\|=O(t)$ and every entry of $h_f$ is $O(t^2)$ by Cauchy on the projection $I-\Pi$ for two free cells, and zero at fixed cells. Every row and column of $N$ has norm $O(t\sqrt d)$. Indeed in $PZQ$ of the joint construction one may bound a row by $3\sqrt l+\sqrt{2n/d}\,3\sqrt{\delta d}$ and a column by $3\sqrt h+\sqrt{2a/d}\,3\sqrt{\delta d}$. The planted perturbation has norm at most $2n^{1/3}$.

Write $W=\Pi+\Pi S\Pi$ with $S$ the sum of the uncompressed trial corrections of that construction. It has bounded norm. The off-diagonal part of each column of $S$ has Euclidean norm $O(t)$. For the first correction use (3) of the lifting lemma and $\|NN^\top e_i\|\le\|N\|_{\rm op}\|N^\top e_i\|=O(td)$ and its transpose. Later corrections together have norm $O(t)$ by the explicit contraction factor there. Consequently for free $f,g$, expansion in $h_f,h_g$ gives $(\Pi S\Pi-S)_{fg}=O(t^2)$, using the entry bound for $h_f,h_g$ against the diagonal of $S$.

Both partial traces of $\Pi S\Pi=W-\Pi$ have entries $O(t^2d)$ by (3) of the lemma and the row and column bounds for $N$. The same holds for $S$ by summing the last entry estimate, except on at most $2l$ or $2h$ terms involving an observation, where the bounded operator norm suffices. In the trial correction formula all off-diagonal entries of $S$ come from its off-diagonal partial traces divided by $p$ or $q$. This proves the covariance bound of (7).

**Third moments.** In each unprojected third-order lift the distinct part has trilinear norm $O(\rho/\sqrt d)$, so the same bound holds for each entry after projection. For the repeated part evaluated at three distinct free cells, expand the projections as $e_f+h_f$. With one changed slot a repetition forces that slot to match one of the two fixed cells and costs $O(t^2\rho)$. With two or more changes the norm bound suffices. Summing the geometric series gives the second estimate of (7).

**Fourth moments.** The Wick contribution is $O(t^4)$ on four distinct cells. The distinct part of $U$ has one-index fibers of norm at most $1/d$ since three corners determine at most one fourth. In each unprojected lift contributing to $E$ the distinct part has fiber norms $O(\rho/\sqrt d)$ by the lemma. Thus with zero or one changed slot the projected distinct parts contribute $O(1/\sqrt d)$ in total. With two changed slots and two fixed basis vectors the operator norm would give only $O(t^2)$. In the unprojected distinct part every entry is $O(\rho/\sqrt d)$, but we need control of a two-index slice here. In fact for every fixed pair of cells the two remaining slots of that part form a matrix of operator norm $O(\rho/\sqrt d)$, as verified just below. The rectangle part of $U$ with two fixed cells has norm at most $1/d$ since the remaining two slots give a partial permutation times $1/d$. With three or more changes the original norm bound suffices.

To verify the two-index slice claim for the distinct part of an ordinary lift, inspect (4) of the lifting lemma. Fixing the first two slots leaves a matrix of Frobenius norm at most $\|A\|_{\rm op}/q$. Fixing the last two leaves a matrix tensored with an identity, with operator norm at most $\|A\|_{\rm op}/q$. Fixing one slot in each pair restricts the column label of the remaining first-pair slot, and the remaining submatrix is a restriction of $A/q$. Masks, slot permutations and permutation averages preserve these estimates. The swapped terms in (6) of the lemma carry an extra $O(1/q)$ factor and even their full tensor operator norm after that factor is $O(\rho)$, which alone would be insufficient. With two fixed slots sharing a column label, swapping makes the remaining equal-column matrix block diagonal over that label, with each block bounded by $O(d)$ times the single-entry bound $O(\rho/(q\sqrt d))$. Fixing slots with different column labels in the pattern determines both labels and the same block-size estimate applies. This proves the slice claim.

For the repeated part of the corrections, sum the unprojected repeated tensors before expanding. Their sum has bounded operator norm and entries of the form $T_{ffce}=O(t)$ whenever $c\ne e$. Indeed the first residual on this diagonal is
$$
 -2W_{fc}W_{fe}-2M_f D_{fce}+
                  (\mathcal C_L\Pi^{\otimes4}U)_{f;c,e}
$$
where $\mathcal C_L$ denotes the cell contraction. The first two terms are $O(t^2)$ by the preceding bounds and (3) for repetitions. The third is $O(t)$ by the compression estimate of the lemma and $\Pi_{fc}\Pi_{fe}=O(t^2)$ for $c\ne e$. All later residuals together are $O(t)$ in data norm. The four-equal part of $U$ also satisfies this condition.

For four distinct inputs and one changed slot, repetition forces a match with one of the three fixed cells, giving $O(t^2)O(t)$. With two changes, if the altered slots match one another the bound is $O(t)\|h_f\|\|h_g\|$ since the other two cells differ. Otherwise at least one altered slot matches a fixed cell, and its coefficient is $O(t^2)$ while the other costs $O(t)$ in norm. This last estimate follows by summing over the at most two matching labels in either slot and excluding already counted matches. Three or more changes again use the operator bound. This proves (7).

**Local laws.** Fix $k=\lfloor c_* /t\rfloor$. For any set of at most $k$ free cells use a mixture of three equally likely branches indexed by $b=2,3,4$. In branch $b$ inject the cells uniformly into $k$ slots partitioned into disjoint $b$-sets and fewer than $b$ unused slots. A particular $b$-tuple of distinct cells occupies one group with probability $p_b=\lfloor k/b\rfloor/\binom{k}{b}$. Start with independent signs of means $M_f$. For each fully occupied group $S$ multiply its density by
$$
 1+\frac{3 a_S}{p_b}\prod_{f\in S}\frac{X_f-M_f}{1-M_f^2}.
$$
Take $a_{fg}=W_{fg}$ and $a_{fgc}=D_{fgc}$. For four distinct cells take $a_S=V_S$ minus the fourth centered contribution of the pair branch including its mixture weight. This contribution is $O(t^4)$, since each of the three pairings occurs with probability $O(1/k^2)$ and each pair factor has coefficient $O(kt^2)$. The triple branch gives zero for four distinct cells. The density factors are nonnegative by (7), $1/p_b=O(k^{b-1})$, and sufficiently small $c_*$. Each factor integrates to one and disappears upon deleting any group member. Thus restriction preserves the law because the injection remains uniform. The centered moment of each full group before averaging is $3a_S/p_b$ by the independent variance formula. This gives exactly (7)'s prescribed moments and (2)–(4) ensure the correct repetitions. Add fixed cells deterministically. Any event on two signs has indicator of degree at most two, which proves the conditioning assertion using the local laws term by term.

## Scope and next test

At zero bias with no observations and square order, a row-pair orthogonality equation multiplied by its two signs in a given column already forces the other rectangle moments to sum to $-1$. The symmetric choice $-1/(d-1)$ per rectangle has the required cancellation. Independent signs give zero and fail this test. The template $U$ uses $1/d$ in magnitude so its two contractions can also serve a nearly square bulk, and (6) repairs the discrepancy. The third moments must be supported in every slot before this argument works with observed strips. A direct transport of only the affine multiples leaves that requirement unchecked.

A next question is whether a lift through degrees five and six exists with bounded operator norm on three-against-three groupings after quotienting out multiples of the constraints. Even a positive answer there would still leave arbitrary deterministic selection open.

## Exact checks and a finite example

Run both scripts with Python's standard library.

~~~
python3 -B lift_check.py
python3 -B fourth_slots_check.py
~~~

The first starts with symmetric integer tensors on a $4$ by $5$ grid (seeds 1303 and 1304), keeps their contraction data and reconstructs other symmetric tensors by the ordinary lifts. All 900 third-order and 9,450 fourth-order contractions agree exactly. Among the assigned entries, 837 triples and 4,369 quartets differ from the original, including nontrivial use of the transports. This checks the unprojected algebra. The operator norm bounds rely on the proof.

The second uses the following example with actual Hadamards to test the slot construction on compatible data. At order $d=256$ take Walsh $A$ and $s_j=(-1)^{j_{\rm high}\cdot j_{\rm low}}$ on two groups of four bits. Observe every diagonal cell. Let $\tau$ be a uniform permutation of rows fixing zero and $\sigma$ an independent uniform column permutation. Independently take $\xi_0=1$ and independent signs $\xi_j$ of means $s_j/4$ for $j>0$. Put
$$
 X_{ij}=A_{ii} A_{\tau i,\sigma i} A_{\tau i,\sigma j}\xi_i\xi_j .
$$
These are row and column sign changes of a permuted Walsh table, fixing the observed diagonal. Their moments through degree four therefore obey both Gram equations with all required multipliers and are positive on squared quadratics. The original peak is $16$ while the expected score at row zero is $1+255/4=259/4>\sqrt{512\ln(1024)}$.

Here the slot construction works on all sets of six free cells, and every free sign has both values possible. For a non-anchor cell ($i>0,i\ne j$) the mean magnitude is at most $\mu=1/(4(d-1))$. To bound a product of $b\in\{1,2,3,4\}$ distinct non-anchor signs, condition first on the column multipliers. A row contributing one or two cells has a nonzero XOR of its Walsh column arguments after cancellation. Condition on the column permutation and all *other contributing* row labels. The selected label is uniform except for zero and the other contributing labels. The full Walsh sum is zero, so the magnitude of the conditional mean is at most $b/(d-b)$. For $b=1$ averaging the multipliers gives the stated mean bound. If every contributing row has at least three cells, there is only one row and the XOR involves four distinct permuted columns. It vanishes with probability $1/(d-3)$ and otherwise the mean magnitude is at most $1/(d-1)$. Write $L_b=b/(d-b)$, increased for $b\ge3$ to the maximum of this and $1/(d-3)+1/(d-1)$.

With $b$ non-anchor cells and $a$ cells in row zero, all distinct, the centered product has expectation bounded in magnitude by
$$
 L_b(1+\mu)^b+\mathbf 1_{a=0}\mu^b \qquad(b\ge1).
$$
Expand the non-anchor factors. Each surviving product of multiplier signs against the centered anchor factors has expectation at most one in magnitude by independence and $\mathbb E[(\xi_j-\mathbb E\xi_j)\xi_j]\le1$. If no non-anchor factor survives and $a>0$, the anchor expectation vanishes, as it also does when $b=0$ initially. For six slots the pair branch contributes five times the sum of pair products on any four cells, including its mixture weight. Indeed each pairing occurs with probability $1/15$ and each factor has coefficient $15$ times its covariance. Using the displayed bounds the script finds density perturbations smaller than $0.12,0.36,0.78$ in the three branches. Thus the same degree-four moments admit the claimed consistent slot laws here.

On cells $(0,1),(0,2),(0,3),(1,0),(1,2),(1,3)$ the script computes the exact centered moments from a uniform balanced sign row $A_{\tau1,\sigma j}$ and the independent multipliers. For $2h$ distinct positions of that row the product expectation is $(-1)^h\binom{d/2}h/\binom d{2h}$ by expanding $(1-z^2)^{d/2}$. All 720 placements per branch give, after averaging, agreement on 192 marginal events and all 57 moments through degree four including normalization. Four higher moments differ. This finite example starts from a global law and illustrates how the correction branches fit together. The asymptotic argument only assumes the projected moment data and obtains no global law.
