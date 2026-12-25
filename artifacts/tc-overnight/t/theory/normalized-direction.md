# An exact centered-update test from a validation direction and body norm limits

A validation gradient with zero encoder component makes candidate scores depend on the unseen gradients only through their lengths. The centered update still depends on their directions. This permits an exact worst-case test, including the effect of the unknown selection on the possible lengths. Two trainable gates are enough to realize the test's uncertainty in a normalized classifier. A four-row example separates cosine thresholds $0.7399$ and $0.74$ without evaluating a candidate gate gradient.

## Observations before committing to a selection

Let $H_i$ be the visible head gradients, with $n_i=\|H_i\|^2>0$, and let the unit validation gradient be $(q,0)$. Write $a_i=\langle q,H_i\rangle$. The full gradients are $(H_i,b_i)$ in disjoint parameter coordinates. Only bounds $0\le L_i\le\delta_i=\|b_i\|^2\le U_i<\infty$ are known for the body. We first allow the bodies to vary independently subject to these intervals. The [normalized classifier](normalized-order.md) gives the required query and bounds from forward information. A specific class realizing independence is given below.

There are $N$ rows, ordered by decreasing cosine and then increasing ID. Compute the tentative head set $S$ of size $0<k<N$ using $a_i/\sqrt{n_i}$. The unknown full scores are
$$
 a_i/\sqrt{n_i+\delta_i}.
$$
The objective is to guarantee, before any full selection, that the centered full-gradient means for $S$ and the full top set have defined directions with cosine at least $0<\rho<1$. Center by the exact population mean. No empirical mean estimate is assumed.

## Which full sets can occur

For a proposed $k$-set $F$, require every $i\in F$ to outrank every $j\notin F$. Different numerator signs, including zero, settle the comparison. Two zeros use the IDs. For equal nonzero signs require
$$
 \operatorname{sgn}(a_i)\big[a_i^2(n_j+\delta_j)-a_j^2(n_i+\delta_i)\big]\ge0,
$$
with strict inequality when $j$ has the better ID. These constraints are affine in the unknown squared lengths. Call the resulting region in the interval box $D_F$. A set is possible exactly when $D_F$ is nonempty. For independent lengths, put every proposed winner at its best possible key and each other row at its worst. This realizes $F$ if it is possible at all. For each feasible $F$, replacing strict inequalities by weak ones gives its closure by interpolation with a feasible point.

The same comparisons can use only linear space. Once the fixed comparisons across signs and among zeros are checked, at most one nonzero sign group has both winners and losers. Within it order by increasing $d_i=\operatorname{sgn}(a_i)(n_i+\delta_i)/a_i^2$. The weak comparisons ask for a threshold above or equal to all winning $d_i$ and below or equal to all losing $d_i$ in this group. For the exact ID rule require this **and** a second such threshold on $d_i+\varepsilon i$, for some $0<\varepsilon\le1$ and numerical IDs $i$. This excludes every forbidden equality. Conversely, finitely many strict gaps survive a sufficiently small perturbation, and permitted equalities go in the required direction. Maximize $\varepsilon$ and require a positive value to test strict feasibility. Skip these thresholds when there is no split group.

The search can be restricted using the best and worst key of each row over its interval. A row is compulsory when fewer than $k$ other best keys beat its worst key. It is impossible when at least $k$ other worst keys beat its best key. These tests are exact for individual membership by independence. If $m$ rows are compulsory and $b$ others remain possible, examine at most $\binom b{k-m}$ sets. This can be expensive when many scores overlap.

## A short sufficient check

Put $s=\mathbf1_S/k-\mathbf1/N$, $f=\mathbf1_F/k-\mathbf1/N$, and let $p=Hs$, $r=Hf$, where $H$ has the vectorized visible columns. The centered full updates are $x=(p,Bs)$, $y=(r,Bf)$, with $B$ the matrix of body columns. One can upper bound $\|B(s-f)\|$ by
$$
 D=\sum_i|s_i-f_i|\sqrt{U_{i,F}},\qquad
 U_{i,F}\ge\sup_{\delta\in D_F}\delta_i .
$$
Each $U_i$ works, but the score inequalities can improve these bounds, especially on entrants. Entries shared by both selections or excluded by both do not enter this sum.

For $p,r\ne0$, choose any $v>0$ with $A=2-\rho(v+1/v)>0$. It suffices that
$$
 2p^\top r-\rho(v\|p\|^2+\|r\|^2/v)-\frac{1-\rho^2}{A}D^2\ \ge0.        \tag{1}
$$
Indeed, write $Bs=u+d/2$ and $Bf=u-d/2$. In $2x^\top y-\rho(v\|x\|^2+\|y\|^2/v)$ the terms involving $u$ are $A\|u\|^2-\rho(v-1/v)u^\top d$. Completing the square gives (1) as a lower bound since $\|d\|\le D$. The arithmetic-geometric mean inequality then gives the cosine guarantee. This is the same free-center calculation as in the pilot direction test, here with length limits from the score order and architecture. The choice $v=1$ gives the simpler condition
$$
 \|p+r\|^2\ge\frac{1+\rho}{1-\rho}\big(\|p-r\|^2+D^2\big).
$$
Check every feasible $F$. This test can precede the exact one.

## A necessary and sufficient check with small matrix blocks

For a feasible $F$ write $a=1/k-1/N$, $b=1/N$. The body updates use only the following sums over three disjoint groups,
$$
 u=a\sum_{i\in S\cap F} b_i-b\sum_{i\notin S\cup F} b_i,\qquad
 v=\sum_{i\in S\setminus F}b_i,\qquad w=\sum_{i\in F\setminus S}b_i.
$$
Indeed $Bs=u+a v-b w$ and $Bf=u-b v+a w$.

To encode a sum, process its signed terms $c_i b_i$ in any order. Use a variable for each squared partial length $R$, starting at zero. For a step from $R$ to $R'$ with $D_i=c_i^2\delta_i$, require
$$
 \begin{pmatrix}
 R & (R'-R-D_i)/2\\
 (R'-R-D_i)/2 & D_i
 \end{pmatrix}\succeq0.                                                    \tag{2}
$$
This is exactly the Gram condition for the preceding sum and the new term. Together with the squared-length bounds it suffices to realize every step in a plane by choosing the angle of the new term, including the cases of zero length. Empty groups have final squared length zero.

Take a positive semidefinite $3\times3$ matrix $K$ with diagonal the three final squared lengths. Put $l=(1,a,-b)^\top$, $m=(1,-b,a)^\top$, and
$$
 X=\|p\|^2+l^\top Kl,\qquad Y=\|r\|^2+m^\top Km,\qquad Z=p^\top r+l^\top Km.
$$
These are the squared norms and dot when $K$ is the Gram of $u,v,w$. First rule out $X=0$ and $Y=0$ separately with $\delta\in D_F$, retaining the strict inequalities. If either is feasible, defined directions are not assured. The corresponding test can be skipped when its visible contrast is nonzero.

Then minimize $Z-\rho t$ under the constraints on the partial sums and $K$, together with
$$
 \delta\in\overline{D_F},\qquad
 \begin{pmatrix}X&t\\t&Y\end{pmatrix}\succeq0 .                              \tag{3}
$$
Pass when every minimum is nonnegative and all required nonvanishing checks passed. These are semidefinite problems with linear objectives. A floating solver's success message alone does not certify an exact sign.

**Theorem.** The test with (2) and (3) is sufficient in every positive body dimension. It is also necessary for all independent completions in any dimension at least two.

**Proof.** Every actual completion supplies the displayed Gram matrices. Conversely any feasible $K$ is the Gram of three vectors in dimension at most three. Rotate the planar realizations of the partial sums to their prescribed final vectors and undo the signed weights. The three groups have no shared rows, so both updates and individual squared lengths are realized. At fixed $K$ the largest feasible $t$ is $\sqrt{XY}$, making a negative minimum equivalent to an angular violation when norms are nonzero.

The Gram and partial-sum variables are bounded by the individual length bounds. The weak feasible set on these variables and $t$ is compact. A strictly negative value on the boundary persists for a convex combination sufficiently close to it with any feasible strict point, using $t=0$ on that point. The separate zero checks use the actual region because an unattained zero at the boundary does not invalidate defined directions.

It remains to reduce a failure to two dimensions. If $X$ or $Y$ vanishes, $K$ already has a nontrivial null vector and rank at most two. Otherwise, keep the three lengths and both $u^\top v$ and $u^\top w$ fixed. Make the parts of $v$ and $w$ perpendicular to $u$ point in opposite directions. When $u=0$, make the whole vectors antiparallel, allowing zero lengths. This can only decrease $v^\top w$, and puts the three sums in one plane. For a change $\Delta\le0$ in that dot, $X,Y$ both increase by $-2ab\Delta$ and $Z$ changes by $(a^2+b^2)\Delta\le0$. Thus $Z-\rho\sqrt{XY}$ cannot increase. A strict violation persists, and the planar partial sums can still be rotated to the required totals. ∎

### Why one dimension can be insufficient

Let $N=4,k=2$, $q=(1,0)$ and use visible rows $(4,0),(1,0),(1,1),(-4,0)$, with fixed body lengths $1,2,1,0$. Then $S=\{1,2\}$, $F=\{1,3\}$. Multiply both updates by four. Their visible parts are $(8,-1),(8,1)$, and their body parts are $b_1\pm(b_2-b_3)$ respectively. In a plane take $b_2,b_3$ antiparallel and $b_1$ perpendicular to both. The cosine is $55/75=11/15$. In one dimension the minimum is $55/\sqrt{5589}$, since $|b_2-b_3|$ can only be 1 or 3. The target $147/200$ separates the two. This example uses fixed lengths in the abstract observation model.

## A network that realizes the uncertainty

Use the [normalized model and validation prototypes](normalized-order.md). For distinct candidate inputs let the encoder be
$$
 z_i=u_i+M_i\theta,\qquad\theta\in\mathbb R^2,\qquad\theta=0
$$
at the checkpoint. Here $u_i\ne0$ denotes a fixed base feature and $M_i$ contains two frozen feature streams on that input. The shared trainable parameters are the two gates and the readout. Assume $\|M_i\|_{\rm op}\le c_i$ by construction, for instance by bounding its Frobenius norm in the feature definition. The screening forward reads only the base stream. The other streams need not be evaluated at zero gates. Their values are outside the observations.

With $w_i=P_{h_i}W^\top r_i$, $b_i=M_i^\top w_i/\|u_i\|$. Thus take
$$
 L_i=0,\quad U_i=c_i^2(\lambda^2\|r_i\|^2-(r_i^\top\ell_i)^2)/\|u_i\|^2,
$$
using the score identity in the preceding note. This upper bound requires no evaluation of $w_i$ or of the feature streams. Conversely, any allowed $b_i$ can be produced by
$M_i=\|u_i\| w_i b_i^\top/\|w_i\|^2$ when $w_i\ne0$. Its operator and Frobenius norms coincide and are at most $c_i$. When $w_i=0$, take $M_i=0$. The converse uses the freedom to vary those frozen side features independently on distinct inputs, for example when they are an unread part of each record. Repeated labels on a single input generally share a matrix. Then the test is still sufficient but the converse need not hold.

## An exact extension when several labels share a prompt

Keep the gate encoder, now with $D$ gates, and allow one arbitrary frozen $M_j$ of operator norm at most $c_j$ per distinct prompt $j$. Here the restriction is the operator norm alone, since an additional Frobenius bound can exclude some realizations. Within a prompt it must be the **same matrix for every label**. Let $T_j$ have the tangent columns $P_h W^\top r_i/\|z\|$ at this prompt. The entries of $T_j^\top T_j$ use only logits and labels once $\|z\|$ is known, by (2) in the [order calculation](normalized-order.md). For the body Gram $K_j$ of the label variants the exact block constraints are
$$
 0\preceq K_j\preceq c_j^2 T_j^\top T_j,\qquad
 \operatorname{diag}K_j=(\delta_i)_{i\text{ at }j}.                         \tag{4}
$$
Necessity follows from $B_j=M_j^\top T_j$. Conversely, factor $K_j=B_j^\top B_j$. On the span of the tangent columns define a map by $T_j x\mapsto B_j x$. The inequality in (4) makes this well-defined with operator norm at most $c_j$. Extend by zero on the orthogonal complement to obtain $M_j^\top$. This requires enough gate coordinates to factor $K_j$. For example, when all labels occur once at a prompt the weighted sum of their tangent columns with weights $p_i$ is zero. Hence every body completion has the same cancellation. Independent length intervals miss this constraint.

For a proposed $F$ determine feasibility using the exact ID constraints together with (4). The endpoint shortcut for independent lengths no longer decides feasibility. For a feasible $F$, let $L_j$ have columns given by the restrictions of $s,f$ to prompt $j$. The Gram of its pair of body contributions is $A_j=L_j^\top K_j L_j$. Starting with a zero $2\times2$ Gram $G$, update it once per prompt by choosing a $2\times2$ matrix $E$ and imposing
$$
 \begin{pmatrix}G&E\\E^\top&A_j\end{pmatrix}\succeq0,\qquad
 G'=G+A_j+E+E^\top .                                                       \tag{5}
$$
Use the final $G$ for the body contributions to $X,Y,Z$, adding respectively $G_{11},G_{22},G_{12}$ to the visible terms. Run the nonvanishing checks and (3) with these block constraints in place of (2) and the three-sum Gram. As before, after establishing feasibility the weak inequalities give the closure by convex interpolation. Keep the full block constraints during this interpolation.

The resulting test is sufficient for any $D$, and exact when
$$
 D\ge\max(3,\max_j\operatorname{rank}T_j).
$$
To prove the dimension bound, (5) is the Gram of the preceding pair and the next pair. For fixed $G,A_j,G'$ only the symmetric part of $E$ is prescribed. Move the skew part along its one-dimensional line to an endpoint of the feasible interval. The interval is closed and bounded by the Gram diagonal bounds. At the endpoint the block is singular, since a positive definite matrix stays positive definite under sufficiently small perturbations. Thus the four vectors can be realized in dimension at most three. Align the first pair isometrically to the already constructed totals. The next pair has Gram $A_j$, so a rigid orthogonal change of coordinates on a factor of $K_j$ aligns its two contributions to this pair. Such a factor fits since (4) implies $\operatorname{rank}K_j\le\operatorname{rank}T_j$. Equal-Gram pairs, including dependent or zero vectors, induce an isometry of their spans which extends by completing orthonormal bases. Induction realizes the entire panel while retaining one matrix per prompt. This proves the claim. The sufficient dimension in this extension need not be minimal.

## Four correctly classified examples

Take $C=2,d=4$, $W$ with rows $\pm e_1^\top/\sqrt2$, $\tau=5\log 2/\sqrt2$, $c_i=2$, and $k=1$. The validation features are $\pm e_1$ with their respective labels. Use four distinct candidate records with the first label and unit base features
$$
 h_A=(4,3,0,0)^\top/5,\quad h_B=(3,4,0,0)^\top/5,\quad
 h_C=h_D=(1,-4,2,2)^\top/5 .
$$
Project the two readout rows isometrically onto their contrast and divide **both** gradient blocks by the common $\sqrt2$. Write $t_i=e_1^\top h_i$ and $d_i=1/(1+2^{5t_i})$. The visible gradients are $-d_i h_i$, with $d_i=1/17,1/9,1/3,1/3$. The body norm ratios $l_i=\|b_i\|/d_i$ satisfy $l_i\le2\sqrt{1-t_i^2}$. The scores are $t_i$ and $t_i/\sqrt{1+l_i^2}$.

The head picks $A$. Only $A$ or $B$ can win the full selection because $A$ scores at least $4/\sqrt{61}>1/5$. If $B$ wins, its squared ratio is at most
$$
 l_B^2\le (3/4)^2(1+36/25)-1=149/400,
$$
so $l_B<61033/100000$. For the two centered head updates the exact inputs to (1) are
$$
 \|p\|^2=131249/4681800,\quad\|r\|^2=7883/173400,\quad
 p^\top r=18269/520200.
$$
Take $D=6/85+61033/900000$, $v=17/15$ and $\rho=7399/10000$. The left side of (1) is strictly positive. When $A$ wins the updates coincide. Hence every allowed completion gives cosine above $0.7399$ despite the possible disjoint selections.

The threshold $0.74$ fails. In the same scaled coordinates take body gradients along one common axis with signed magnitudes
$$
 (6/85,-2543/37500,-1/20,-1/20).
$$
All meet the bounds. The second ratio is $61032/100000$, strictly below $\sqrt{149/400}$, so $B$ wins. The exact squared cosine is $121826580724721643824667/222483666688852843824667$, with positive dot and cosine below $0.74$. Changing only the sign of the second body keeps every score and norm fixed and raises the cosine above $0.98$. This explains why the exact direction test must allow for unknown correlations.

## Work and replay

For $M$ distinct candidate prompts and $V$ validation inputs, charge $M+V$ base forward passes, normalization and logits, the structural checks in the order calculation and the tentative head order. If validation is supplied by construction, those $V$ forwards can also be omitted. With a promised prototype query it requires zero candidate or validation reverse passes and no side-stream evaluations on success. Computing the three visible inner products for a proposed set can use a precomputed head Gram with entries $(r_i^\top r_j)(h_i^\top h_j)$, costing $O(N^2(C+d))$ arithmetic and $O(N^2)$ storage, or explicit sums of head gradients. Endpoint membership uses $O(N\log N)$ comparisons. Per proposed set the direct $k(N-k)$ comparisons compress to $O(N)$ scalar constraints. The independent test uses one $3\times3$ and $O(N)$ blocks of size $2\times2$. For shared inputs add one $4\times4$ block per prompt and the local Gram bounds (4), with matrix sizes equal to the numbers of offered labels. Constructing those local bounds costs quadratic work per prompt in its label count after the forward summaries. Tightening individual limits by linear optimization or solving the semidefinite problems adds its own cost. In the example one inequality and a scalar margin replace those optimizations.

The exact worst-case test can cost far more than evaluating the actual gradients. Direct full scoring at zero gates can use the same base inputs, evaluate the extra streams on unresolved examples and contract $M_i^\top w_i$ directly. It can also exploit the same interval exclusions, and measuring a specific pair of centered updates may take additional streams for the population mean. On abstention reuse all forward information or charge recomputation. No time saving follows just from avoiding probes. These claims concern a fixed checkpoint and full-set means with exact population centering.

Run `python3 -B normalized.py` and compare [the output](normalized.txt). The replay checks the scalar certificate and constructs the actual gate derivatives for both witnesses. These full computations verify the examples and are separate from the selection procedure. It checks both the direct and the compressed order comparisons on a small rational grid, and verifies the one-dimensional boundary and a shared-prompt obstruction. The semidefinite equivalence is proved above and does not require a numerical optimizer for these examples.
