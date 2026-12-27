# The price of sharing a rounded matrix

*Draft for [PR 22](https://github.com/robbiemu/sufficient-work/pull/22) · [proofs](../axes/) · [trained weight study](../frontier/README.md)*

One stored linear map has to serve two populations. How much error on one can we buy by tolerating more on the other? Knowing all the singular values of each product separately still leaves out how their preferred output axes meet.

We give a geometric answer for shared, in-range ternary rounding. Two products can attain their individual nuclear minima together **if and only if their output Gram matrices commute**. Away from commutation we give a sharp trace-norm lower bound on the price of reuse, and constructions with optimal powers of the commutator norm at fixed rank. For every second budget we give exact laws for several classes, including an attaining program through joint rank four at the original inner width. Its construction uses dependent rounding. A rank-four subspace may need five coordinates in the geometric argument.

The distinction between real axes and paid side information matters even for two vectors. So does specifying when the product means have to be correct. We end with a separate finite-format test on clipped weights. These are contributions to [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) under explicit, different coding contracts.

## 1. What is shared

Let $A$ be $m\times k$, let $B_i$ be $k\times n_i$ for $i=1,2$ and put $C_i=AB_i$. Require $s_i=\|C_i\|_{\rm op}\le1$. A sender sees the pair. Fix a common orthogonal output map $L$, orthogonal private maps $R_i$ and one $G\in GL(k)$ before drawing any letters. The centers and targets are
$$
 X=LAG,\qquad Y_i=G^{-1}B_iR_i^\top,\qquad T_i=XY_i=LC_iR_i^\top .
$$
Require all centers in $[-1,1]$. Round each scalar adjacently on $\{-1,0,1\}$ with its prescribed mean. No clipping. The decoder uses the **same** rounded weight $U$ in $UV_1$ and $UV_2$ and reverses the outer axes. Allow arbitrary dependence subject to the scalar laws and
$$
                   \mathbb E[UV_i]=T_i .
$$
Independence between operands suffices for the mean condition. Our objective is expected squared Frobenius error $D_i=\mathbb E\|UV_i-T_i\|_F^2$. A deterministic choice of axes still involves random scalar rounding. If we allow a mixture, require all the preceding conditions given each mode and apply the budget to the resulting expectations.

The scalar fields use **$2k(m+n_1+n_2)$ bits**, including zeros and deterministic coefficients. Real transforms are supplied free. A choice between two supplied policies adds a mode bit. These are instance-wise guarantees. Design, storage and application of arbitrary real transforms may dominate the cost.

Write
$$
 H_i=C_iC_i^\top,\quad N_i=\|C_i\|_*-\|C_i\|_F^2,\quad
 E_i=D_i-N_i,\quad K=H_1H_2-H_2H_1 .
$$
The nuclear norm $\|\cdot\|_*$ sums singular values. Use $\|\cdot\|_{1,e}$ for the sum of absolute entries. We ask for the least $D_1$ subject to $D_2\le B$, with proof of infeasibility when necessary.

## 2. An exact test for zero price

**Theorem 1.** Each $N_i$ is the individual minimum. Joint attainment is equivalent to $K=0$. Thus $B<N_2$ is always infeasible. For commuting Grams the optimum is $N_1$ at every other budget.

**Proof.** For an integer output $Z$ of mean $z$, $\mathbb E Z^2\ge\mathbb E|Z|\ge|z|$. Summing and using the product means gives
$$
 D_i\ \ge\ F_i:=\|T_i\|_{1,e}-\|C_i\|_F^2\ \ge\ N_i .                 \tag{1}
$$
A nuclear dual maximizer is a contraction. Equality of entrywise and nuclear norms forces it to have a unit entry of matching sign at every nonzero position. Its rows and columns have length at most one. Thus the support of $T_i$ is a partial matching, and conversely that support suffices. Both output Grams in the chosen axes must be diagonal.

For commuting Grams take a common eigenbasis on the joint image, complete through $\operatorname{im}A$, then outside. Nonzero rows of each product are orthogonal. Private rotations send them to distinct axes. Lift the image axes through $LA$ to columns of $G$ and complete with a basis of $\ker A$. Scaling the kernel columns up brings the corresponding rows of both $Y_i$ into range. The other rows are target rows, already in range. Now $X$ is a rectangular partial identity. Holding it fixed and rounding the inputs attains (1). The same argument on one product proves its individual minimum and shows that $B=N_2$ is always feasible. Conditional mixing cannot improve either individual minimum. [Full proof](../../tc-overnight/shared/theory/nuclear-axes.md) · [Check](../reviews/stability/review.md)

**A second commutation test.** Keep product two at its minimum and let $P_j$ run through all distinct eigenspace projectors of $H_2$, including the kernel if present. Then
$$
                  D_1\ge\sum_j\|P_j C_1\|_*-\|C_1\|_F^2 .           \tag{2}
$$
This value is attainable exactly when the **private** Grams $C_1^\top P_j C_1$ commute pairwise. Indeed the common axes now have to respect these blocks. Equality in each block requires a matching in one common private basis for task one, hence simultaneous diagonalization. Conversely, in such a basis the projected columns are orthogonal in each block. Align them and use the same lift. If the test fails the gap is positive by compactness of the outer axes. [Proof](../reviews/all-ranks/spectral-endpoint.md) · [Check](../reviews/rank-endpoint/review.md)

For example, $A=I_3$, $C_2=\operatorname{diag}(1,1/2,1/4)$ and $C_1=(1,0,-1)^\top/4$ pass the private test and fail the joint test. The exact first loss at $B=N_2$ is $3/8$. Its individual minimum is $\sqrt{2}/4-1/8$.

## 3. A quantitative price in every dimension

Set $\beta=\sqrt2-1$, $l_i=\lambda_{\min}(H_i)$ and $\Delta_i=s_i^2-l_i$ on the **full** output space. With $K\ne0$ all four factors $s_i,\Delta_i$ are positive.

**Theorem 2.** Every allowed pair, including conditional mixtures, obeys
$$
            \boxed{\ s_1\Delta_2 E_1+s_2\Delta_1 E_2
                            \ \ge\ \beta\|K\|_* .\ }                \tag{3}
$$
Both this constant and the corresponding Frobenius constant $2-\sqrt2$ are optimal. For $K\ne0$ at $B\ge N_2$ subtract $s_2\Delta_1(B-N_2)$ from the right side, take the positive part and divide by $s_1\Delta_2$ to lower-bound the first excess.

**Proof.** Write $\mathcal O$ for deletion of the diagonal. For a unit column $x$ with $u=\|x\|_1$,
$$
 \|\mathcal O(xx^\top)\|_*
 \ \le\ \min(u^2-1,u^2/2,2)\ \le\ (1+\sqrt2)(u-1).
$$
The first and third bounds follow by the entrywise and triangle inequalities. The matrix has trace zero and is nonpositive on $x^\perp$. If nonzero, its trace norm is twice its unique positive eigenvalue $\lambda$. The eigenvector equation gives $1=\sum x_j^2/(\lambda+x_j^2)\le u/(2\sqrt\lambda)$. This gives the middle bound. Use the three expressions on the successive intervals cut by $\sqrt2$ and $2$.

Rescale and sum over columns of $T_i$. Each length is at most $s_i$, and their sum dominates the nuclear norm. For $J_i=LH_iL^\top$ this yields
$$
                \beta\|\mathcal O(J_i)\|_*\le s_i E_i .
$$
Commuting with a symmetric matrix of spectral width $\Delta$ increases trace norm by at most a factor $\Delta$, by subtracting the spectral midpoint times identity first. Expand $[J_1,J_2]=[\mathcal O(J_1),J_2]+[\operatorname{diag}J_1,\mathcal O(J_2)]$. Diagonal entries lie in the spectral interval. This proves (3), and taking expectations preserves it. The nonzero singular values of a real skew matrix occur in equal pairs, giving $\|K\|_*\ge\sqrt2\|K\|_F$. [Derivation and sharpness](../axes/stability.md) · [Independent estimates](../reviews/stability/review.md)

### What one mode bit buys

Take $A=I_2$, $C_1=(1,1)^\top/\sqrt2$ and $C_2=e_1$. Each individual loss is zero at its own optimum. Both singular values of $K$ are $1/2$. Aligning either line gives zero on that line and $\beta$ on the other, proving both constants sharp. At a fixed output angle let $x$ be the distance of line two to its nearest coordinate axis. Line one is at distance $\pi/4-x$. Put $f(x)=\cos x+\sin x-1$ on $[0,\pi/4]$. Equation (1) and the identity lift give exactly
$$
                 (D_1,D_2)=(f(\pi/4-x),f(x))
$$
on the deterministic frontier. For $0\le B\le\beta$ choose $x=f^{-1}(B)$. For $B\ge\beta$ align line one. The equal-loss optimum with fixed axes is $f(\pi/8)\simeq0.30656$. Choosing the two endpoints equally often gives $\beta/2\simeq0.20711$ on each with a mode bit, and (3) proves optimality. That is 16 scalar bits versus 17 total bits under the supplied-basis convention. The mixture can exceed a budget in an individual mode.

### Exactly when (3) is tight

**Contact theorem.** For $K\ne0$, there exists a policy reaching the supporting line (3) if and only if

1. at least one full output Gram is singular, and
2. every nonzero singular value of $K$ equals $\Delta_1\Delta_2/2$.

When both tests pass put $p=\operatorname{rank}(K)/2$. In first, second order the deterministic contacts, including all limits, are exactly
$$
         (E_1,E_2)=\beta(j s_1,(p-j)s_2),\qquad j=0,\ldots,p.
$$
If $l_1>0$ keep only $j=0$. If $l_2>0$ keep only $j=p$. The conditional contacts form their convex hull. In particular if both Grams are singular and the spectral test passes, **every** budget $B\ge N_2$ has conditional optimum
$$
                N_1+s_1\big(p\beta-(B-N_2)/s_2\big)_+ .
$$
A fixed basis incurs a strict premium between successive knots of the declining segment.

**Why.** In the proof of (3) equality forces orthogonal nonzero columns within each task. Equality in the column estimate leaves only coordinate vectors and columns tilted equally across two coordinates. Each tilted column must have length $s_i$. Its coordinate pair cannot intersect a second such pair within the task, since one shared coordinate breaks orthogonality and two would cancel the off-diagonal contributions. Equality in the commutator bound, expanded in each order, forces the other Gram to have its two extreme eigenvalues on those coordinates. This gives disjoint planes with the specified singular values of $K$.

Conversely normalize both spectral intervals to $[-1,1]$. On $\operatorname{im}K$ the commutator of the resulting symmetric contractions has norm two on every unit vector by the spectral test and skew symmetry. Equality in the triangle inequality makes them anticommuting involutions on that invariant space. One exchanges the two eigenspaces of the other. A basis paired by this exchange gives $p$ planes with preferred axes $45^\circ$ apart and a commuting complement. Align one task on each plane, tilting only a task with zero least eigenvalue. The lift of Theorem 1 applies. Compactness of the **outer** axes in the lower bound rules out further limiting contacts even if the inner changes diverge. [Complete proof and exact examples](../axes/commutator/README.md) · [Check](../reviews/commutator/review.md)

For a boundary case take $A=I_2$, $C_1=(3,4)^\top/5$ and $C_2=\operatorname{diag}(1,1/2)$. The first Gram is singular. The commutator singular values are $9/25$, short of $3/8$. At the second floor (2) gives first excess $2/5$, strictly above the prediction $24\beta/25$ from (3).

### How close to commutation is enough?

Write $r=\operatorname{rank}[C_1\ C_2]$, $q_i=\operatorname{rank}C_i$ and $\epsilon=\|K\|_F$. For fixed $r$, both excesses can simultaneously be made

* $O_r(\epsilon^{1/4})$ always,
* $O_r(\sqrt\epsilon/a)$ if each positive singular value is at least $a>0$,
* zero on task two and $O_r(\epsilon/(ag))$ on task one when its positive singular values are at least $a$ and the distinct eigenvalues of the second Gram on the joint image have minimum spacing $g>0$.

All three powers are sharp, already at rank two. To see the upper bounds, work on the joint image. In any common basis let $J_i$ now denote the restricted Grams. The [private alignment estimate](../axes/stability.md#constructive-converse-including-deficient-private-rank) constructs
$$
                  E_i\le\sqrt{2(r-1)q_i}\,\|\mathcal O(\sqrt{J_i})\|_F
$$
for $r\ge1$. Retain the largest $q_i$ diagonal entries of $\sqrt{J_i}$. The squared sum discarded is at most the squared off-diagonal norm by best rank-$q_i$ approximation of its diagonal. A right orthogonal Procrustes fit to the retained entries in distinct columns costs at most the resulting Frobenius distance, since the optimum cross term is a nuclear norm dominating the diagonal cross term. The sum on these matched positions is at most $\|C_i\|_*$. Bound the other $(r-1)q_i$ active entries by Cauchy–Schwarz and apply the lift.

Split the sorted spectrum of the first Gram at gaps greater than $t$ and diagonalize the second within each block. The respective off-diagonal Gram norms are at most $\sqrt r(r-1)t$ and $\epsilon/t$. The first bound uses the block diameters. The second follows because cross-block entries are multiplied by gaps larger than $t$ in the commutator. Taking square roots costs at most $r^{1/4}\|\mathcal O(J_i)\|_F^{1/2}$ in off-diagonal norm by comparing the spectral bases of $J_i$ and its diagonal. With the singular floor use $\|\mathcal O(J_i)\|_F/a$ instead, by comparing commutators with coordinate projections. For $\epsilon>0$ choose $t=\sqrt\epsilon$. At zero use Theorem 1. For the last claim diagonalize the second Gram first, keeping ties together. A scalar restriction gives commutation outright.

For sharpness scale the unit lines $(1,1)^\top/\sqrt2$ and $e_1$ by $d$ on both products, giving $\epsilon=d^4/\sqrt2$ and forced total excess at least $\beta d$. Alternatively take Grams $I/2+dH_i$ using the example's unit projectors, $0<d\le1/2$. Then $\epsilon=d^2/\sqrt2$ and (3) again forces at least $\beta d$ in total. Finally bring the two unit lines to angle zero. Their spectral gaps stay one and (3) is linear in $\epsilon$. These bounds control the approach to the floors. They need no assumption about the condition number of either original factor.

## 4. Every ceiling at the supplied width

Geometry gives a lower bound for any orientation. The obstacle to making it exact is that a single weight draw has to work with **all** private columns. Lower bounds on integer outputs alone do not specify a joint law on the factors.

In one orthonormal basis for the joint image take thin $r\times q_i$ factors $Z_i$ of the restricted Grams, $Z_iZ_i^\top=H_i|_{\operatorname{im}[C_1\ C_2]}$ in that basis. For common and private frames $P,Q_i$ with orthonormal columns, of sizes $p\times r,w_i\times q_i$, define
$$
      F_i(P,Q_i)=\|P Z_i Q_i^\top\|_{1,e}-\|C_i\|_F^2 .
$$

**Theorem 3.** For $B\ge N_2$ and deterministic axes the attained optimum is
$$
        \boxed{D_1^*(B)=\min_{P,Q_1,Q_2}\{ F_1(P,Q_1):F_2(P,Q_2)\le B\}}      \tag{4}
$$
in each of the following regimes.

| Hypothesis | Common rows $p$ | Private rows $w_i$ |
|---|---:|---:|
| $r\le4$ | $\min(m,d(r))$ | $\min(n_i,d(q_i))$ |
| $m\le r+1$ | $m$ | $n_i$ |
| $A$ has full row rank | $m$ | $n_i$ |

Here $d(0),\ldots,d(4)=0,1,2,3,5$. Empty frames implement zero products. The second and third regimes allow arbitrary ranks. At ambient sizes (4) is a lower bound without any of the hypotheses. More [sufficient width tests](../axes/finite-width.md#data-and-precheck) and [structured lifts](../axes/network-width/README.md) apply.

**Converse.** At ambient sizes these frames are precisely the possible embeddings by the outer axes. Equation (1) applies to each. The rank-four result needs one further fact. Any Euclidean isometry of a four-space into more than five coordinates can be replaced by one into five that weakly decreases the 1-norm of **every** vector. For dimensions at most three one can compress to the dimension itself. Apply this first to the private spaces by transposing, then to all common output columns together. Neither objective increases. The feasible sets in (4) are compact and nonempty by alignment of the second task.

Here is the key step of the [four-space proof](../axes/five-axes/reflection.md). Among any six rows find a unit dependency $u$ satisfying $\|u\|_1-2\|u\|_\infty\le1$. For $u_j=\|u\|_\infty$ after signing, reflection perpendicular to $u+e_j$ sends every image vector $z$ to $z-z_j(u+e_j)/(1+u_j)$. This deletes $j$ without increasing the absolute sum. Finding the right dependency matters. In a two-dimensional space of dependencies, test directions perpendicular to its six coordinate functionals. Ordering those functionals by angle, the determinant identity on the lighter alternating triple reduces existence to $4\sum_{\rm cyc}\sin^2 A\sin^2 B\le(\sin A+\sin B+\sin C)^2$ for the three gaps summing to $\pi$. [Independent proof and boundary](../reviews/five-axes/review.md)

**Attainment.** At full row rank choose $X$ to be a rectangular identity. For $p=r$ one can also use the original partial identity after extending through $\operatorname{im}A$. For $p=r+1$ choose **any** minimizing orientation. Omit a row at a largest component in magnitude of its normal. Up to permutation the joint target on those rows has a factorization
$$
     [T_1\ T_2]=
       \begin{pmatrix}I_r\\x^\top\end{pmatrix}Y_0,\qquad
     |x_j|\le1,\qquad \|y\|_2^2+(x^\top y)^2\le1
$$
for each column $y$ of $Y_0$. The last inequality uses the individual product norms. The [coupling lemma](../axes/hyperplane/cuts.md) makes every entry of the decoded product round adjacently, including the omitted row. Thus every entry achieves (1).

To see what the lemma must provide, let $a_j=|x_j|$. Draw the shared active bits $W_j$ so that for every index set $J$
$$
 \Pr(\exists j\in J:W_j=1)=\sqrt{u/(1+u)},\qquad
                 u=\sum_{j\in J}\frac{a_j^2}{1-a_j^2}.
$$
A unit bit is always active. Restore signs after sampling. The no-hit function has alternating derivatives, so subset inversion gives nonnegative masses. For each column put indices on opposite sides by the sign of $x_jy_j$. Add an always active compensating bit selected with mean $|x^\top y|$ on the opposite side of the sum. Choose private bits with marginals $|y_j|$ so the two active selected counts agree in every state including compensation. After removing the compensator the output has exactly the required sign and mean and magnitude at most one. Feasibility is a bounded circulation. Its cut estimates use the squared-length condition above. [Cut proof](../axes/hyperplane/cuts.md#bounding-the-required-cut) · [Exact implementation](../axes/hyperplane/law.py) · [Cut audit](../reviews/hyperplane-cuts/review.md)

Write $a=\operatorname{rank}A$ and $c=\operatorname{rank}[B_1\ B_2]$. To lift this core at the supplied $k$, add $a-r$ orthonormal image complements with zero input, and $c-r$ orthonormal row complements with zero weight. They fit since $c-r\le k-a$. Complete with zeros. The new factors have the same product, weight image and concatenated input row space as the prescribed oriented pair. Mapping one input image to the other by matching preimages, extending across the weight kernels and then lifting a complementary basis gives a single invertible inner change. The complements round against zeros. [Lift](../axes/hyperplane/README.md#why-a-single-extra-row-suffices) · [Decoder audit](../reviews/hyperplane-decode/review.md)

The proof leaves a continuous optimization. At rank four there are at most 60 real frame entries. With algebraic data one can impose the sign cases, orthogonality, feasibility and nonexistence of a cheaper tuple by real quantifier elimination. This is an exact specification with a witness and a matching lower bound. The core sampler may enumerate $2^r$ weight states and solve a circulation per column. The rank-four reduction uses at most 16 states for its extra row and at most ten active private columns. Input processing, orthogonal completions, gauge design and dense transforms are additional work. The [reference sampler](../axes/hyperplane/law.py) takes rational data through `rounds`. Its internal `states` helper expects fractions.

### Why retaining the extra axis matters

Let $D$ have the ten columns $e_i-e_j$, $1\le i<j\le5$, and set
$$
 C_1=\binom{I_{10}/2}{D/128},\qquad
 C_2=\binom{\operatorname{diag}(1,\ldots,10)/16}{0_{5\times10}} .
$$
Choose $A$ to be an orthonormal basis of their 14-dimensional joint image in 15 rows and $B_i=A^\top C_i$. This costs 980 scalar bits. At $B=N_2=495/256$ the attained optimum is $10875/4096$. Forcing the joint image into 14 coordinate axes costs **at least another $1/2560$** even with freely rotated private coordinates. The distinct second singular values pin ten axes. In the complement the ten edges cost 20 in the original five coordinates and at least 20.05 on four orthonormal coordinates. The upper identity block prevents private mixing from buying back that increase. [Obstruction](../axes/two-product-obstruction.md) · [Exact endpoint](../axes/simplex-price.md) · [Width-14 construction](../axes/hyperplane/README.md#the-width-14-instance)

Equation (4) now applies at every budget at this width. It does not give numerical minimizing axes in the interior. Five coordinates are necessary in the four-space **all-vector** contraction problem. The smallest joint rank at which two freely rotated products actually need more axes than rank remains open here.

## 5. When the price can be read from angles

For intuition return to single lines. Their distance modulo a coordinate swap is the folded angle $p=\min(\alpha,\pi/2-\alpha)$ for ordinary angle $\alpha\in[0,\pi/2]$. Each side pays its singular amplitude times $f$ of its share of $p$. In [joint rank two](../../tc-overnight/shared/theory/nuclear-axes.md#exact-budget-law-when-the-products-together-have-rank-at-most-two) the same shortest-arc rule works even with two nonzero singular values per task, with a different explicit cost function. The following two results concern higher ranks.

**Flat spectra, deterministic axes.** If $H_i=s_i^2 P_i$ for $s_i>0$ and nonzero orthogonal projections $P_i$, take the positive folded principal angles $p_j$ between their ranges. For $B\ge N_2$, minimize
$$
            N_1+s_1\sum_j f(p_j-x_j)
 \quad\text{over}\quad 0\le x_j\le p_j,\qquad
                      s_2\sum_j f(x_j)\le B-N_2 .                   \tag{5}
$$
An optimum gives whole planes to one side or the other with at most one split. Indeed the summands are concave in $f(x_j)$. The substantial converse is that mixing output coordinates across planes cannot do better. It uses disjoint coordinate-pair approximations and transport of folded angles. Each allocation is realized by the plane rotations, private singular columns and partial identity lift. [Allocation theorem](../../tc-overnight/shared/theory/deterministic-planes.md) · [Audit](../../tc-overnight/reviews/planes/review.md)

**Unequal amplitudes, conditional mixtures.** Suppose each pair of singular lines spans a plane orthogonal to all the other pairs, with no remaining active directions. Let $a_j,b_j$ be their positive singular amplitudes and $w_j=f(p_j)$. For two planes with arbitrary acute ordinary angles the exact minimum is a polygon. Start at $(E_2,E_1)=(0,\sum a_j w_j)$, then add $(b_j w_j,-a_j w_j)$ in decreasing order of $a_j/b_j$. Interpolate neighboring vertices with a mode bit and continue at first excess zero. The lower bound for every $\lambda\ge0$ is
$$
               E_1+\lambda E_2\ \ge\ \sum_j\min(a_j,\lambda b_j) w_j .
$$
One proof integrates the cost of the two spaces of singular values above each level, with the second list multiplied by $\lambda$. For two positive folds deterministic contact on the declining polygon is possible exactly at the costs of whole-plane assignments in switch order, with ties arbitrary. [Two-plane argument](../axes/superlevels/README.md) · [Check](../reviews/two-plane-support/review.md)

The polygon and whole-plane contact rule also hold for arbitrarily many such planes if all angle cosines are in $[1/5,3/5]$ and successive distinct ratios differ by a factor of at least seven, or in $[1/10,71/100]$ with factor thirteen. At a common ratio require identical amplitudes on each side and identical ordinary angle. These are sufficient conditions from a [row bound](../axes/ratio-support/README.md), [sharpening](../reviews/ratio-support/review.md#smaller-ratios-when-both-angles-are-bounded) and [separate check](../reviews/ratio-local/review.md). Sharp thresholds for that local proof need not be necessary for the polygon. General amplitudes and angles in higher rank and simple deterministic formulas between the unequal-amplitude contacts remain [open](../plans/weighted-planes.md).

## 6. Changing the coding contract

**Pricing the axes.** Let $A$ be public of rank $a$. Consider every commuting pair with a fixed joint list of Gram eigenvalue pairs on $\operatorname{im}A$, with multiplicities $h_j$ including joint zeros. Allow every common eigenbasis there and every private orientation. Choose a deterministic mode from a public table of $L,R_1,R_2$ before rounding. The inner $G$ may depend on both observed inputs and need not be transmitted. With $M$ entries the fixed-length index costs $\lceil\log_2 M\rceil$ bits. To guarantee both losses within $\eta$ of their respective floors uniformly, the least additional fixed number of bits is
$$
 \left[H(a)-\sum_j H(h_j)+\sum_i\{H(n_i)-H(n_i-q_i)\}\right]
                          \log_2(1/\eta)+O(1),\quad H(d)=d(d-1)/2 .
$$
The dimensions and spectral list are fixed as $\eta\downarrow0$. The coefficient is the dimension of the orbit. A net gives the upper bound. For the lower bound, entries of a dual contraction above $1/\sqrt2$ in magnitude form a matching. Excess $\eta$ puts the product within $O(\eta)$ of finitely many placements of the fixed singular list in a mode's axes. Each mode can cover only that much of the orbit. [Proof](../axes/paid.md) · [Audit](../reviews/paid/review.md) · [Finite menus on lines](../axes/paid-plane.md)

**Averaging the products across modes.** Instead require only $\mathbb E[L^\top UV_iR_i]=C_i$ over the whole policy, retaining the scalar laws within each mode. Both nuclear lower bounds survive. Equality requires $(H_1^{1/2},H_2^{1/2})$ to be an average of pairs of commuting orthogonal projections. This follows because equality forces each decoded integer matrix to be a signed partial permutation agreeing with the oriented polar factor on every occupied entry. The two projections onto its occupied rows, restored by the same output rotation, commute in each draw. [Projection theorem](../axes/averaged.md) · [Audit](../reviews/average-floor/review.md)

Under the [sufficient width test (W4)](../axes/averaged-width.md#a-check-on-the-original-factors) this condition is exact with at most $m(m+1)+1$ supplied modes, charging the rounded-up base-two logarithm of their number in addition to the scalar fields. In fact, if $s_i\le1/4$, two supplied modes attain both floors at the original width, even for noncommuting Grams. On the other hand there are two-row examples passing the projection test where dependence between the input blocks forces arbitrarily large width. Thus even this change to the mean constraint can change what information is sufficient. [Width obstruction and lift](../axes/averaged-width.md) · [All-budget optimization with enough width](../axes/averaged-prices.md)

## 7. A clipped weight used twice

The trained example uses a different, fully priced grid. A frozen Qwen2.5-0.5B projection with input dimension $d$ serves two 32-column banks of validation activations. Targets use the stored BF16 weights and BF16 inputs. With identity transforms, round a weight row to codes $-7,\ldots,7$ at its maximum magnitude divided by seven or $7/8$ of that scale. Round an activation column to $-127,\ldots,127$ at its maximum magnitude divided by 127. Use positive binary16 scales with range clamping, one for zero rows or columns, nearest-even ties and endpoint saturation. Charge $4d+16$ bits per weight row and $8d+16$ per input column. The stored scale suffices for decoding. [Registered protocol](../../tc-overnight/plans/shared.md)

When a tile of 64 outputs shares the clipping rule, its two cost pairs add independently to those of other tiles. Keep the nondominated prefix costs with witnesses. Every discarded prefix has a no-worse replacement for every suffix, proving the exact staircase by induction. At a given budget use the last affordable point, or certify infeasibility below the first. Counting at most 16 tiles gives a precheck against the registered search limits. **120 of 168** projections qualify. The wide feed-forward expansions fail the check, yet all 168 tiled curves completed. On 37 projections a weighted sum alone misses at least one deterministic optimum. [Census and accounting](../../tc-overnight/reports/shared.md)

For per-row choices 161 of 168 searches completed initially. A [post-review run](../frontier/README.md) with a different merge order on the archived cost tables completed the other seven, yielding 784,791 additional points. These are separate runs with separate work charges. The original census measured 24.682 s for capture and 45.045 s for table construction within its logged intervals. The additional row runs took 40.081 s from archived inputs including receipt checks. The orders and scopes of the runs differ. We did not measure downstream quality or inference speed.

A different [96-bank comparison](../../tc-overnight/reports/fusion.md) uses fixed W4 tile menus and offers each A8 batch divisors 127 and 128, subject to joint nearest selection among frozen arrays after an unrestricted invertible inner transform. Only matching divisor choices are reachable on the first query/key/value bank. Requiring consumers to share both the activation pair and that transform per bank reduces the fixed fields from 195,271,680 to 191,133,696 bytes. Against separate per-projection choices this raises optimized first error by between 20.96446 and 178.76635 over the common budget domain, rounded. These are [deterministic extrema](../frontier/README.md#global-penalty-and-work) for sums of isolated squared errors, with different payloads.

## What remains

The exact tests use the geometry of **both** tasks. For the conditional ternary model, a next decisive question is whether (4) holds for all pairs at the minimal inner width. A failure of a particular pivot choice would still leave other gauges and orientations to check. For the published problem, overload, arbitrary biased and vector encoders, the rate paid for descriptions and the law of the inputs can all change the optimization. The results above establish model-specific converses and matching cases. They leave the [full criterion](../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open.
