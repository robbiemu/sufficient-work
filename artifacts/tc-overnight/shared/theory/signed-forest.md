# Signed posterior products on a routing forest

Two products can reuse a stored weight word while drawing requests from different message banks. Consider banks that overlap in a reference column and can branch without closing a cycle. For [the forest routing test](forest.md#precheck) with locally factored frequencies, **all signs and zero columns are allowed** in the following answer.

* Above the second loss floor, a single spectral price always gives the first **infimum**. An extra test decides attainment. There can be a single missing optimum in the middle of a straight segment.
* At the floor itself there may be no code, an unattained infimum, or an attained minimum strictly above the right limit. A tree calculation gives the value and which case holds.
* Each feasible case gives finite real books or a sequence of such books respecting the requested budget at every step. An unattained value excludes any attaining construction in this model.

These statements use fixed transmitted indices and one set of public real reconstruction words, freely designed for each budget. They extend [the positive-mean theorem](forest.md) and its [signed boundary example](../../reviews/forest/review.md#independent-checks-and-boundaries). The proof uses the [two-task rank calculation](source-rank.md#a-spectral-answer-with-independent-indices) and the forest assembly. It is a result about vector quantization with factor reuse under a particular information constraint, within [the broader question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Inputs and theorem

Use the [product decoder](source-rank.md#decoder-and-information-constraint). For $m,k,n_t\ge1$, the targets are $C_t^{\rm src}=XY_t$ with shapes $m\times k$ and $k\times n_t$ for the factors, $t=1,2$. A row index $i$ selects a shared $m\times k$ word $U_i$. The task's private index $j$ selects a $k\times n_t$ word $V_{tj}$. Decode by $U_i V_{tj}$ alone. The joint law including the index rule is fixed independently of the reconstruction words. Charge $\lceil\log_2 p\rceil+\lceil\log_2 q_1\rceil+\lceil\log_2 q_2\rceil$ bits per draw for fields of sizes $p,q_1,q_2$. The public books contain $pmk+k(q_1n_1+q_2n_2)$ real entries. The reconstruction grids consist of these finite lists of real matrices. Use identity transforms and no clipping. Preprocessing already fixed in the routing can be included. There is no sample-specific side information, amplitude bound, finite precision condition or nearest-word restriction.

A slot $c=(t,j,h)$ is column $h$ of a private word. Its vector is $v_c$. Use every incidence $i,c$ of positive pair mass $w_{ic}=\Pr(I=i,J_t=j)$, counting the full mass on each column. Denote the conditional mean target column by $Q_{ic}$. For the expected squared Frobenius loss $D_t$, centering gives
$$
 D_t=R_t+\sum_{i,c\ {\rm of}\ t}w_{ic}\|U_i v_c-Q_{ic}\|^2,\qquad
 T_t=\mathbb E\|C_t^{\rm src}\|_F^2=R_t+\sum_{i,c\ {\rm of}\ t}w_{ic}\|Q_{ic}\|^2<\infty .
$$
Here $R_t$ is the summed conditional variance. Discard unused indices. Let $N_i$ be the slots seen by row $i$.

1. Group rows with $|N_i|>k$ and identical neighborhoods into a large class $S$, also denoting the neighborhood by $S$. Require the bipartite graph of distinct large classes and slots to be a forest, including isolated slots.
2. Each small row, with $|N_i|\le k$, meets each component in at most one slot.
3. In each large class assume $w_{ic}=\alpha_i\beta_c>0$ with the factors local to that class. The same slot may carry different factors elsewhere.

For a class $S$ stack the vectors $\sqrt{w_{ic}}Q_{ic}$ over its rows to get $f_{Sc}$ of length $r_S$. Put
$$
 H_{St}=\sum_{c\in S\ {\rm of}\ t}f_{Sc}f_{Sc}^{\top},\qquad
 d_S=\min(k,r_S),\qquad
 s_c=\sum_{i\ {\rm small}\,:\,c\in N_i}w_{ic}\|Q_{ic}\|^2 .
$$
Write $K_d(H)$ for the sum of the top $d$ eigenvalues, including $K_0=0$. Define
$$
 s_t^{\rm tot}=\sum_{c\ {\rm of}\ t}s_c,\quad C_t=T_t-s_t^{\rm tot},\quad
 M_{St}=K_{d_S}(H_{St}),\quad b_t=C_t-\sum_S M_{St}.
$$

Let $F(B)=\inf\{D_1:D_2\le B\}$ with the empty infimum $+\infty$. The following rules give the answer.

1. $B<b_2$ is infeasible. At $B=b_2$ use the [floor calculation](#the-floor-calculation).
2. Every $B>b_2$ is feasible. With $r=C_2-B$,
$$
 \boxed{F(B)=C_1-\inf_{\lambda\ge0}
 \left\{\sum_S K_{d_S}(H_{S1}+\lambda H_{S2})-\lambda r\right\}.} \tag{1}
$$
3. For $B>b_2$ and $F(B)=b_1$, compute the floor calculation again with the tasks exchanged. If $D_1=b_1$ is impossible, the infimum is unattained. Otherwise let $J$ be the infimum of $D_2$ at that floor. Attainment holds exactly for $B>J$, or $B=J$ with an attaining floor code. This includes the case where the best first loss leaves room to perturb second predictions.
4. For $B>b_2$ and $F(B)>b_1$, take any minimizing price in (1). It is finite and positive. Use the [positive-price test](#positive-price-attainment) below.

The right limit of (1) as $B\downarrow b_2$ is the independent spectral answer at $b_2$, even when the actual floor calculation differs. Empty sums are zero. If all rows are small the answer is simply $R_1$ attained for $B\ge R_2$.

## Local predictions, zeros and a lower bound

Scale the output blocks of a large class by $\sqrt{\alpha_i}$ and its private columns by $\sqrt{\beta_c}$. For a candidate scaled prediction column $y_{Sc}$ inside a subspace with projector $P_S$, its contribution to the gain $T_t-D_t$ is
$$
 \|f_{Sc}\|^2-\|f_{Sc}-y_{Sc}\|^2
 =\|P_S f_{Sc}\|^2-\|P_S f_{Sc}-y_{Sc}\|^2 . \tag{2}
$$
Call a slot **active** if $v_c\ne0$. Its zero status is common to all its incidences and is a property of the public books, with no extra transmitted field. Inactive slots have zero predictions. Each large class has two possible modes.

* **Kernel.** Take a subspace of dimension $d=\min(k-1,r_S)$. Any active column can have any prediction in it, including zero.
* **Injective.** Available if $r_S\ge k$. Take dimension $d=k$. Every active prediction must be nonzero in the stacked coordinates.

These modes cover every code. Use the rank of the stacked scaled shared word to distinguish injectivity, extending its range to the indicated dimension if necessary. Conversely use an orthonormal basis of the subspace as the scaled shared word, padding with zero columns to width $k$. Use the prediction coordinates as private vectors, with an extra nonzero kernel coordinate if an active column would be zero in kernel mode. Undo both positive scalings. A zero in a single output block of a nonzero stack creates no obstruction.

**Assembly.** Given consistent bits, the local books combine. Traverse each incidence tree from a root. A newly reached class needs to match one previously assigned slot. Two zero vectors match already. For two nonzero vectors choose an invertible linear map sending the new one to the old one. Apply it to all the class's private vectors and its inverse on the right to all its shared words. Isolated slots get zero or an arbitrary nonzero vector according to their bits.

For each small row, its active private vectors come from different components. One further invertible change per component can make them independent simultaneously for all small rows. Indeed for one row some choices send its selected vectors to distinct leading basis vectors, so the corresponding leading minor is a nonzero polynomial. The product of those minors and the determinants of all changes is a nonzero polynomial, hence nonzero somewhere. Use the inverse changes on the corresponding shared words. Interpolate the active targets at each small row by a left inverse, gaining $s_c$ over those rows for every active slot. Inactive slots contribute zero gain. This argument permits arbitrarily many small rows to intersect.

**Relaxation.** Allow every small target to be exact and use independent projectors of ranks $d_S$ with no zero restrictions. By (2), extending each scaled range to dimension $d_S$, the task gains beyond the small rows are bounded by $g_t=\sum_S\operatorname{tr}(P_S H_{St})$. Thus the relaxed second floor is $b_2$. To maximize $g_1$ with $g_2\ge r$, one may relax each projector to $0\preceq P_S\preceq I$ of trace $d_S$. For $r\le\sum_S M_{S2}$ the resulting nonempty compact convex feasible set has an extreme maximizer. Any block with a fractional eigenvalue has at least two by integer trace. Symmetric perturbations on their span have dimension at least three. Some nonzero one preserves both the block trace and total second gain, and small multiples in either direction preserve feasibility. This rules out fractional blocks at an extreme point.

The relaxed optimal gain is concave and nonincreasing in $r$ up to $\sum_S M_{S2}$. At interior $r$ a supporting slope $-\lambda$ gives (1) for the relaxation by separately maximizing the priced traces. At the upper endpoint compactness and monotonicity give continuity from below by taking limits of maximizers. Evaluating the interior supporting prices at the endpoint only lowers those upper bounds on gain, giving the same limit. At $\lambda=0$ the upper gain bound is $\sum_S M_{S1}$, proving the price distinction in the theorem.

**Construct the relaxed optimum.** For a minimizing price, keep all maximizing subspaces in each class, as described by the face operations below. Every optimal projector tuple must maximize those priced traces. At zero price take the largest second gain on these faces, which is at least $r$. At positive price the second gain must equal $r$. To interpolate it, choose minimum and maximum trace planes in each available eigenspace using one eigenbasis of the compressed second Gram. Keep common directions. Pair each remaining minimum direction $x$ with a distinct remaining maximum direction $y$ and use $\sqrt{1-t}\,x+\sqrt t\,y$. The planes stay orthogonal to the fixed part and each trace varies linearly between its extrema. Use the same fraction $t\in[0,1]$ in all classes. A constant total needs no interpolation.

**Approach inside the budget.** For $B>b_2$ solve the relaxation at $B_n=B-(B-b_2)/n$, $n\ge2$. Project every target. Set all slots active. In each injective class replace each zero projected column by an arbitrarily small nonzero vector in its subspace. The extra squared losses are exactly the squared perturbation norms by (2). Keep their sum smaller than both $B-B_n$ and $1/n$. Use kernel mode where $r_S<k$, then assemble. This proves feasibility and (1) by interior continuity. The reversed-floor rule follows directly by testing whether $D_1=b_1$ can be achieved under the actual second allowance. If $B>J$, a sufficiently late member of a reversed approaching sequence suffices.

## The floor calculation

A **face** here is a family of subspaces
$$
                L\oplus W,\qquad W\subseteq E,\quad \dim W=\ell,\quad E\perp L .
$$
The fixed part $L$ and the available space $E$ may be zero. Require $0\le\ell\le\dim E$. Write $P$ for the projector onto $L\oplus W$. Three elementary operations suffice.

* To maximize $\operatorname{tr}(PH)$ within a face, add the fixed trace to $K_\ell$ of $H$ compressed to $E$. Keep as a new face all maximizers. Move the eigenspaces strictly above the cutoff into $L$, and choose the remaining dimensions in its tied eigenspace. This follows by diagonalizing the compression. The diagonal entries of a projector lie in $[0,1]$ and sum to the rank. Equality in the top eigenvalue sum forces inclusion above and exclusion below the cutoff. A zero choice requires no eigensolve. Minimize by negating $H$.
* To require $Pf=0$, reject if $f$ has a component in $L$. Otherwise replace $E$ by $E\cap f^\perp$, rejecting insufficient dimension.
* To require $Pf\ne0$, test if it is possible individually. This requires a component in $L$, or $\ell>0$ and a component in $E$. **All finitely many individually possible nonzeros hold together on a dense subset of the face.** In coordinates in $E$, take a full-column-rank frame $Z$ for $W$. For each remaining nonzero request with component $v\ne0$ in $E$, $\|v^\top Z\|^2$ is a nonzero polynomial. Multiply them and $\det(Z^\top Z)$. The nonvanishing set is dense, since a nonzero polynomial cannot vanish on an open box. Its frames give the claim by continuity of the projector. To approach any desired frame, move a small distance along the line to one such good frame, avoiding finitely many roots. Singleton choices are covered directly.

### Compute the endpoint

At $D_2=b_2$, every small second target must be exact and every class must gain $M_{S2}$. Compute the following local entries for each assignment of the slot bits incident to a class and each available mode.

1. Start with all $d$-planes of that mode. Maximize the trace of $H_{S2}$, using **all** second columns. Reject if the maximum is less than $M_{S2}$. Keep the maximizing face. Impose $P f_{Sc}=0$ for each inactive second slot. In injective mode test possible nonzeros for every active second slot. Reject failures.
2. On the remaining closed face maximize the trace of
$$
       H_{S1}^+=\sum_{c\in S\ {\rm active\ of\ task}\ 1} f_{Sc}f_{Sc}^{\top}.
$$
Record that maximum as first gain. In kernel mode mark it attained. In injective mode mark it attained exactly if, on this new maximizing face, the nonzeros are individually possible for **all active slots of both tasks**.
3. Keep the larger gain over modes, preferring attainment on ties. For each slot add a unary entry. An inactive second slot with $s_c>0$ is impossible. An active first slot adds gain $s_c$. All other allowed unary entries add zero. Each allowed unary gain is attained.

Maximize the sum over consistent bits, again preferring attainment on ties. Combine attainment flags by logical AND when adding gains. If no choice survives, the floor is infeasible. Otherwise the answer is
$$
                    F(b_2)=T_1-\text{best total first gain},
$$
attained exactly when indicated by its flag.

**Proof.** At the second floor each class must gain $M_{S2}$. Since $\operatorname{tr}(P H_{S2})\le M_{S2}$, every squared deficit in (2) must vanish on task two. Thus all second predictions equal $P f_{Sc}$, including the inactive columns. This gives step 1 and its converse by assembly. In step 2 inactive first slots always gain zero. Active first slots can be projected, except that an injective zero must be perturbed. The value recorded is a supremum even if some active second projection vanishes on the first-maximizing face. Approach a maximizer by frames from the dense set in step 1. Keep all second predictions exact projections at every step. Project active first columns, perturbing any prohibited zeros by vectors of norm tending to zero in their subspaces. Assemble these tables. The first gains tend to the recorded value with the second loss **equal** to $b_2$. For exact attainment the active first projections must maximize the trace and all their squared deficits in (2) must vanish too. The simultaneous nonzero test on the smaller face is then necessary and sufficient. Finitely many modes and bit assignments justify taking the largest supremum and the indicated tie rule. The same assembly with a maximizing good frame gives an attaining code.

**Tree computation.** Root each component of the incidence graph. A slot sends to its parent class two entries indexed by its bit, adding its unary entry and all child entries for that bit. A class sends to its parent slot two entries by fixing that bit and maximizing over the remaining bits and modes after adding its child entries. At a root optimize any remaining choices and add the component answers. Impossible entries discard their entire combination. Subtrees are conditionally independent given the shared bit by assembly, proving the recursion. Save maximizing choices for recovery.

In this recursion one can fix all slots with $s_c>0$ active. For first slots this strictly improves any solution with such a slot inactive in the sense of suprema. Switch it on everywhere and approximate its old zero predictions arbitrarily closely within each class. The small rows gain $s_c$ and the second predictions stay fixed. A slot with $s_c=0$ that meets only one class needs no bit search. Leave its projection unconstrained, include it in the appropriate Gram, and choose its bit afterward according to the local prediction. All its small targets are zero. Isolated slots use the unary rule alone.

## Positive-price attainment

There is a shorter feasibility test at a single floor, also useful here. At a minimizing price $\lambda>0$ in (1), put $H_S=H_{S1}+\lambda H_{S2}$. To attain the bound, all small targets must be exact, the large classes must project **both** tasks on maximizing $d_S$-planes of $H_S$, and
$$
                      \sum_S\operatorname{tr}(P_S H_{S2})=r . \tag{3}
$$
Indeed at positive price (2) gives
$$
 D_1+\lambda D_2\ge C_1+\lambda C_2-\sum_S K_{d_S}(H_S).
$$
Every local inequality and the second constraint must be tight for equality in (1). The stated conditions plus assembly are sufficient.

Call a class mandatory if $\operatorname{rank}H_S\ge k$. The joint projections there span dimension $k$ because the top $k$ eigenvalues are positive. Thus the stacked shared word must be injective. At every other class all targets fit exactly with a kernel available, since their joint span has dimension less than $k$. Its second trace is fixed at $\operatorname{tr}H_{S2}$.

### Propagate zeros

Start with each mandatory class's maximizing face. The following test works also on any further face restrictions. Initially ignore (3).

* If a mandatory class kills a slot on its entire remaining face, force the slot inactive globally. Reject if a small row or a class with a kernel needs a nonzero target there. In each incident mandatory class impose the zero by the linear face operation, rejecting any failure.
* Repeat until stable, acting once per newly forced slot. All remaining slots may be active together, by the dense nonzero test within each class.

Every forced zero is necessary by injectivity. After stabilization, every exact choice belongs to the remaining product of closed faces. A dense subset of that product works with all unforced slots active. These facts prove the test when no trace equality remains. In particular, for **feasibility alone at $b_2$**, use $H_S=H_{S2}$, consider only second slots and omit (3). Set all first vectors zero. This tests feasibility without the bit search needed by the endpoint optimization above.

### Impose the one scalar equality

Use propagation first. On the surviving product of faces compute the minimum and maximum of the left side of (3) by the face operations. Reject values outside. At either endpoint restrict every mandatory class to its corresponding extreme face and propagate again. This includes a constant total. The trace is now fixed, so the propagation result is exact.

For a strictly interior total, remove all constant contributions. A variable class contributes a fixed trace plus
$$
              h(W)=\operatorname{tr}(P_W A),
 \qquad A=H_{S2}\ \text{compressed to}\ E,\quad n=\dim E,\quad 0<\ell<n .
$$
To keep every unforced slot active it suffices to avoid $W\perp v$ for finitely many nonzero $v\in E$, namely the relevant projections onto $E$ when the fixed part contributes nothing.

**At least two directions chosen, $\ell\ge2$.** Every strictly interior local trace is possible with all these nonzeros. The good full-rank $n\times\ell$ frames are path connected. For good frames $X,Y$, choose a common intermediate frame $Z$ as follows. For each $v$, require $v^\top Z$ linearly independent of $v^\top X$ and separately of $v^\top Y$. Each is the nonvanishing of a nonzero polynomial, using the sum of squared two-row minors. It keeps the row nonzero on each segment. To keep the segment from $X$ full rank, change ambient coordinates so $X=[I\ 0]^\top$. Write the first $\ell$ rows of the transformed $Z$ as $D$ and the next row as $a^\top$. Require the rows
$$
                    a^\top,\ a^\top D,\ldots,a^\top D^{\ell-1}
$$
to be independent. This determinant polynomial can be nonzero, as seen with distinct diagonal entries and all $a_j=1$. A null vector on the segment at any positive fraction would be a $D$-eigenvector killed by $a^\top$, which is impossible. Apply the same separate test from $Y$. The product polynomial is nonzero, so a common $Z$ exists. Choose $X,Y$ near the extremes by density and use continuity on the two segments. A witness can be found by solving a univariate equation there, using $P_W=Z(Z^\top Z)^{-1}Z^\top$ for a frame at the desired point.

**One direction chosen, $\ell=1$.** An interior trace $u$ asks for a nonzero vector $x$ with
$$
                         x^\top(A-uI)x=0.
$$
The form is indefinite. Diagonalize and rescale its positive and negative coordinates. With their lengths both one, solutions include the product of two unit spheres and the free null coordinates.

If $\operatorname{rank}(A-uI)\ge3$, at least one sphere has positive dimension. No forbidden nonzero linear form vanishes on a relatively open patch of any component of this product. Indeed vary the null coordinates and each positive-dimensional sphere separately. A linear functional constant on an open spherical patch has zero coefficients on that block. At most one fixed sign coordinate remains, and vanishing forces its coefficient zero too. Hence the finite forbidden union can be avoided. Dense rational sphere parametrizations in the rescaled coordinates and a search of rational null coordinates suffice, using the two signs explicitly for a zero-dimensional sphere.

At rank two the cone is the **union of two linear hyperplanes** in $E$, by factoring the difference of two squares. A branch can keep all unforced slots active unless it is itself a forbidden hyperplane, since finitely many proper subspaces cannot cover it. Possible interior exceptions form a finite list. For $n>2$ rank two requires $u$ to be an eigenvalue of $A$. For $n=2$ include the Rayleigh quotient of each forbidden line. A missed trace would put both lines of the cone among the forbidden ones.

**Combine the classes.** If at least two local traces vary, split the strictly interior total among strictly interior local traces, avoiding all the finite lists. Such splits exist. Choosing the same fraction of each interval gives an interior split, and each coordinate can vary on the resulting open slice of the sum hyperplane. Finitely many proper affine sections cannot cover it. The local constructions and the constant classes' dense choices then assemble.

If just one trace varies, its value is prescribed. The only case still requiring a test is $\ell=1$ with the shifted form of rank two. For **each** of the two hyperplanes restrict $E$ to that hyperplane and run zero propagation again. This permits a previously unforced slot to become inactive if all its other occurrences permit it. Every remaining trace is constant on each such restricted product. Accept exactly when one branch passes. This covers all possible codes because the two branches exhaust that level. It also explains why merely checking a dense set of nonzeros can miss the answer at an exact budget.

## Small exact examples

Use $k=2,m=3,n_1=n_2=1$, output basis $e_0,e_1,e_2$, and private basis $u,v$. Give each task uniform conditional word probabilities on each row, independently conditional on that row. The following examples specify deterministic targets with $R_t=0$. All can be realized by actual products with local deterministic encoders. Assign distinct positive integer amplitudes $j,l$ within each task's slot list and take private observations $ju,lv$. Only the slot indices are transmitted. For a draw of first and second targets $z_1,z_2$, use $X=[z_1/j,\ z_2/l]$. The possibilities for $X$ in distinct rows are disjoint in the examples below, using $l=1,3,4$ in row order for the three-row example. The shared index identifies the row even though $X$ may vary within it. In the constructions, a slot label also denotes its private reconstruction vector. Take $\delta>0$ small enough for the stated budget.

### A feasible floor with a jump

Take two equiprobable large rows, with $L>0$.

| Row | First slots and targets | Second slots and targets |
|---|---|---|
| $S$ | $a:Le_1$ | $f:2e_0,\ b:e_1,\ c:e_2$ |
| $T$ | $d:e_1,\ g:e_2$ | $b:0$ |

This uses five bits. At $S$, $H_{S2}=\operatorname{diag}(4,1,1)/6$ gives $b_2=1/6$. A floor plane there contains $e_0$ and one line in $\operatorname{span}(e_1,e_2)$.

* If $b$ is inactive, this line must be $e_2$, costing $L^2/2$ on the first task. Use $U_S=[e_0,e_2]$, $U_T=[e_1,e_2]$, and private words $(a,f,b,c,d,g)=(0,2u,0,v,u,v)$.
* If $b$ is active, $U_T$ must have a kernel. The two equally weighted orthogonal first targets there cost at least $1/4$ at rank one. Use $U_S=[e_0,e_1]$, $U_T=[e_1,0]$, and $(a,f,b,c,d,g)=(Lv,2u,v,0,u,v)$.

Thus $F(1/6)=\min(L^2/2,1/4)$ attained, and either bit can win. For every larger budget $F(B)=0$ attained. Take $U_S=[e_0,e_1/\delta]$, $U_T=[e_1,e_2]$, $(a,f,b,c,d,g)=(L\delta v,2u,\delta v,0,u,v)$. This costs $1/6+\delta^2/2$ on task two. Exchanging the tasks gives a zero-price example. The new first infimum is $1/6$ for all nonnegative budgets, attained exactly from $\min(L^2/2,1/4)$ onward.

### Infeasibility and an unattained floor

Keep equal row probabilities. The next two examples each use four bits.

* For **infeasibility** use $S$ with first $a:e_1$ and seconds $b:0,c:e_1,f:e_2$. The other row has first $d:e_2$ and second $b:e_1$. The relaxed floor is zero. Exact $c,f$ force $U_S$ injective, so $b$ must be inactive while the other row needs it active. At any positive budget use $U_S=[e_1,e_2]$, $U_T=[e_2,e_1/\delta]$ and $(a,b,c,f,d)=(u,\delta v,u,v,u)$. The losses are $(0,\delta^2/6)$.
* For **nonattainment at the floor** use $S$ from the jump with $L=1$. Replace $T$ by first $d:e_0$ and second $c:e_2$. At $1/6$ the floor plane needs a nonzero projection of $e_2$ since $c$ is active. Zero first loss would instead require the plane through $e_0,e_1$. For $t>0$, put $N=1+t^2$, $U_S=[e_0,e_1+t e_2]$, $U_T=[e_0,Ne_2/t]$, $(a,f,b,c,d)=(v/N,2u,v/N,tv/N,u)$. The losses are $(t^2/(2N),1/6)$. At a larger budget use the plane through $e_0,e_1$ and predict $\delta e_1$ for $c$ at $S$ by taking $c=\delta v$ and $U_T=[e_0,e_2/\delta]$. All other words use $t=0$ in the nonsingular expressions. The first loss vanishes and the second is $1/6+\delta^2/6$.

### A single missing optimum in the interior

Use six bits. On $S$ of mass $1/2$ take four first slots $f:2e_0$, $a_\pm:e_1\pm e_2$, $g:e_2$ and one second slot $b:e_1/2$. Each small row $T_\pm$ of mass $1/4$ uses first $a_\pm:e_0$ and second $h_\pm:e_1$. This passes both graph tests.

The large Grams are $\operatorname{diag}(4,2,3)/8$ and $\operatorname{diag}(0,1,0)/8$. At price one the maximizing plane contains $e_0$ and a direction $w=xe_1+ye_2$. With $N=x^2+y^2>0$ and $p=x^2/N$, projection gives
$$
                 (D_1,D_2)=((2+p)/8,(1-p)/8)
$$
if the other rows fit. The price bound gives $D_1+D_2\ge3/8$ and the first floor is $1/4$. For $x\ne\pm y$, take
$$
 U_S=[e_0,w],\quad f=2u,\quad a_\pm=(x\pm y)v/N,\quad
 g=yv/N,\quad b=xv/(2N),\quad h_\pm=u,\quad
 U_{T_\pm}=[e_1,Ne_0/(x\pm y)].
$$
Thus $F(B)=\max(1/4,3/8-B)$ for $B\ge0$, attained everywhere except $B=1/16$. At this budget price equality requires $x=\pm y$, so one of the two required active columns projects to zero in the injective class. These are exactly the two branches of the rank-two cone. Take $x=y=1$, replace $a_-$ by $\delta v$ and $U_{T_-}$ by $[e_1,e_0/\delta]$. This keeps the budget exact and adds $\delta^2/4$ to the first loss, proving the infimum there. Removing $T_-$ and giving $T_+$ mass $1/2$ restores attainment at $x=y=1$, now with $a_-$ inactive.

### What a second shared slot breaks

With two bits, $S$ sees first $a:e_1,c:e_2$ and second $b:e_1$. An equally probable small row $T$ sees first $a:e_1$ and second $b:e_2$. It meets one component twice. Perfect local fits with nonzero columns would pass the individual tests. But $U_S$ would be injective and require $a=b$ as private vectors, impossible at $T$. With $a=u+\delta v$, $b=u$, $c=v$, $U_S=[e_1,e_2]$, $U_T=[e_2,(e_1-e_2)/\delta]$, the losses are $(\delta^2/4,0)$. The graph assumption is needed even for this test of attainment.

## Work and reproduction

Charge the posterior statistics, including target products if not already available. For $N_0=\sum_i |N_i|$ the [routing precheck](forest.md#zero-columns-and-costs) takes $O(N_0\log(2+N_0))$ operations plus scalar data access. Forming Grams costs $O(\sum_S r_S^2 |S|)$. A price evaluation uses dense eigenanalysis costing $O(\sum_S r_S^3)$ in ordinary numerical arithmetic. The scalar minimization and exact tie checks are additional. For algebraic inputs the ordered spectra and price objective are semialgebraic, so exact univariate price optimization can also be specified by real quantifier elimination with ordered eigenvalues and orthonormal eigenbases. The face tests above apply after a minimizing price is known.

For a floor calculation let $a_S$ count the slots $c\in S$ with $s_c=0$ and at least two large neighbors. The optimized tree recursion costs
$$
 O\!\left(N_0+\sum_S 2^{a_S}(r_S^3+r_S^2|S|+|S|)\right)
$$
ordinary arithmetic and spectral work, in addition to preprocessing. For one entry process the zero constraints in a batch by taking a nullspace in the tie coordinates, then use at most a constant number of compressed eigensolves. The exponential dependence can matter at a branching class. Feasibility alone at a floor and the positive-price decision use polynomially many linear algebra operations and spectral tests given the price. For example one can rescan every class at most once per forced bit plus a final pass in each propagation. The interior test needs at most two additional branch propagations. These counts give no bit-complexity guarantee.

For construction, charge all frame choices, root solves, changes of basis, interpolations and product checks. Nonzero polynomial choices of degree at most $D$ can be found by testing the grid $\{0,\ldots,D\}$ per variable, by successive univariate interpolation. The grid can be large. For the split of interior gains one may perturb an interior split along a sum-zero direction with no zero coordinates and avoid finitely many parameters. None of these constructions guarantees bounded conditioning or a word precision. Runtime still multiplies the same shapes. There is no inference speedup claim. Fixed physical quantizer grids and optimized index assignments are separate questions. A useful next test is how the jump and isolated missing optimum change under a common cap on every real book entry.

Run in this directory with Python 3.11 and its standard library.

```sh
set -o pipefail
shasum -a 256 -c SIGNEDSUMS
python3.11 -B check_signed_forest.py | diff -u check_signed_forest.txt -
```

The [exact replay](check_signed_forest.py) checks the example products and local source encodings, compares the floor recursion on small diagonal cases to enumeration by supports of lines and plane normals, and exercises the trace tests. The [expected transcript](check_signed_forest.txt) includes 96 diagonal instances. The pruned tree computation agrees with enumeration on 29 attained optima, 35 unattained infima and 32 infeasible floors. Zero propagation agrees on feasibility. The all-budget and density statements rely on the arguments above.

