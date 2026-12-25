# Exact pre-selection tests with an arbitrary validation set

The [normalized classifier](normalized-order.md) admits a stronger test when the unseen features of a zero-initialized adapter have known norm limits. There is no class-simplex or validation-balance assumption here. A label gets a sharp interval for its full cosine. An entire order on variants of one prompt can be certified with at most two bounded-degree univariate tests per adjacent pair. Both tests use logits, forward features, labels and the limits on the unused feature streams.

The sharpness statements concern all allowed values of those unseen features. In one example a shared input forces two answer variants to have identical encoder gradients. Using this fact certifies centered cosine one when independent row bounds allow reversal. An arbitrarily small change past the exact boundary permits centered cosine minus one.

## Model and information

For each distinct input $j$, take a nonzero base feature $z_j$ and fixed side features in a matrix $M_j$ with $\|M_j\|_{\rm op}\le1$. The feature before normalization is
$$
 z_j+c_j M_j\theta,\qquad c_j\ge0,\qquad \theta\in\mathbb R^D,\quad D\ge1.
$$
Train the common gates $\theta$ and an untied bias-free readout $W$ with $C\ge2$ rows and feature width $d$ in Euclidean coordinates. Work at $\theta=0$. Assume that the bound on $M_j$ is guaranteed by construction, for example by normalizing the side features when they are generated. Only the base computation is needed for a forward prediction here. Charge any acquisition needed to verify the bound if it is not supplied.

A prompt can have several offered hard labels. Treat the validation mean as a fixed weighted sum of losses with nonnegative weights $\omega_i$ summing to one. For exact worst cases allow one independent unknown matrix per distinct input, shared by **all** its labels. Validation inputs and candidate inputs are disjoint. Identical base features need not mean identical inputs. If the candidate and validation matrices are more constrained, the tests are still sufficient whenever the observations enclose them.

For a row $i$ at input $j$ write
$$
 h=z_j/\|z_j\|,\quad \ell=Wh,\quad p=\operatorname{softmax}(\tau\ell),\quad
 r_i=p-e_{y_i},\quad \tau>0.
$$
Divide all cross-entropy gradients by $\tau$. Then the head gradient, the scaled tangent and the body gradient are
$$
 H_i=r_i h^\top,\qquad t_i=c_j(I-hh^\top)W^\top r_i/\|z_j\|,\qquad
 b_i=M_j^\top t_i.
$$
No $t_i$ or $b_i$ needs to be evaluated by the tests. With $A=WW^\top$ the necessary tangent Gram entries on one prompt are
$$
 t_i^\top t_l=\frac{c_j^2}{\|z_j\|^2}
 \left[r_i^\top A r_l-(r_i^\top\ell)(r_l^\top\ell)\right].
$$
After computing $Ap$ and $p^\top Ap$, the first product in brackets is $p^\top Ap-(Ap)_{y_i}-(Ap)_{y_l}+A_{y_i y_l}$.

Let $q_H=\sum_{\rm val}\omega_i H_i\ne0$, $Q=\|q_H\|^2$, $a_i=\langle q_H,H_i\rangle$, $n_i=\|H_i\|^2>0$. The unknown validation body $q_B$ ranges over exactly the ball of radius
$$
 E=\sum_{j\text{ in validation}}\left\|\sum_{i\text{ at }j}\omega_i t_i\right\|.
$$
Indeed a contraction can send any fixed vector to any vector of no greater length, by a rank-one map or zero. The sum of these independent balls is the displayed ball. Compute an inner sum's norm by the tangent formula with the weighted residual in place of $r_i$. No validation reverse is required. If the full validation gradient has already been obtained and charged, take $E=\|q_B\|$ and hold the validation norm fixed below. The pair tests still apply because candidate gate directions can be rotated.

## An exact envelope for a strict cutoff

Let $T_i=\|t_i\|$. The smallest and largest full cosines are respectively the minimum with the minus sign and the maximum with the plus sign of
$$
 f_\pm(u,x)=\frac{a_i\pm ux}{\sqrt{(Q+u^2)(n_i+x^2)}},
 \qquad 0\le u\le E,\quad 0\le x\le T_i .                                 \tag{1}
$$
For a measured query use only $u=E$. The two lengths vary independently under the stated observations. Opposite or equal orientations attain the two signs even for one gate.

Check the corners and any stationary point along each edge. The derivative numerators up to positive factors are $\pm xQ-a_i u$ and $\pm u n_i-a_i x$. An edge with identically zero derivative is constant. Both derivatives can vanish at strictly positive interior coordinates only if $a_i=\pm\sqrt{Qn_i}$ with the matching sign. In that case the interior value is already attained at the origin. This proves the bounded-work calculation, including degenerate rectangles by checking their edges.

For a strict cutoff $\gamma$, accept when the minimum exceeds $\gamma$, reject when the maximum is at most $\gamma$, and score the remaining labels exactly. If $R$ of $N$ labels are unresolved, the initial summaries certify exactly $N-R$ individual decisions. Each unresolved label has two allowable completions with opposite decisions. This is an information statement about each label before further observations. One newly evaluated prompt or validation stream may decide many labels at once.

## An exact test for an order

Full keys omit the common positive validation norm,
$$
 k_i=(a_i+q_B^\top b_i)/\sqrt{n_i+\|b_i\|^2}.
$$
Test a proposed comparison $k_i\ge k_l$, or its strict version. To certify a weak order check strict head comparisons strictly, and check both directions of each head tie. For a specified ID order permit equality exactly when the proposed winner has the better ID. Adjacent comparisons suffice for an entire order. Testing every proposed insider against every outsider suffices for a top set. Conversely a single failing comparison of the indicated kind refutes the corresponding universal guarantee.

**Different inputs.** Compare the minimum of $(a_i-E x)/\sqrt{n_i+x^2}$ over $[0,T_i]$ to the maximum of $(a_l+E y)/\sqrt{n_l+y^2}$ over $[0,T_l]$. Both extremes can occur simultaneously. Use a query body of norm $E$ and send the two independent tangent vectors to oppositely directed bodies of the indicated lengths. Each extremum needs only endpoints and an interior stationary point if present.

**Same input.** The two body gradients must come from one matrix. Introduce the positive ratio
$$
 s=\frac{\sqrt{n_i+\|b_i\|^2}}{\sqrt{n_l+\|b_l\|^2}} .
$$
For any proposed $s>0$ let
$$
 u=t_i-st_l,\quad v=t_i+st_l,\quad
 U=\|u\|^2,\quad V=\|v\|^2,\quad L=u^\top v,\quad
 g=s^2 n_l-n_i,\quad B=2g-L.
$$
All scalars use just the two-column tangent Gram. The ratio is feasible exactly when $UV-B^2\ge0$. The largest possible $\|b_i-sb_l\|^2$ at this ratio is
$$
 J(s)=
 \begin{cases}
 \displaystyle\frac{UV+LB+\sqrt{(UV-L^2)(UV-B^2)}}{2V},&V>0,\\[6pt]
 U,&V=0 .
 \end{cases}                                                            \tag{2}
$$
The desired universal comparison holds exactly when, at every feasible positive ratio,
$$
 a_i-sa_l\ \ge\ E\sqrt{J(s)},                                             \tag{3}
$$
using $>$ throughout for the strict version.

**Proof.** For a contraction $M=M_j$ put $w=MM^\top u$. The possible $w$ form the ball
$$
 \|w-u/2\|\le\|u\|/2 .
$$
Necessity follows from $\|w\|^2\le u^\top w$. Conversely use one column $w/\sqrt{u^\top w}$ and zero out the others, or take the zero matrix when $w=0$. The prescribed squared norm ratio is precisely $v^\top w=g$. The squared difference of the two body gradients after the rescaling is $u^\top w$.

For $V>0$ the plane cuts the ball exactly when $B^2\le UV$. The section is centered at $u/2+Bv/(2V)$ with radius $\sqrt{U-B^2/V}/2$. Maximizing the dot with $u$ adds that radius times the length of $u$ projected orthogonally to $v$. This gives (2), also when the projected length vanishes. For $V=0$, feasibility requires $g=0$ and the unconstrained maximum is $U$ at $w=u$. Multiplying the key difference by the positive denominator of $k_i$ gives $a_i-sa_l+q_B^\top(b_i-sb_l)$. An independent query body of length $E$ can oppose the difference, giving (3). For a measured query orient the active gate direction along that body instead. This proves necessity as well as sufficiency with only one gate needed for an adverse pair. ∎

### A finite decision from the ratio

Set $Z=a_i-sa_l$. On the feasible set with $V>0$ condition (3) is equivalent to
$$
 Z\ge0,\quad P=2VZ^2-E^2(UV+LB)\ge0,\qquad
 P^2-E^4(UV-L^2)(UV-B^2)\ge0 .
$$
For strict comparison use all three inequalities strictly. At feasible $V=0$ test $Z\ge0$ and $Z^2\ge E^2U$ instead, again both strict if required. These transformations keep the signs before each squaring. The resulting univariate polynomials have degree at most eight. For rational or real algebraic inputs, isolate their real roots, test the roots and one point of each intervening interval, treating identically zero polynomials separately. Only positive feasible ratios matter. This describes bounded-degree algebraic work per comparison. Bit costs and certification of rounded or transcendental inputs are separate.

The [rational checker](normalized_ratio.py) accepts $n_i,n_l,a_i,a_l,U_i,U_l,U_{il},E^2$, where $U_i,U_l$ are the squared tangent lengths and $U_{il}$ is the tangent dot. Use exact rational inputs. It forms the squarefree polynomial whose positive roots are all the relevant sign boundaries. Bounds on that polynomial and its reversal enclose all positive roots. Sturm counts subdivide the interval at rational nonroots until each piece has at most one root. On a one-root piece the squarefree part of an individual nonzero polynomial changes sign exactly when that polynomial vanishes at the root. This recovers the signs at the root and on both sides, including touches of even multiplicity. The procedure also tests the signs away from roots and ignores roots at zero. It need not approximate an extremizing matrix.

## A boundary that controls both ranking and direction

Use $C=d=3$, $W=I-\mathbf1\mathbf1^\top/3$, $\tau=\sqrt2\log 2$, and unit base feature $h=(1,-1,0)^\top/\sqrt2$ for two distinct inputs. The probabilities are $(4,1,2)^\top/7$. On the validation input use a weighted loss with five votes for label 1 and two for label 2. On the other input offer labels 1 and 2. Denote their prompt scales by $c_v$ and $c$.

Write $w=(-1,-1,2)^\top/7$. The validation residual is $w$ and both candidate residuals project to exactly $w$ on the tangent plane. Thus $q_H=w h^\top$, $Q=6/49$, $a_1=a_2=Q$, $n_1=14/49$ and $n_2=56/49$. Both candidate bodies equal the same $b$, of norm at most $c\sqrt Q$. The query body has norm at most $c_v\sqrt Q$.

The head strictly prefers 1. Both full numerators equal $Q+q_B^\top b$ and label 1 has the smaller denominator. Consequently strict order agreement holds universally **if and only if** $c_v c<1$. Equality allows a tie, which preserves the first ID if ties favor label 1. Above one, take opposite images of $w$ at the two inputs with their maximum allowed lengths. One gate suffices for strict reversal. For a selection of one label out of the two, the centered body vanishes and the head contrast is nonzero. Matching choices give centered cosine one and reversed choices give minus one.

At $c_v=1/2$, $c=1$, independent body bounds would allow opposite directions for the two labels, so after dropping common positive factors they could give $1/\sqrt{20}$ versus $3/\sqrt{62}$ in favor of label 2. This is impossible for a single prompt.

### A workload with one ambiguous cutoff

Keep $c_v=1/2$, $c=1$ and add label 3 to the candidate prompt. Also offer labels 1 and 3 on each of $m$ further distinct prompts with the same base feature and scale. For labels 1 and 2, scale $u,x$ in (1) by $\sqrt Q$. The bounds become $[0,1/2]$ and $[0,1]$. The numerator becomes $1\pm ux$ and the denominator becomes $\sqrt{(1+u^2)(n_i/Q+x^2)}$. The lower and upper squared cosines are $3/50,27/50$ for label 1 and $3/155,27/155$ for label 2, all cosines positive. For label 3 the head numerator is $-15/49$ and $T_3=5\sqrt Q/2$, so even its maximum full numerator is negative.

At strict cutoff $1/5$ the rule accepts every label 1, rejects every label 3 and leaves exactly the single label 2 ambiguous. Its two opposite decisions are attained with one gate by changing a side-feature sign. Of $2m+3$ rows, $2m+2$ are settled before further evaluation. A direct fallback needs only the validation side stream and the one candidate side stream at the ambiguous prompt. The other $m$ candidate side streams can be skipped entirely. A full scorer using the same structural shortcut can do this too.

## Centered updates for different top sets

When the order is guaranteed, the selections coincide. A nonzero visible centered contrast proves that their common direction exists. When several full sets are possible, the following extends the [centered test](normalized-direction.md) to this arbitrary validation set. It is a mathematical feasibility test with nonlinear constraints, and can cost more than direct scoring.

Let $S$ be the head selection and $F$ a proposed full selection, and write $s=\mathbf1_S/k-\mathbf1/N$, $f=\mathbf1_F/k-\mathbf1/N$. Use one scalar $\beta_i$ per row and one positive semidefinite matrix $P_j$ per prompt. Let $T_j$ have the scaled tangent columns $t_i$ above, and $\beta_j$ here denote the vector of scalars on prompt $j$. Impose
$$
 P_j+\beta_j\beta_j^\top\preceq T_j^\top T_j,\qquad
 d_i>0,\qquad d_i^2=n_i+\beta_i^2+(P_j)_{ii} .
$$
Compare $(a_i+E\beta_i)/d_i$ across the proposed cutoff by positive cross multiplication, retaining the exact ID rule. For each prompt use the two-column restriction $L_j=[s,f]_j$ and combine the Grams $L_j^\top P_j L_j$ by the $4\times4$ recurrence (5) in the centered test. Let the final $2\times2$ Gram be $G$. The two centered updates have joint Gram
$$
 \begin{pmatrix}X&Z\\ Z&Y\end{pmatrix}
 =[s,f]^\top H^\top H[s,f]+[s,f]^\top\beta\beta^\top[s,f]+G,
$$
with $H$ the vectorized head columns. Reject assurance at target $0<\rho<1$ if any $F$ and feasible variables have $X=0$, $Y=0$, $Z<0$ or $Z^2<\rho^2XY$. Search for actual violations with strict inequalities intact.

This is sufficient in every dimension and exact when $D\ge1+\max(3,\max_j\operatorname{rank}T_j)$. For necessity of the constraints on an actual panel take $\beta_i=q_B^\top b_i/E$ if $E>0$ and zero otherwise. The residual body Gram after subtracting $\beta\beta^\top$ is positive semidefinite by $\|q_B\|\le E$, and its prompt blocks give $P_j$. For the converse, realize those residual blocks and their two totals in $D-1$ dimensions by (5), using $\operatorname{rank} P_j\le\operatorname{rank}T_j$. Adjoin $\beta_i$ as the first body coordinate of row $i$. The displayed prompt inequality supplies a shared contraction by the linear-map proof of (4) in the centered test. Set $q_B=E e_1$, which the independent validation prompts permit, or rotate the construction to the measured query body. Thus every feasible failure is realized. This extension is a semialgebraic description for algebraic inputs. It makes no polynomial-time or numerical robustness claim.

## Work and replay

For $M$ candidate and $V$ validation prompts charge $M+V$ base forwards, normalization and logits, sharing repeated inputs. With $C$ classes and width $d$, computing $WW^\top$ once costs $O(C^2d)$ dense arithmetic and $O(C^2)$ space. Each prompt's forward summaries then cost $O(Cd+C^2)$ plus the number of its offered labels, including validation head aggregation and contraction against the validation head. This setup can dominate for a large vocabulary. With the summaries in hand, (1) uses bounded scalar work per label. A full order takes one head sort and at most two univariate tests per adjacent pair. A top-set check alone can instead use $k(N-k)$ comparisons. The centered feasibility test adds its own search and matrix work.

On success these procedures require no extra streams or reverse sweeps. In a simple exact fallback evaluate all $V$ validation side streams once and each distinct unresolved candidate stream once, reusing the base activations. Charge repeated forwards if those activations have been discarded. At zero gates, exact scoring can contract directly with the side matrices instead of running general backpropagation. Multiplying $W M_j$ once per prompt costs $O(CdD)$ and permits contractions with projected residuals using the known logits and $h^\top M_j$. Multiple labels then share the contraction, with $O(CD+dD)$ extra arithmetic per prompt and $O(D)$ per offered label after forming the common products. A fair baseline can use these identities, the same pruning and the same validation reuse. The savings here concern information needed from the unevaluated streams. Timing and the frequency of the assumed structure in trained models remain open.

Run `python3 -B normalized_query.py` with [the shared arithmetic helpers](normalized.py) and [the rational checker](normalized_ratio.py) alongside it. Compare [the recorded output](normalized_query.txt). These exact checks cover the example, the ratio geometry, the polynomial signs, strict and weak comparisons including isolated feasible ratios, and one centered Gram reconstruction. They do not solve the general nonlinear centered feasibility problem.
