# A principal-angle law in arbitrary output dimension

Use the [two-product model and row-Gram formula](shared_vector_grams.md).
Fix a candidate $(U,V_1,V_2)$ and put $Z_t=UV_t$. The law below applies
to a finite list by taking the least result over feasible candidates.
For each task suppose the eigenvalues of $(C_tC_t^\top)^{1/2}$ take at
most two values $a_t>b_t\ge0$, and those of $(Z_tZ_t^\top)^{1/2}$ take
at most two values $c_t>d_t\ge0$. This convention includes zeros needed
to fill out the output dimension $k$. If either square root for a task
is scalar, its loss after optimizing the right axes is independent of $L$.
In that case the two individual spectral minima are simultaneous.

Let $X_t,Y_t$ be the high eigenspaces of the two square roots, of dimensions
$r_t,s_t$. Put $q_t=\min(r_t,s_t)$, $m=\min(q_1,q_2)$.
Use increasing principal angles, whose cosines are the decreasing singular
values of the cross product of two orthonormal frames. Write $\alpha_i$
for the angles between $X_1,X_2$ and $\beta_i$ for those between $Y_1,Y_2$,
padding both lists by $\pi/2$. Put $h=\sum_t(r_t-q_t)$ and
$h'=\sum_t(s_t-q_t)$. The reuse penalty depends on the gaps

$$
\delta_i=\operatorname{dist}([\alpha_i,\alpha_{i+h}],
                               [\beta_i,\beta_{i+h'}]),\qquad 1\le i\le m.
$$

Let $e_t=\|\sigma(C_t)-\sigma(Z_t)\|_2^2$ be the individual spectral floor.
With task subscripts suppressed, write

$$
M=ac+bd,\qquad N=ad+bc,\qquad
g(\theta)=2\big(M-\sqrt{M^2\cos^2\theta+N^2\sin^2\theta}\big).
$$

**Claim.** The following law is exact in any of these cases.

* Both tasks have $N_t=0$. This covers arbitrary nonzero scaled partial
  isometries with any ranks, including unequal target and decoded ranks.
* At most one $\delta_i$ is positive. This includes arbitrary planar pairs.
* Every $\delta_i\le\pi/8$, even with a nonzero lower singular level.

For any task-2 budget $b$, the least task-1 loss is

$$
e_1+\min_{0\le u_i\le\delta_i}
 \left\{\sum_i g_1(u_i)\ :\ e_2+\sum_i g_2(\delta_i-u_i)\le b\right\}. \tag{2}
$$

Below $e_2$ the candidate is infeasible. At $e_2$ take $u_i=\delta_i$.
At or above $e_2+\sum_i g_2(\delta_i)$ take $u_i=0$. With one positive
gap use the inverse of the strictly increasing $g_2$ between these endpoints.
Otherwise, on the covered intervals the costs are strictly convex.
For an intermediate budget minimize
$g_1(u_i)+\lambda g_2(\delta_i-u_i)$ separately, then choose $\lambda>0$
making the task-2 bound tight. For each positive gap the minimizing split is
unique and continuous, with $u_i$ increasing from zero to $\delta_i$.
This follows from $g_1'(u_i)=\lambda g_2'(\delta_i-u_i)$ and strict convexity.
Thus one monotone scalar search suffices after the per-gap minimizations.

For scaled partial isometries set $w_t=2M_t$. Then
$g_t(\theta)=w_t(1-\cos\theta)$, and with
$R_i=\sqrt{w_1^2+\lambda^2 w_2^2+2\lambda w_1w_2\cos\delta_i}$,

$$
\cos u_i=\frac{w_1+\lambda w_2\cos\delta_i}{R_i},\qquad
\cos(\delta_i-u_i)=\frac{\lambda w_2+w_1\cos\delta_i}{R_i}.
$$

The minimum weighted excess is $\sum_i(w_1+\lambda w_2-R_i)$.
After the principal-angle decompositions each trial of $\lambda$ uses
$O(m)$ arithmetic and square roots. This exact scalar characterization
does not imply that bisection terminates exactly for every input.
Finite-index accounting and tie handling are the same as in the model.

## Proof

**One task.** Let $\theta_j$ be the $q$ angles between $LX$ and $Y$.
The least loss over private right axes is exactly

$$
e+\sum_{j=1}^q g(\theta_j). \tag{3}
$$

In a principal two-plane the positive square roots have eigenvalues
$(a,b)$ and $(c,d)$ with high axes separated by $\theta$. Expanding the
squared nuclear norm as the sum of squared entries plus twice the absolute
determinant gives $M^2\cos^2\theta+N^2\sin^2\theta$. The remaining
unpaired axes contribute constants. At perfect high-space containment
the spectral floor is attained, proving (3). Forced common directions
when $r+s>k$ have angle zero and need no plane.

**Compression.** At any given $L$, select $q_t$-dimensional subspaces
of $X_t,Y_t$ giving exactly the task angles in (3) by taking principal
vectors. Conversely, for any selected subspaces the task angles of the
original spaces are componentwise no larger than the selected angles,
since compressing a cross matrix cannot increase its singular values.

The possible sorted intertask angles of the selected target subspaces are
exactly the lists $\gamma_i\in[\alpha_i,\alpha_{i+h}]$, $i\le m$.
To see this, remove one dimension from one space at a time. The squared
cosines are the eigenvalues of the other space's orthogonal projection
compressed to the space being reduced, padded with zero eigenvalues as
needed. A hyperplane compression gives precisely interlacing eigenvalues.
Necessity follows by min-max. For sufficiency, for distinct sorted
eigenvalues $d_j$ and desired interlacing $f_i$, remove the unit vector
whose coordinates in the eigenbasis have squares

$$
p_j=\frac{\prod_i(d_j-f_i)}{\prod_{l\ne j}(d_j-d_l)}.
$$

Interlacing gives $p_j\ge0$. Interpolation gives
$\prod_i(x-f_i)=\sum_j p_j\prod_{l\ne j}(x-d_l)$, hence $\sum_jp_j=1$.
The right side is the cofactor for the removed vector, the characteristic
polynomial on its orthogonal complement. Repeated eigenvalues follow by
approximating the interlacing lists by strict ones and taking a convergent
subsequence of unit vectors. In angles this one-step rule is
$\alpha_i\le\eta_i\le\alpha_{i+1}$. To iterate to $h$ deletions choose
$\eta_i=\min(\alpha_{i+1},\gamma_i)$ for the first step, padding by
$\pi/2$ as needed. Then $\eta_i\le\gamma_i\le\eta_{i+h-1}$ as required
for the remaining steps. The decoder list has the analogous rule.
Choosing nearest points in the two intervals for each $i$ gives sorted
lists on both sides, since endpoints are nondecreasing. On an overlap
use its left endpoint for both.

**Attainment.** For the selected subspaces with these nearest lists,
write their target and decoder intertask angles as $\gamma_i,\xi_i$.
In principal coordinates, each pair occupies disjoint planes with first
and second axes at angles $0,\gamma_i$ on the target side and $0,\xi_i$
on the decoder side. Match plane $i$ by a rotation through
$\operatorname{sgn}(\xi_i-\gamma_i)u_i$. The two discrepancies are then
$u_i,\delta_i-u_i$. Match surplus axes of the larger space exactly.
The first $(q_1+q_2-k)_+$ common directions agree on both sides and use
one axis each. Any other zero-angle pairs can use spare perpendicular
directions to complete their planes, since this uses at most $k$ axes.
Extend orthogonally. By (3) and compression the actual losses are no
larger than the two values in (2). The lower bound below proves optimality.

**Angle inequality.** Write $x_j,y_j$ for the two tasks' mismatch
angles in (3), sorted *decreasingly* and padded by zeros. For every
subset $I\subset\{1,\ldots,m\}$,

$$
\sum_{i\in I}\delta_i\le\sum_{j=1}^{|I|}(x_j+y_j). \tag{4}
$$

Select the subspaces giving the actual task angles. Move the first one
to its decoder space along its principal planes at constant angular
speeds, then move the second similarly. Along either segment let $W(t)$
be the moving orthonormal frame for $0\le t\le1$ and $V$ a fixed frame
for the other space. Then $W^\top W'=0$, and the singular values of $W'$
are precisely the segment's speeds $x_j$ or $y_j$. The sorted angles
$\omega_i(t)$ between $W,V$ are Lipschitz. Indeed the $i$th is the
minimum over $i$-dimensional subspaces of the moving space of the maximum
angle of their unit vectors to the fixed space, by singular-value min-max.
Transporting each subspace with the moving frame changes each such angle
by at most the maximum speed times elapsed time.

At almost every time the angles are differentiable. Endpoint angles
$0,\pi/2$ have derivative zero there. For the interior angles take
orthonormal left and right singular vectors $a_i,b_i$ of $W^\top V$
such that $(\cos\omega_i)'=a_i^\top W'^\top V b_i$. This also holds at
differentiable multiplicities. To see it, take simultaneous subsequential
limits of the singular vector pairs at $t+\epsilon$. Their normalized
stacked vectors are eigenvectors of the symmetric block matrix with
off-diagonals $W^\top V,V^\top W$. Test the perturbed eigen-equation
against its limiting eigenvector, subtract the unperturbed equation and
divide by $\epsilon$. This gives the stated derivative. Now

$$
p_i=(Vb_i-\cos\omega_i\,Wa_i)/\sin\omega_i
$$

are orthonormal and perpendicular to $W$, so
$|\omega_i'|=|p_i^\top W'a_i|$. The sum over any $l$ indices is bounded
by the top $l$ singular values of $W'$ summed, by the trace inequality
with signs absorbed into the $p_i$. Integrate, add both segments and use
that each endpoint difference in the sorted lists is at least $\delta_i$.
This proves (4).

**Lower bound.** With only one positive gap, (4) gives $\delta_i\le x_1+y_1$,
so the two largest mismatch angles already pay for a split of that gap.
Otherwise choose increasing convex minorants $f_t\le g_t$ equal to $g_t$
on $[0,\max_i\delta_i]$. For partial isometries take $f_t=g_t$.
For the small-gap case write
$g(\theta)=2(M-\sqrt{M^2-(M^2-N^2)\sin^2\theta})$.
The outer function is increasing and convex. Replace $\sin^2\theta$
after $\pi/8$ by its tangent there. This is an increasing convex minorant
through $\pi/2$, since the derivative of $\sin^2$ first increases then
decreases and the tangent evaluated at $\pi/2$ gives
$\sin^2(\pi/8)+(3\pi/8)\sin(\pi/4)<1$.
The original costs are strictly convex through $\pi/8$.

For $0\le z\le\pi$ set
$F(z)=\min_{u+v=z}(f_1(u)+\lambda f_2(v))$, with both arguments in
$[0,\pi/2]$. It is increasing and convex with $F(0)=0$.
By (4), $\sum_i F(\delta_i)\le\sum_j F(x_j+y_j)$. Indeed (4) implies
this first for $F(z)=(z-c)_+$ by choosing all indices with $\delta_i>c$,
then for convex increasing functions by piecewise linear approximation.
The right side is bounded by the actual weighted excess
$\sum_j g_1(x_j)+\lambda\sum_j g_2(y_j)$. At every $\delta_i$ the left
side uses the original costs, and the minimizing splits attain it by the
plane construction. Choosing the multiplier for the required budget proves
(2), with the endpoints by limits or compactness.

## Exact checks and boundary

Take $k=4$, $U=I$, $C_1=C_2=[e_1,e_2]$. The first task’s column alphabet is
$\{e_1,e_2\}$, and the second is
$\{\cos\delta_i e_i+\sin\delta_i e_{i+2}:i=1,2\}$. Both columns of each
task are chosen independently from its alphabet. Set
$(\cos(\delta_1/2),\sin(\delta_1/2))=(40,9)/41$ and
$(\cos(\delta_2/2),\sin(\delta_2/2))=(12,5)/13$.
Using both vectors per task gives the two indicated gaps. At
$b=2(1/41+1/13)$ take $\lambda=1$ and rotate each plane halfway.
Both tasks cost exactly $b$. This candidate solves **all** budgets by
(2), since a repeated column costs at least $4-2\sqrt2$ on its task,
strictly above $2\sum_i(1-\cos\delta_i)$, the worst endpoint of either
loss for distinct columns. The two tasks cost two fixed-field bits each.

For unequal ranks take $C_1=[e_1,e_3,e_2]$, $C_2=[e_1,e_2]$,
$Z_1=[e_1,e_3,0]$ and
$Z_2=[\cos\delta_2 e_1+\sin\delta_2 e_4,e_2]$.
Here $\alpha=(0,0)$, $h=1$, $\beta=(\delta_2,\pi/2)$ and $h'=0$.
Only the first gap survives. At $b=2/13$ a half rotation in the
$(e_1,e_4)$ plane gives exact cost $1+2/13$ on task 1.

For a limitation of sorted matching, let all four square roots be
$I+P$ for rank-two orthogonal projections $P$ in dimension four.
Choose target intertask angles $(0,\pi/6)$ and decoder intertask angles
$(\pi/3,\pi/2)$. At task-2 budget zero, sorted planes would cost
$2g(\pi/3)=20-2\sqrt{73}$ on task 1. Swapping the plane correspondence
while matching task 2 exactly gives
$g(\pi/2)+g(\pi/6)=12-\sqrt{91}$, strictly smaller. Thus the small-gap
condition cannot simply be dropped for general positive lower levels.
