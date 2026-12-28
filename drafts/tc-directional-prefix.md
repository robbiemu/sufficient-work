# A sharp rounding interval from directional residuals

Two ordered quadratic forms give a sharp interval for the next conditional rounding value. The two forms' **own predictions** need not span that interval. They do when the residual has rank at most one. A rank-two example below gives the same code at both forms and a different code at the true matrix.

This extends the [C2 spectral calculation](../records/9a1d31be-45fe-459c-9d3d-ae931769cb55.md) to a pair of arbitrary ordered forms with positive free suffixes. For [C2a](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md), the construction uses two triangular tables for the first $K$ coordinates, computed from approximate solves against the remaining columns. The sharpness claim concerns a matrix interval at a fixed prefix. The true calibration data can impose further constraints.

## Fixed reference and reduction

Let $X\in\mathbb R^{n\times d}$ have positive energy and set $\lambda=\|X\|_F^2/(50d)$. Divide each raw weight row by its largest absolute entry divided by three, using unit scale for a zero row. Write $w$ for the row in these grid units. In natural order, freeze residuals $f_i=q_i-w_i$ from the codes already chosen, minimize

$$
\|X u\|^2+\lambda\|u\|^2
$$

over all free residuals, then round $w_j+u_j$ at the current position $j$ to the nearest integer with ties to even, clipped to $[-3,3]$. The first code is the direct rounding of $w_1$ because the unconstrained minimizer is zero. [C2 reference](../records/3014e4aa-1f96-4db2-bd6f-04262626df79.md) · [Fixed comparison plan](../artifacts/tc-decision-sprint/plan.md)

Choose $1\le K\le d$, write $X=[A\ B]$ with $A$ the first $K$ columns, and set $M=\lambda I+BB^\top$. At fixed leading residual $u\in\mathbb R^K$, the minimizing tail is $-B^\top M^{-1}Au$ by the normal equations. Substitution gives the reduced quadratic $u^\top J u$ with

$$
J=\lambda(I+A^\top M^{-1}A).
\tag{1}
$$

Minimizing the tail first preserves every conditional solve through step $K$, for any frozen prefix. Damping and the scale of the original row stay fixed.

**Enclosure obligation.** Choose any trial $Y\in\mathbb R^{n\times K}$ and recompute its residual $R=A-MY$. Define

$$
L=\lambda(I+A^\top Y+Y^\top R),\qquad U=L+R^\top R .
$$

The lower form is symmetric since $A^\top Y+Y^\top R=A^\top Y+Y^\top A-Y^\top MY$. Expanding the residual gives

$$
J-L=\lambda R^\top M^{-1}R,\qquad 0\preceq J-L\preceq R^\top R.
\tag{2}
$$

The last step uses $M\succeq\lambda I$. Thus $L\preceq J\preceq U$, where $\preceq$ denotes positive semidefinite order. A rounded or unfinished trial is admissible. The residual and the two resulting forms must still be computed soundly. In particular the recurrence residual of a floating-point iterative solver by itself supplies no such bound.

## The scalar theorem

Fix a step $2\le j\le K$. Let $F$ denote positions before $j$ and $T$ positions $j$ through $K$. Fix the residuals $f$ on $F$. Assume $L_{TT}\succ0$, so every real symmetric $D\in[L,U]$ has a unique free minimizer. Write

$$
\begin{aligned}
Q_D(f,z)&=(f,z)^\top D(f,z),&
z_D&=-D_{TT}^{-1}D_{TF}f,\\
m_D&=Q_D(f,z_D),&
a_D&=e^\top z_D,\qquad b_D=e^\top D_{TT}^{-1} e ,
\end{aligned}
$$

where $e$ selects the first coordinate of $T$. Over this entire matrix interval the exact range of $w_j+a_D$ is $[c-\rho,c+\rho]$ with

$$
c=w_j+\frac{a_L+a_U}{2},\qquad
\rho^2=\frac{(m_U-m_L)(b_L-b_U)}4.
\tag{3}
$$

### Change of representation

For a vector $s$ on the free suffix define the symmetric matrix $\Phi(D)$ by its quadratic form

$$
\begin{aligned}
\Phi(D)[f,s]
&=\min_z\{Q_D(f,z)-2s^\top z\}\\
&=m_D-2s^\top z_D-s^\top D_{TT}^{-1}s .
\end{aligned}
\tag{4}
$$

Here $f$ varies when defining the form. The dependence on $f$ in $m_D,z_D$ is understood. The minimizing $z$ is $z_D(s)=z_D+D_{TT}^{-1}s$. Taking minima preserves the pointwise order of quadratic forms. Conversely, for every symmetric $S$ with $S_{TT}\prec0$, define

$$
Q_D(f,z)=\max_s\{S[f,s]+2s^\top z\}.
$$

The maximizer is $-S_{TT}^{-1}(S_{TF}f+z)$, giving $D_{TT}=-S_{TT}^{-1}\succ0$. Substitution in (4) returns $S$. In the other direction the maximizer for $S=\Phi(D)$ is $D_{TF}f+D_{TT}z$ and returns $Q_D$. Maxima also preserve order. Every matrix between $\Phi(L)$ and $\Phi(U)$ has negative definite $TT$ block because even the upper endpoint has one. Hence $\Phi$ maps the original interval **onto** this full transformed interval.

The gap $G=\Phi(U)-\Phi(L)$ has an explicit nonnegative decomposition. Factor $U-L=R^\top R$, using the residual itself for (2). Evaluating both objectives at $z_U(s)$ and completing the square for the lower form gives

$$
G[f,s]=\|R(f,z_U(s))\|^2
 +\|z_U(s)-z_L(s)\|_{L_{TT}}^2 ,
\qquad \|v\|_B^2=v^\top Bv .
\tag{5}
$$

If the first term vanishes, the extra quadratic has zero gradient there, so the upper minimizer is also the unique lower minimizer. The map $(f,s)\mapsto(f,z_U(s))$ is an invertible linear map. The null spaces in (5) therefore give $\operatorname{rank}G=\operatorname{rank}R$.

### Bounds and attainability

Let $u=(f,0)$, $v=(0,e)$ and $S_0=(\Phi(L)+\Phi(U))/2$. In this representation

$$
a_D=-u^\top\Phi(D)v,\qquad
u^\top G u=m_U-m_L,\qquad v^\top G v=b_L-b_U .
$$

Both gaps are nonnegative. Put $H=2(\Phi(D)-S_0)$, so $-G\preceq H\preceq G$. Polarizing at $\alpha u\pm\alpha^{-1}v$ for $\alpha>0$ gives

$$
|u^\top H v|\le\tfrac12(\alpha^2u^\top Gu+\alpha^{-2}v^\top Gv).
$$

Taking the infimum gives $\sqrt{(u^\top Gu)(v^\top Gv)}$, including zero if either factor vanishes. This proves (3) as a bound.

For sharpness let $p=G^{1/2}u$ and $q=G^{1/2}v$. If either is zero, the range is a singleton. Otherwise choose a symmetric orthogonal reflection $W$ sending $q/\|q\|$ to either sign of $p/\|p\|$. For unit source $a$ and target $b$ use $I-2(a-b)(a-b)^\top/\|a-b\|^2$ when distinct, and $I$ when equal. Then $H=G^{1/2}WG^{1/2}$ obeys both order bounds and attains the chosen extreme bilinear value. Apply the inverse of (4) to $S_0+H/2$. Interpolation in the transformed interval gives every intermediate value. This also handles singular $G$ without inverting it.

The scalar range is strictly wider than the span of the two predictions exactly when $p,q$ are linearly independent. Indeed $|a_U-a_L|=|p^\top q|$ and $2\rho=\|p\|\|q\|$. In particular when $\operatorname{rank}R\le1$, (5) forces equality and the two endpoint matrices give the scalar extremes. Attainment here allows real symmetric matrices with a positive free suffix. It makes no claim that these matrices arise from a fixed trial, activation energy, sample count, FD history or earlier choices of codes.

## Packing and prefix agreement

For $D=L,U$ eliminate coordinates backwards. Start at $D^{(K)}=D$. For $i=K,\ldots,2$ store

$$
p_i^D=D^{(i)}_{ii},\quad
k_i^D=-D^{(i)}_{i,<i}/p_i^D,\quad
D^{(i-1)}=D^{(i)}_{<i,<i}-p_i^D(k_i^D)^\top k_i^D .
$$

Store $p_1^D=D^{(1)}_{11}$ and an empty first key. Require positive pivots for $i\ge2$. Equivalently the lower form restricted to coordinates $2,\ldots,K$ must be positive definite, since the upper form dominates it. On failure keep only the direct first code. For $K=1$ no suffix test is needed.

Completing squares gives
$u^\top D u=\sum_i p_i^D(u_i-k_i^D u_{<i})^2$.
The first pivot can be negative or zero. No division by it occurs, and $u_1$ is fixed before using the forms. For example $X=(0,10)$, $K=2$ and $Y=(2,10)$ give $\lambda=1$, $L=\operatorname{diag}(-3,101)$ and a positive free pivot.

At step $j$ the free squares can all vanish by forward substitution, giving $a_D=k_j^D f$. Adding the linear term $-2t u_j$ to the free problem changes its minimum to $m_D-2t a_D-t^2/p_j^D$, so $b_D=1/p_j^D$ by (4). Initialize the minimum gap at step two as $\gamma=(p_1^U-p_1^L) f_1^2$. Use $\gamma$ for $m_U-m_L$ in (3). When a code is certified and $f_j=q_j-w_j$ is frozen, advance

$$
\gamma\gets\gamma+p_j^U(f_j-a_U)^2-p_j^L(f_j-a_L)^2 .
\tag{6}
$$

Both squares condition on the same prefix. The update is a difference, even though (5) proves the resulting gap nonnegative in exact arithmetic.

At each step round $c$ as in the reference and let $\mu$ be the distance to the nearest finite boundary of that cell. At codes $\pm3$ omit the infinite outer side. Accept only if $\mu>0$ and $\mu^2>\rho^2$. With rational inputs and trial, these comparisons can use rational arithmetic. A rational band for the [Lean challenge](../lean/DecisionCertificates/Prefix/Challenge.lean) on a successful test has radius $(\mu^2+\rho^2)/(2\mu)$, which lies in $[\rho,\mu)$ by the square of $\mu-\rho$. On failure or at the width cap, a band centered at $1/2$ of radius zero forces abstention. A bound merely touching a finite boundary fails this strict test, including when a tie would round back into the same cell.

The first code agrees directly. If the prefix agrees, (1)–(3) enclose the next reference scalar, so strict clearance forces its code. Induction preserves agreement through the last success. Keep completed rows. Restart each incomplete row from the shortest certified prefix using the original full objective, grid and damping. Conditioning on any earlier common prefix also works. The final codes and scales agree with the full-input rule. Therefore both the damped objective and the undamped reconstruction loss are unchanged, without any claim that the greedy codes minimize the discrete objective.

The Lean declarations [code_eq_of_strictMargin, screen_certified and Certified.fallback_eq_dense](../lean/DecisionCertificates/Prefix/Proof.lean) prove this decision logic under the stated enclosure hypothesis. The matrix proof and the link to finite arithmetic remain separate.

## Examples

**One sample, two columns.** Take $X=(-3,1)$, $w=(1/4,3)$ and $K=2$. Then $\lambda=1/10$, $f_1=-1/4$ and $J=I/10+X^\top X$. With $Y=0$ the interval is $[51/22,3]$ and crosses $5/2$. With the inexact trial $Y=2A$ the residual is $4A/5$, $L=I/10+(9/25)X^\top X$ and $U=J$. The rank-one rule now gives $[51/22,111/46]$ strictly inside the cell for 2. This illustrates a decision, with no work saving claimed at this size.

**Matching observations, opposite second codes.** Fix integer $r\ge2$, $n=2r$, $d=3r+1$. For $\sigma\in\{-1,1\}$ use columns

$$
\sigma e_1,\quad e_2,\quad 0,\quad h=e_1+e_2,\quad
\underbrace{e_3,e_3,e_3}_{3},\ldots,
\underbrace{e_{r+1},e_{r+1},e_{r+1}}_{3}.
$$

There are three copies of each axis from 3 through $r+1$. The column energies and all adjacent inner products agree, hence so do the [five adjacent statistics](signed-suffix-rounding.md). The sample Gram $XX^\top$ is common, with leading block $I_2+\mathbf1\mathbf1^\top$, then $3I_{r-1}$ and $0_{r-1}$. Its eigenvalues are 3 with multiplicity $r$, 1 once, and zero otherwise. Its trace is $d$, so $\lambda=1/50$.

Use [the repository's FD schedule](../scripts/replay_tc_c2.py) in exact arithmetic. Append input rows in two batches of $r$, shrinking only after exceeding $r$. The single shrink subtracts the $r$-th largest squared singular value, 3, from the first $r-1$ squared singular values. The retained factor is zero and the shrink budget 3 for both signs. Any deterministic coarse view derived solely from this summary and the common side observations also agrees. The collision concerns retained summaries. An unshrunk buffer or a separately constructed sketch at another width can contain other information.

Take $w=(1/4,3/8,3,0,\ldots)$ and $K=2$. Put $P=hh^\top/2$. On the first two axes $M^{-1}=(I-P)/\lambda+P/(\lambda+2)$, so

$$
J=(1+\lambda)I-\frac1{\lambda+2}
\begin{pmatrix}1&\sigma\\\sigma&1\end{pmatrix}.
$$

The first code is 0. The exact second scalar is $3/8-\sigma\,625/2651$, giving code 1 for $\sigma=-1$ and code 0 for $\sigma=1$. No deterministic decoder of just the common observations can always choose this code. The inexact trial $Y=((I-P)/\lambda+P/2)A$ has residual $-(\lambda/2)PA$. By substitution the two endpoint corrections are $-\sigma\,9901/41996$ and $-\sigma\,33/140$. The residual has rank one, so adding $3/8$ to these corrections gives the two scalar extremes. Both lie strictly in the correct cell for each sign. Here the new summary sees directions during construction that the other retained observations lose. At $r=2$ it retains six scalars against seven entries in the FD factor alone. This compares storage, with construction costs considered separately below.

**Endpoint agreement can fail.** Let $X=[e_1,e_2,e_1+e_2,e_1]$, $w=(1/4,9/16,3,0)$, $K=2$, $Y=0$. We have $\lambda=1/40$, $L=I/40$, $U=41I/40$ and $R=I_2$. Both forms give $9/16$ and code 1. But

$$
J=\frac1{68840}\begin{pmatrix}3361&-1600\\-1600&4961\end{pmatrix}
$$

gives $9/16-400/4961=38249/79376$, hence code 0. Formula (3) has center $9/16$ and squared radius $25/41$, so it abstains. The two matrices $L+vv^\top$ for $v=(\sqrt{41},\pm1)^\top/\sqrt{42}$ attain the two scalar extremes in the relaxation.

## Cost and evidence

The common statistics cost $O(nd)$ for energy and $O(md)$ for scaling $m$ weight rows. One multiplication of $M$ by $K$ vectors costs $O(n(d-K+1)K)$ via $B^\top$ and $B$. With $s$ independent conjugate-gradient iterations per column, charge $s$ batched products plus one fresh residual product. A direct sample-space trial instead costs $O(n^2(d-K)+n^3+n^2K)$ before that residual. Building the endpoints and factoring them adds $O(nK^2+K^3)$. The packed state comprises $K(K+1)$ scalars. Screening all rows costs $O(mK^2)$, with $O(mK)$ residual state or reconstruction from earlier codes and weights. Construction workspace, saved inputs, output and fallback factors cost extra.

With shortest prefix $k$ and $b$ incomplete rows, the shared feature-space fallback rounds $b(d-k)$ codes. It recomputes $\sum_{i:\ell_i<d}(\ell_i-k)$ previously certified codes, where $\ell_i$ is row $i$'s prefix length. For $b>0$ its dense cost is $O(n(d-k)^2+(d-k)^3+b(nd+(d-k)^2))$, including the cross term from the frozen residuals. In the [timed replay](../scripts/replay_tc_c2_directional.py) a completed CG construction reads $d+3K+2(s+1)(d-K)$ activation columns in the logical operand model, including the common energy pass. The direct construction has the same count with $s=1$ for one tail self-product. A nonempty fallback adds $3(d-k)+k$. These count both sides of self-products and say nothing about cache or memory traffic.

Run the [rational replay](../scripts/exact_tc_c2_directional.py) with Python 3.10 or later from the repository root. It checks the two signs at widths 2, 3, 4 and 6, the endpoint failure, a rotated example, invalid suffixes and tie controls. The FD conclusion follows from the exact spectrum above. The replay checks the sample Gram and the directional path.

~~~sh
python3 -B scripts/exact_tc_c2_directional.py
PYTHONPATH=scripts python3 -B - <<'PY'
from fractions import Fraction as F
from exact_tc_c2_directional import check

for trial, expected in [(0, 1), (2, 2)]:
    result = check([[-3], [1]], [[F(1, 4), 3]], 2, 0,
                   trial=[[F(-3*trial)], [F(trial)]])
    assert result["prefix"] == [expected] and result["codes"] == [[0, 2]]
    c, r2, left, right = result["visits"][0][0]
    assert r2 == (left-right)**2/4
    print(expected, 3+right, 3+left)
PY
~~~

The second command prints `1 51/22 3` and `2 51/22 111/46`. The [saved exact output](../artifacts/tc-decision-sprint/c-exact.json) includes 2,359 enclosure checks and 4,815 final codes from 320 bank evaluations on 64 random inputs. The [frozen comparisons](../artifacts/tc-decision-sprint/freeze.md) use empirical FP64 guards. The [integer residual audit](tc-rounding-audit.md) checks observed codes using full inputs separately. Agreement there does not prove the timed guards are sound on other inputs.

## What transfers from the positivity argument

[Defant, §§4.2–4.4](https://arxiv.org/pdf/2612.35056) converts coefficient extraction into a geometric pushforward and obtains nonnegative Schubert coefficients via effective classes. Here (4) converts a nonlinear conditional minimizer into a linear entry of an ordered form. Equation (5) decomposes the transformed gap into two nonnegative energies. Together with the [earlier reflection argument](../records/9a1d31be-45fe-459c-9d3d-ae931769cb55.md), this explains precisely when the scalar range is wider than the endpoint predictions. The transfer is a proof strategy. The geometric argument is specific to the paper, and positivity alone gives no evaluation cost bound.

The practical question is whether a trial cheap enough to repay its activation reads can also shrink the gap before the first difficult rounding boundary. The [held-out replay](../artifacts/tc-decision-sprint/c-holdout.jsonl) separates this issue from the size of the retained tables.
