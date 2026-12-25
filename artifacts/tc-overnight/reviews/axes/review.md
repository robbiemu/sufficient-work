# Independent review of shared nuclear floors and the plane frontier

**Verdict.** I support the statements under the hypotheses of the reviewed revision. The exact rational replay agrees byte for byte, and independent checks found no counterexample. The simultaneous-minima theorem and task-2 feasibility threshold hold in every dimension. The full budget formula applies whenever the Grams commute or the joint product image has dimension at most two. The noncommuting higher-dimensional frontier remains open in this note.

This is an internal independent review in a fresh Codex context, using OpenAI GPT-6 with the Codex client and Python 3.11.15 on 23 December 2026 UTC. The exact model variant and client version were unavailable. The review covers `artifacts/tc-overnight/shared/theory/` at the following SHA-256 digests.

| Reviewed file | SHA-256 |
| --- | --- |
| `nuclear-axes.md` | `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f` |
| `check_axes.py` | `6225a9ae759d252b72dade34f073a7080c029fb7640f13371ae85a3a81cbdbf3` |
| `check_shared.py`, axes smoke check only | `435f90c6f3b8f60dd55852552b8856c7962c1f83b70ecabf1b9d14a5ed69d0a2` |

## Scope against the question

Both products satisfy $\|C_t\|_{\rm op}\le1$. A shared invertible inner map and common left orthogonal axes are free, as are separate right axes. All transformed coefficients are in range. The shared ternary decode $U$ and the two ternary inputs $V_t$ have adjacent mean-preserving scalar rounding, with the additional constraint $\mathbb E[UV_t]=T_t$ for the transformed original target. The budget is on expected squared Frobenius loss. The random-axis extension enforces these assumptions conditionally on the chosen mode.

The scalar format charges $2k(m+n_1+n_2)$ bits, counting the shared decode once. The decoder receives real axes as free side information. The two-mode implementation adds one bit and supplies both sets of axes. Exact sampling probabilities are idealized. These are instance-wise results with a finite scalar alphabet. They give no total rate guarantee charging arbitrary real axes, and no transform-cost or condition-number guarantee.

The [published Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) asks how finite-rate converses depend on quantization, overload and reuse. This result identifies a sharp role for relative left directions under reuse in a specific setting. The written GaugeFloors criterion, `records/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md` (SHA-256 `d0ef8057ae3c9bc0f167df61f8fa928910bd27c23ab02f45cc24e27a56d5f22a`), asks for higher-dimensional deterministic nearest-grid reachability and loss under failed alignment, plus optimized stochastic laws on fixed outer axes including clipping. Neither branch is resolved here. Deterministically choosing axes still permits stochastic rounding. The single-product identity in `drafts/gauge-floors.tex` is consistent with this extension.

## Proof checks

1. **Integer converse and equality.** For integer $Z$ with mean $z$, $\mathbb E Z^2\ge\mathbb E|Z|\ge|z|$. Applying this entrywise uses the product mean, with no independence assumption. In nuclear duality the sign constraints at every nonzero entry saturate the corresponding dual row and column norms. Hence equality between the entrywise and nuclear norms forces a partial matching of the support, and its signed incidence matrix proves sufficiency. This includes the zero matrix.

2. **One finite gauge.** With $r=\operatorname{rank}A$ and $L\operatorname{im}A$ the first $r$ axes, form $G_0$ from $r$ lifts of those axes followed by a kernel basis. Applying $LA$ to any vanishing combination first kills its coefficients on the lifts, proving invertibility. Set $G=G_0\operatorname{diag}(I_r,M I_{k-r})$. Take $M$ to be the maximum of one and all absolute bottom-row entries of both $G_0^{-1}B_tR_t^\top$ below row $r$. The upper rows are exactly the target's first $r$ rows and are in range by the operator norm bound. Then $U$ is a rectangular partial identity, so ordinary adjacent rounding attains the entrywise lower bounds. This works for $r=0$, $r=k$, extra unused image directions, and unequal input widths. It only asserts attainment for these appropriate left axes.

3. **Commutation and feasibility.** Support equality diagonalizes both left Grams in the same axes. Commutation gives an orthonormal common eigenbasis, with joint kernel $S^\perp$ for $S=\operatorname{im}[C_1\ C_2]$. Extend the active basis through $S^\perp\cap\operatorname{im} A$ and then $(\operatorname{im} A)^\perp$. Each task has at most $n_t$ orthogonal nonzero rows, which its right rotation puts on distinct axes. Even without commutation, aligning task 2 alone while extending through $\operatorname{im}A$ keeps both products feasible. Thus $B<N_2$ is exactly the infeasible case in all dimensions.

4. **Compressing a plane.** For unit $z=Jx$ with $\|z\|_1<\sqrt2$, a unique dominant coordinate has absolute value above $1/\sqrt2$. In decreasing leverage order a third heavy row has $t=P_{33}\in(1/2,2/3]$. Positivity of $I-P$ bounds $|P_{3j}|$ by $1-t$ for the two earlier rows. For later rows positivity of $P$ and its trace give the same bound by $(1-t)^2-t(2-3t)=(1-2t)^2$. From $Pz=z$ the third coordinate is bounded by the sum of all others, which excludes dominance. Equal leverages and the threshold $1/2$ cause no gap.

   For the two possible classes the lifted arcs are disjoint modulo $\pi$. The angle metric between lines gives $\min(\psi_2-\psi_1,\pi-\psi_2+\psi_1)\ge\pi/2-\delta_1-\delta_2$. Thus the closed intervals in the note overlap across classes and have a common point within each class. Pairwise overlap suffices for the full bounded family of real intervals by taking the supremum of lower endpoints. This produces one orientation for **all** inputs. Extending it through the rest of $\operatorname{im}A$ preserves both private right rotations and permits the same finite gauge.

5. **Right rotations.** The row-angle bound remains true when a row is far from every coordinate, since the cap then gives $\sqrt2$. On the segment $y_1+y_2=\kappa$ the weighted concave sum is minimized at an endpoint, and $c\ge d$ places the longer row on an axis. The other row's axial and transverse magnitudes are the absolute row inner product divided by $c$ and $ab/c$, respectively. This yields $F$. For collinear rows the transverse magnitude vanishes, so one available column suffices. A minor wording improvement at line 94 would explicitly take $\omega\in[0,\pi/2]$ to include the zero angle.

6. **Signs and budget inversion.** Write $r=b/a$, $t=\tan x$, $h=c/a$ and $p=(1-r^2)\sin x\cos x$. Then $h'=-p/h$ and $h^3 F'/a=(p'-p)h^2+p(r+p)$. Multiplication by $(1+t^2)^2$ yields the stated $(1-r^2)Q(t)$. Completing the square gives $Q'(t)\le-(1-r)+9t(1-r)^2/16<0$, with $Q(1)=2r(1-r)\ge0$. The positive denominator of $F'$ increases, so $F'$ decreases strictly and is positive in the interior. The zero derivative at $r=0,t=1$ is harmless. Equal singular values on the plane would imply commutation.

   For a competitor with compressed angles $x_1,x_2$, set $x=\max(0,\phi-x_1)$. Then $0\le x\le\min(\phi,x_2)$, and the curve point at $x$ has no greater loss in either coordinate. The shortest-arc construction attains it. For feasible $B$, taking the largest $x$ with $E_2(x)\le B$ is therefore exact. For a noncommuting pair in the plane, concavity puts every attainable loss pair on or above the line through the endpoints, even after conditional randomization. Put probability $\min(1,(B-N_2)/(E_2(\phi)-N_2))$ on the task-1-optimal endpoint and the balance on the other endpoint. This attains the chord and subsequent constant minimum.

## Interior example and boundary checks

Take $A=I_2$, $B_1=(112,-15)^\top/113$ and
$$
B_2=\begin{pmatrix}5/6&0\\22/45&7/15\end{pmatrix}.
$$
Task 2 has singular values $1,7/18$ and leading direction $(4,3)^\top/5$. The separation has cosine $403/565$ and sine $396/565$, so it is below $\pi/4$. The identity axes lie strictly between the leading lines and the longer row of $B_2$ already lies on an axis. The losses equal the entrywise sums minus squared energies, giving $(14/113,1033/1620)$. Thus at budget $1033/1620$ the exact deterministic-axis optimum is $14/113$. The independent replay also embeds this example in a $4\times5$ rank-three shared factor with two large kernel coordinates and one unused image coordinate.

The scalar example $A=B_1=B_2=1/2$ in the note correctly gives $1/16$ with complementary bits versus the product-unbiased floor $3/16$. Even independent rounding can break this floor if ordinary clipping is enabled. With $G=4$ the weight $2$ clips to $1$ and each input is Bernoulli with mean $1/8$, yielding loss $1/8$ against $1/4$. The failure is exactly the changed product mean. Enlarging the policy class to allow overload while retaining integer outputs, the original product means and all original in-range policies would preserve these optima.

## Replay

From `artifacts/tc-overnight/shared/theory/` run the first two commands. Run the last beside this report.

```sh
python3.11 -B check_axes.py
python3.11 -B -c 'from check_shared import check_axes; check_axes()'
python3.11 -B verify.py
```

The first check reproduced the supplied `check_axes.txt` exactly. It covers 84 rational planes with eight three-heavy-row cases and ten identity failures, plus 420 rational derivative evaluations. The original kernel-ray certification is sound because the frame has rank two, opposite rays follow by symmetry and the right-hand norm is linear in each intervening cone. The second command passed 205 left angles with 200 right angles each.

The independent `verify.py` uses seed 28191. It checks rational containment $Q^\top[-1,1]^2\subseteq J^\top[-1,1]^m$ by a convex hull of signed sums. Comparing support functions gives the plane inequality for all directions. Floating angles propose a rational rotation, then exact arithmetic checks all four vertices. All 75 frames passed, including five with three heavy rows and 32 failing identity. Seven exact constructions checked means and losses on 14 tasks by partitioning a shared uniform draw at the coefficient magnitudes. A separate floating test compared 126 budget solutions with 32,382 candidate left rotations, evaluating right-axis breakpoints directly. Between right-axis breakpoints the positive sum has second derivative equal to its negative, so its minimum lies at a breakpoint. The finite checks illustrate the proof and cannot establish the general theorems.

The next mathematical question is whether higher-dimensional isometric embeddings can reduce the two entrywise objectives beyond all choices of axes in the joint image. The plane argument's reduction to two dominant classes relies on the rank-two trace bound.
