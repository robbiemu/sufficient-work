# Prescribing exactly which budgets have no best code

An interior failure of attainment can carry arbitrarily many independent choices. **Fix any finite list of distinct budgets $h_1,\ldots,h_t$ in $(0,1/2)$, with $t\ge1$. There is one finite source such that for every subset of the list a fixed routing on that source has precisely that subset of missing minima.** It has the same attainable budget domain, infimum function, index law, support, rate, conditional variances, individual conditional target lengths and local spectral data in every case. Even the original uncompressed source distribution is unchanged.

This extends the [single missing point](signed-forest.md#a-single-missing-optimum-in-the-interior) and the [equal-Gram stress examples](../../reviews/signed-face/review.md). Here all the choices are on one source. For bounded decoder entries we also locate, up to constants, the shrinking neighborhoods where the infimum curve must change.

## What can be optimized

Use $m=3,k=2,n_1=n_2=1$. The source supplies $X,Y_1,Y_2$, and the two targets are $XY_1,XY_2$. The shared index selects one public real $3\times2$ word $U$, and each private index selects one public real two-vector. Decode both products by ordinary multiplication using **the same** $U$. Losses $D_i$ are expected squared Euclidean errors. There is no clipping of the original factors, transform or second decoder. For each requested budget $D_2\le B$ allow arbitrary fixed finite real entries in the books, with no per-draw remapping. The sender maps are fixed for that problem. The final section imposes an additional bound on every decoder entry. This is a vector codebook example within [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).

Let $N=6t+3$. There are $p=2t+1$ possible weight indices, $N$ first indices and two second indices. The rate is $\lceil\log_2 p\rceil+\lceil\log_2 N\rceil+1$ bits each use. Charge $6p+2N+4$ public real entries. The public routing, including the choice of subset, is fixed before use. It can be specified by $t$ bits in addition to the common source description. There is no claim that real entries have short binary descriptions.

## A single distribution

Write $e_0,e_1,e_2$ for orthonormal standard output axes. Put $c_i=\sqrt{2h_i}$ and $s_i=\sqrt{1-2h_i}$. There is one main shared label $S$ of mass $1/2$. At this label, the first target is taken uniformly from **positions** in a list of $N$ unit columns. The second is always $e_1$. For each $i$ and each sign $\sigma\in\{-1,1\}$ include the three columns
$$
      a_{i\sigma}=c_i e_1+\sigma s_i e_2,\qquad
      g_{i\sigma}=s_i e_1-\sigma c_i e_2,\qquad e_0 .
$$
Complete the list with two copies of $e_0$ and one $e_2$. Each triple is orthonormal. There are $2t$ further shared labels $T_{i\sigma}$ of mass $1/(4t)$ each. Their two targets are $e_0,e_1$.

Call the designated first slot of each triple the shared slot. For an enabled $i$, route $a_{i\sigma}$ to that slot. For a disabled $i$, swap its routing with the $e_0$ in that same triple. The other positions go to their assigned slots. On $T_{i\sigma}$ use the same shared first slot, regardless of the swap. Use one second slot $b$ on every $S$ draw and one $z$ on all $T$ draws. Thus the actual routing changes at $S$ but the joint distribution of transmitted labels does not. This is one large star and an isolated second slot. Each small neighborhood meets each component once. The [forest graph and frequency checks](forest.md#precheck) and the [spare-slot test](routing-count.md#model-and-precheck) pass. The strict positivity check in the positive-mean theorem fails.

To realize this with deterministic separate encoders, assign a distinct positive integer $\gamma$ to each of the $N+2t$ source atoms. With that atom's targets $f,g$ take
$$
                X=\gamma[f,g],\qquad Y_1=u/\gamma,\qquad Y_2=v/\gamma
$$
for the standard private axes $u,v$. Each local input determines the atom from its length. This deliberately informative source allows the required fixed maps. The decoder still receives only the three fields. The example concerns optimization of the books **under each fixed routing**. If the encoder can also be optimized, choosing the disabled assignment everywhere avoids this obstruction on this law.

## A common sharp lower bound

Every conditional mean has length one and the two irreducible variances vanish. The main weighted matrices are
$$
 H_1=\frac{1}{2N}\operatorname{diag}(2t+2,2t,2t+1),\qquad H_2=\tfrac12 e_1e_1^\top .
$$
At price $\lambda=1/N$ the largest eigenvalue of $H_1+\lambda H_2$ is on $e_0$ and the other two tie, lower by $1/(2N)$. The rank-two projection bound gives
$$
       D_1+\lambda D_2\ge (2t+1)/(2N),\qquad D_1\ge t/N .
$$
Indeed project each target onto a plane containing the shared range at $S$. The residual weighted loss equals the trace missed by that plane plus the squared differences from the projections. Drop the nonnegative small-row terms. This gives the two bounds, the second at price zero.

Negative budgets are infeasible. At every nonnegative budget the exact first **infimum** is
$$
            F(B)=\frac{2t+1-\min(2B,1)}{2N}.
$$
For the construction set $\sin^2\phi=\min(2B,1)$, $0\le\phi\le\pi/2$, and $w=\cos\phi\,e_1+\sin\phi\,e_2$. Project the $S$ targets onto $\operatorname{span}(e_0,w)$. The second loss is $\sin^2\phi/2$, and the first is $F(B)$ if every $T$ target is exact.

Use $U_S=[e_0,w]$, with the private vectors given by projection coordinates. This sets $b=\cos\phi\,v$. Give the extra second slot $z=u+v$. On a disabled row the common first slot is $u$ and we can set $U_T=[e_0,e_1-e_0]$. On an enabled row the common first slot is $a v$ with $a=c_i\cos\phi+\sigma s_i\sin\phi$. When $a\ne0$, take
$$
                        U_T=[e_1-e_0/a,\ e_0/a].
$$
This decodes both $T$ targets exactly. When $a=0$, replace it in the private slot and this formula by any small $\delta>0$. This costs $\delta^2/(2N)$ and leaves the second loss unchanged. Thus $F$ is sharp on the entire domain.

Equality at $0<B<1/2$ requires $D_2=B$, an optimal plane containing $e_0$, exact projected main predictions and exact small predictions. Every such plane has the form above allowing either sign for the $e_2$ component of $w$. The main predictions span the plane, forcing $U_S$ injective. At $B=h_i$ exactly one of the two signed $a_{i\sigma}$ projects to zero for each possible plane. If $i$ is enabled, its private vector must be zero, which cannot give $e_0$ on the associated small row. Away from these enabled values all required coefficients are nonzero. The construction covers both endpoints, the entire tail and every disabled value. This proves the claim. Even the loss of an optimizer at one specified point cannot be inferred from the output Grams $H_1,H_2$ and rate alone. Slot-by-slot column inner products can distinguish the assignments.

## Entry cap and the size of each affected neighborhood

Now require every decoder entry to lie in $[-A,A]$, $A\ge1$. This is a compact problem. Let $F_A$ be its minimum. Let $E$ be the enabled budgets and $d=\mathrm{dist}(\min(B,1/2),E)$, using $+\infty$ for the empty set. For every $B\ge0$,
$$
 0\le F_A(B)-F(B)\le \frac{t}{N}(A^{-2}-2d)_+^2 .              \tag{2}
$$
Use $U_S=[e_0,w]/A$ and multiply every private vector by $A$. Before multiplying, increase each enabled shared coefficient of magnitude below $A^{-2}$ to magnitude $A^{-2}$, preserving its sign when nonzero. Divide the corresponding $U_T$ using the adjusted coefficient by $A$, and divide each disabled $U_T$ by $A$ too. These maps stay within the entry cap. Their small predictions are exact. Write $\sin\phi_i=c_i$. The smaller absolute coefficient of the two signs is $|\sin(\phi_i-\phi)|$. It is at least $2|h_i-\min(B,1/2)|$ by the difference of squares identity. Summing the possible squared corrections over the $2t$ slots proves (2).

Conversely fix an enabled $h=h_i$, let $\eta=\min(c_i,s_i)>0$ and $0\le B\le1/2$. Put $C=1/(2\sqrt{12N})$ and $L=2\sqrt{2N}+2N/\eta$. Then
$$
 F_A(B)-F(B)\ \ge\
 \min\left\{\frac1{32N},
       \left(\frac{(C A^{-2}-2|B-h|/\eta)_+}{L}\right)^2\right\}.       \tag{3}
$$
In particular the gap at $h$ is of order $A^{-4}$ and the interval around $h$ on which there must be a gap has width of order $A^{-2}$, with constants depending on the fixed source. For sufficiently large $A$ the intervals from different $h$ are disjoint and (2) confines the entire excess to intervals of that same order.

**Proof of (3).** Take a feasible code at excess $\epsilon=D_1-F(B)<1/(32N)$. Let $P$ be any plane projector extending the range of $U_S$. Write $M$ for the unscaled $3\times N$ target list in slot order, $V$ for the decoded private first book and $q=\|Pe_1\|^2$. The price gap is at most $\epsilon$. Decompose it into nonnegative terms as in the lower bound. With $r=\sqrt{2N\epsilon}<1/4$ this gives
$$
 \|(I-P)e_0\|\le r,\qquad \|U_S V-PM\|_F\le r,\qquad
               0\le B-(1-q)/2\le N\epsilon .
$$
The last bound **adds** second-budget slack and second prediction deficits, both charged with price $1/N$. Every small first prediction has error norm at most $\sqrt{4t\epsilon}<1/2$. The least nonzero singular value of $PM$ is at least $\sqrt{2t}$ by the displayed covariance. Thus $U_S V$ has two singular values above one. In particular $U_S$ is injective with range $P$ and least singular value at least $1/(\sqrt{2N}A)$, since $\|V\|_F\le\sqrt{2N}A$. Any shared first vector seen by a small row has length at least $1/(2\sqrt6 A)$, since its image has length at least $1/2$. Its main prediction has length at least $C A^{-2}$.

Take the plane basis $Pe_0/\|Pe_0\|$ and a perpendicular unit $x e_1+y e_2$. The first basis vector has perpendicular-to-$e_0$ length at most $r$. Thus $0\le q-x^2\le r^2$ and $|y^2/2-B|\le N\epsilon$. Write $\cos\psi=|x|$, $\sin\psi=|y|$, $\psi\in[0,\pi/2]$. For one of the two signs the target's second basis coordinate has magnitude
$$
 |\sin(\phi_i-\psi)|=\frac{|2h-y^2|}{\sin(\phi_i+\psi)}
              \le \frac{2|B-h|+2N\epsilon}{\eta}.
$$
Its first basis coordinate has magnitude at most $r$, and the prediction differs from projection by at most $r$. The main prediction is therefore bounded above by $2|B-h|/\eta+L\sqrt\epsilon$. Combining with the lower bound on its length proves (3).

The construction uses a linear scan of the public list and the requested budget, plus writing and verifying $O(t)$ constant-size words. Exact algebraic comparisons suffice on algebraic inputs. The cap estimates are two-sided bounds. The displayed capped code need not be optimal for finite $A$. Nothing establishes lower transfer time or limits on unrestricted encoders. [Exact checks](check_missing_budgets.py) · [Transcript](check_missing_budgets.txt)
