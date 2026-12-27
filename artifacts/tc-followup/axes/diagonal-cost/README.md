# A second lower bound in a prescribed output basis

Consider the [shared ternary weight](../../papers/shared.md). Holding the output axes fixed still permits every private rotation. A cost computable from the oriented output Gram alone charges the complement of its image. It can improve on the row-length estimate. The estimate applies to all singular spectra. The [open question](../../plans/weighted-planes.md) involves the same axes serving both products.

Let $M$ be any finite real rectangular matrix in the given axes. Write $B=(MM^\top)^{1/2}$, $P$ for its image projection and $p_i=P_{ii}$. Define
$$
 h(z)=\frac{\sqrt{1-z}}{1+\sqrt{1-z}},\qquad
 T=\operatorname{diag} h(p_i).
$$
Then
$$
 \boxed{\quad e(M)=\|M\|_{1,e}-\|M\|_*\ \ge\ \operatorname{tr}(TB).\quad}       \tag{1}
$$
Equality holds exactly when the nonzero columns have disjoint supports, each with at most two coordinates. Equality for *some* private rotation is therefore a condition on the Gram. After a coordinate permutation its nonzero blocks must have rank one and size at most two. Such factorizations of the same Gram at the same width differ only by a private orthogonal transformation, by extending an isometry on the row span.

With mean-correct integer products the actual excess distortion is at least $e(M)$. For $M=LC_iR_i^\top$ compute (1) directly from $LC_iC_i^\top L^\top$. In particular, if the other product has simple output spectrum, attaining its separate nuclear floor fixes those axes up to signs and permutation by [the equality argument](../../../tc-overnight/shared/theory/nuclear-axes.md). No search over private axes is required to evaluate the bound. Computing a spectral decomposition and any proposed transformations must still be charged. The bound itself requires no new transmitted fields.

## Consequence for two matrices

For a projection $P$ let $D(P)=\sum_i\sqrt{p_i}-\operatorname{rank}P$. Write $a$ for the smallest positive singular value of nonzero $M$. Since $B\succeq aP$,
$$
 e(M)\ \ge\ \operatorname{tr}(TB)\ \ge\ a\sum_i p_i h(p_i)=aD(I-P).
$$
Also $\|M_{i,:}\|_2\ge B_{ii}/\sqrt{p_i}$ at positive $p_i$, by applying Cauchy to $B e_i$ and $Pe_i$. The row bound gives $e(M)\ge aD(P)$. Averaging yields $e(M)\ge aH(P)$ with $H(P)=(D(P)+D(I-P))/2$. For two matrices with images $P,Q$ apply the [one-threshold inequality](../complement/README.md) to obtain
$$
 e(M_1)/a_1+e(M_2)/a_2\ge H(P)+H(Q)\ge F(P,Q).
$$
Here $F$ sums cosine plus sine minus one over the ordinary principal angles. This gives a short proof of the linear, least-scale lower bound for two products. The [existing deterministic theorem](../../../tc-overnight/shared/theory/nonflat-spectra.md) gives more for the hard budgets. The improvement in (1) is the dependence on the full positive operator in the chosen basis. It does not justify adding the costs of multiple nested subspaces. In fact the integral of $H$ [can exceed the entire price](../complement/README.md#a-failed-integral-in-rank-five).

## A column estimate

For any unit vector $t$ in the image of $P$ put $z_i=t_i^2$ and $T_0=\operatorname{diag}h(z_i)$. The two useful facts are
$$
 \|t\|_1\ge 1+t^\top T_0t,\qquad
 1+t^\top T_0t\ \ge\ \|P(I+T)t\|_2+\tfrac7{16}t^\top(T_0-T)t .        \tag{2}
$$

For the first subtract the two sides. The result is the sum of $g(z_i)=\sqrt{z_i}-\sqrt{1-z_i}+1-2z_i$. This function is strictly concave between zero and $1/2$, vanishes at both endpoints and satisfies $g(1-z)=-g(z)$. If one mass exceeds $1/2$, combine the other masses by subadditivity on $[0,1/2]$. In every case equality requires and suffices that at most two masses are positive.

For the second put $d(z)=1/2-h(z)$, $R=P-tt^\top$ and $\Delta=t^\top(T_0-T)t$. We have $p_i\ge z_i$, $R$ is a projection and $\Delta\ge0$. For $z<1$ with $s=\sqrt{1-z}$,
$$
 d'(z)=\frac1{2s(1+s)^2},\qquad
 \frac{d(z)^2}{d'(z)}=\frac{z^2s}{2(1+s)^2}\le\frac{z^2}8 .
$$
The derivative is increasing. A mass one gives (2) directly. Otherwise use the triangle inequality and Cauchy to get
$$
 \begin{aligned}
 \|RT_0t\|_2
 &\le\sum_i d(z_i)|t_i|\sqrt{p_i-z_i}\\
 &\le\sqrt{\sum_i d(z_i)^2/d'(z_i)}
          \sqrt{\sum_i z_i d'(z_i)(p_i-z_i)}
 \le\sqrt{\Delta/8}.
 \end{aligned}
$$
Here $Rt=0$ and $\|Re_i\|^2=p_i-z_i$. The other part obeys $\|R(T-T_0)t\|_2\le\sqrt{\Delta/2}$ since all diagonal differences have magnitude at most $1/2$. Therefore $\|RTt\|_2^2\le9\Delta/8$. The component of $P(I+T)t$ along $t$ is $1+t^\top Tt\ge1$. Rationalizing its norm adds at most $9\Delta/16$ to that component, proving (2).

Now apply (2) to each nonzero normalized column of $M$. The sum of the transformed column lengths dominates $\|P(I+T)M\|_*$. Test this nuclear norm against the polar partial isometry $W$ of $M=BW$, where $WW^\top=P$. This gives
$$
 \|M\|_{1,e}\ge \|P(I+T)M\|_* \ge
 \langle W,P(I+T)M\rangle = \operatorname{tr}B+\operatorname{tr}(TB).
$$
At equality each column direction has at most two coordinates and $\Delta=0$. Strict decrease of $h$ forces $p_i=z_i$ on its support. Hence $Re_i=0$ on that support. Any other column direction meeting it must then coincide up to sign, since it also has its squared entry equal to $p_i$. Collinear nonzero columns are impossible at equality with the nuclear norm, as combining them into one rank-one summand strictly lowers the sum of column lengths. Conversely disjoint columns on at most two coordinates give equality by the first scalar identity.

## Example and boundary

Use unit directions $(1,-1,0)/\sqrt2,(1,1,-2)/\sqrt6$ on the three-coordinate plane of sum zero, at scales $1,1/2$. All $p_i=2/3$. Equation (1) gives $3(\sqrt3-1)/4>0.549$, versus a least-scale complementary bound $(\sqrt3-1)/2$ and the actual row bound $2\sqrt{13/24}+1/\sqrt6-3/2<0.381$. The three-coordinate plane has no disjoint two-column representation of the required form, so (1) is strict for every private rotation. On two coordinates with column $(4,3)/5$ the bound is exactly $2/5$. At full output rank it is zero, even if the oriented Gram has nonzero off-diagonal entries.

Can the complementary cost at the bottom scale be retained when charging the leading singular line by the [separate clipping proof](../polar-support/README.md)? That would price one exceptional singular value in each list for arbitrary principal angles.

From the project root with Python 3.11, run `python3.11 -B artifacts/tc-followup/axes/diagonal-cost/check.py`. The [exact checks](check.py) verify the stated examples and stress (2) on rational frames.
