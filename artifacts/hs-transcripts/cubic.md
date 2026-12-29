# A row count from squared entries of the residual projector

Consider deterministic identification by scalar probes with unrestricted computation. All acquisition reads count. With previous observations the bounds below are **additional** costs. Write $L=\ln(2d)$.

Let $\mathcal R\subseteq\{\pm1\}^d$ be any known set of possible rows. Let $P$ be the orthogonal projector onto a space containing their differences. For every distinct pair let $S$ be the set of positions where the two rows differ. Suppose
$$
             \sum_{j,k\in S}P_{jk}^2\le b |S|.                       \tag{1}
$$
Only the actual difference sets need to satisfy this bound. The maximal diagonal entry of $P$ always works since $\sum_k P_{jk}^2=P_{jj}$. For a singleton family use $b=0$.

**Row bound.** The log count in any Hamming ball of radius $r$ centered at a member is $O(brL)$. Thus deterministic identification costs $O(dbL)$ probes in $O(L)$ batches by the [local-count tree](../kh-sprint-2026-12-19/h1/local_tree.md), taking fractional radius $r/d$. A family with at least two members satisfies $b\ge 1/d$ as seen below.

**Table bound.** Apply this to each row of a raw sign Hadamard, allowing different $P_i,b_i$. Let $W$ contain the differences of all possible columns, with projector diagonals $w_i$. One may identify the table with
$$
                        O\left(dL \sum_i w_i b_i\right)              \tag{2}
$$
probes in $O(L)$ batches. In fact take row pivots of $W$ in increasing order of $b_i$, keeping a position whenever it increases the restriction rank. At each prefix the number kept is at least the sum of its $w_i$, since that is the trace of a principal submatrix of a projector whose eigenvalues are in $[0,1]$. The final totals coincide. Summation by parts bounds the sum of retained costs by the displayed expression. Identify these rows in parallel. They determine every column. One can also transpose the argument or use the cheaper elementary cost $\operatorname{rank}P_i$ on any row, by taking pivots within that row.

The bound applies at every transcript. Upon identification a shared mask at the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) exists by the fair-sign tail and union bound and can be found by enumeration. There is no near-linear arithmetic conclusion.

## Proof of the row bound

Fix a center $a\in\mathcal R$. Write $p_j=P e_j$ and form the linear map to symmetric matrices
$$
 T(z)=\sum_j a_j\langle p_j,z\rangle p_j p_j^\top,\qquad
 R=\sum_j T(e_j)^2 .
$$
The trilinear form $x^\top T(z)y$ is symmetric in all three arguments. For a row $c$ in the ball put $f=(a-c)/2$, with support $S$. Then $Pf=f$, $\|f\|_2^2=|S|\le r$, and the signs give $a_j f_j=f_j^2=1_S(j)$. Consequently
$$
 T(f)=P\operatorname{diag}(1_S)P,\qquad T(f)f=f,\qquad
 f^\top R f=\|T(f)\|_F^2=\sum_{j,k\in S}P_{jk}^2\le br .              \tag{3}
$$
For the third equality use $T(e_j) f=T(f)e_j$. If $f\ne0$, the squared Frobenius norm is at least one by the eigenvector identity.

Take $b>0$, $Q=(I+R/b)^{-1/2}$. For each such $f$,
$$
 \|Q^{-1}f\|_2^2\le2r,\qquad
 \langle g,f\rangle=f^\top T(g) f
     \le 2r\|Q T(g)Q\|_{\rm op}.
$$
For standard Gaussian $g$ the coefficient matrices $H_j=Q T(e_j)Q$ satisfy
$$
             \sum_j H_j^2\preceq Q R Q\preceq bI
$$
since $Q^2\preceq I$. Thus the expected maximum of $\langle g,f\rangle$ is $O(r\sqrt{bL})$.

Here is the matrix estimate for completeness. Write $Y=\sum_j g_j H_j$. Gaussian integration by parts in $\mathbb E\operatorname{tr}Y^{2m}$ gives a sum over $j$ and $a'=0,\ldots,2m-2$ of
$$
      \mathbb E\operatorname{tr}(H_jY^{a'}H_jY^{2m-2-a'}).
$$
Each trace is bounded above by $\operatorname{tr}(H_j^2 Y^{2m-2})$. In an eigenbasis of $Y$, bound each product of two eigenvalue powers by the weighted arithmetic mean of the two absolute powers of degree $2m-2$, with weights proportional to the exponents. The squared entries of $H_j$ are symmetric. At $m=1$ equality holds. Iteration gives $\mathbb E\operatorname{tr}Y^{2m}\le d(2m b)^m$. Taking the $2m$-th root at $m=\lceil L\rceil$ gives the estimate.

In a maximal packing at pairwise Hamming distance greater than $r/2$, the corresponding $f$ are separated by Euclidean distance greater than $\sqrt{r/2}$. For a packing of $N\ge2$ points, the expected maximum is at least $c_0\sqrt{r\ln N}$ by Gaussian comparison with independent normals of variance $r/4$. Indeed, comparison follows by interpolating between the two centered Gaussian vectors and using the smooth maximum $\tau^{-1}\ln\sum_j\exp(\tau x_j)$. Gaussian integration by parts gives the derivative along linear covariance interpolation as $\tau/4$ times the expected sum of the increments in pairwise squared distances weighted by products of the two softmax weights. This is nonnegative. Let $\tau$ tend to infinity. The independent lower bound follows from the normal tail at half a standard deviation times $\sqrt{\ln N}$, with bounded $N$ covered by the two-point bound.

Thus $\ln N=O(brL)$, also true for $N=1$. The packing covers the ball by balls of radius $r/2$ at its members. Iterate until radius less than one. Summing the geometric series of log counts proves the claim. As a small equality case in (3), two opposite rows with $P=aa^\top/d$ have a single nonempty difference set of size $d$ and $b=1/d$.

## After fixing action

Suppose all surviving tables agree on $U$, let $V=U^\perp$, $n=\dim V$, $W=(AU)^\perp$ for any survivor $A$, and $P=P_V$. Every row difference lies in $V$ and every column difference in $W$. In row $i$ every difference set has size at most $d w_i$. Indeed the projection of each possible row onto $V$ has norm $\sqrt{d w_i}$, and the half-difference lies in $V$. Therefore
$$
 b_i=\min\left\{\max_j P_{jj},\
        (\max_j P_{jj})^2+d w_i\max_{j\ne k}P_{jk}^2\right\}
$$
works for $d>1$. For example if both maximal projector diagonals are $\widetilde O(n/d)$ and $|P_{jk}|=\widetilde O(\sqrt n/d)$ off the diagonal, (2) costs $\widetilde O(n^3/d)$. This is near-linear up to $n=\widetilde O(d^{2/3})$ without controlling the dimension of the span of [coordinatewise products](residual.md#reapplying-the-bound-after-fixing-action). The example below uses (1) directly even though a global off-diagonal bound would lose a power.

Under the [fixed-table support condition](pooling-tail.md#a-tail-sufficient-for-deterministic-identification), one can stop that procedure as soon as $n\le d^{3/4}$. Prior acquisition costs $\widetilde O(d^{5/4})$. **If** the preceding diagonal and off-diagonal bounds hold then, or more generally $\sum_i w_i b_i=\widetilde O(d^{1/4})$, the same cost suffices for deterministic identification. The support condition alone gives no such estimate here. With a coordinate residual space, one varying coordinate can already have projector diagonal one and (1) may give $b_i=1$.

## An example with both product spans large

Let $q$ be a power of two, $d=q^4$ and $n=q^3$. Use the raw Walsh table $A$ with input $(r,u,v)$ and output $(\alpha,a,y)$ over $\mathbb F_q$, with $v,y\in\mathbb F_q^2$. The sign is $\chi(\alpha r+a u+y\cdot v)$ for a nontrivial additive character. Choose distinct $z_r\in\mathbb F_q^2$ and a linear map $T$ of $\mathbb F_q^2$ without eigenvalues over $\mathbb F_q$, for instance multiplication by an element outside $\mathbb F_q$ in its quadratic extension.

Use the orthonormal vectors indexed by $r,b$ with $b\in\mathbb F_q^2$,
$$
 g_{r,b}(r',u,v)=q^{-1}1_{r'=r}1_{u+(Tb)\cdot v=t_{r,b}}
                  \chi((b+z_r)\cdot v).
$$
Their images $h_{r,b}=A g_{r,b}/\sqrt d$ equal
$$
 q^{-1}\chi(\alpha r+a t_{r,b})\,1_{y=b+z_r+aTb}.
$$
This follows by summing the character over $v$. Within each $r$ the lines in $(a,y)$ partition the space by invertibility of $I+aT$. Different $r$ give orthogonal input vectors by disjointness, so the two lists are orthonormal.

Set $V=\operatorname{span}\{g_{r,b}\}$, $W=AV$, and promise only agreement with $A$ on $V^\perp$. There are at least $2^n$ possibilities. Independently negate the action on any chosen $g_{r,b}$. Each change flips the signs exactly on $\operatorname{supp}(h_{r,b})\times\operatorname{supp}(g_{r,b})$, since on this rectangle $\sqrt d\, h_{r,b}g_{r,b}^\top$ agrees with $A$. These rectangles are pairwise disjoint. The learner allows **all** sign Hadamard completions under the action promise.

Take $q\ge2$ and use the identification $\mathbb F_q^2=\mathbb F_{q^2}$ to set
$$
                   t_{r,b}=N(b)=b^{q+1}.
$$
As a quadratic extension norm this is an anisotropic quadratic form over $\mathbb F_q$. Its polar form is nondegenerate since $\mathcal B(x,y)=x^q y+x y^q$ vanishes for fixed nonzero $x$ precisely on the line through $x$. Thus adding any linear functional to $N$ translates it up to an additive constant. Each input position belongs to at most $q+1$ supports, by the equation of degree $q+1$ after translation. A distinct pair in one slice $r$ belongs to at most two common supports. For distinct $v$ the difference gives a nontrivial affine linear equation on $b$ and $N$ has nonzero quadratic coefficient on every line. At equal $v$ the equations for different $u$ are inconsistent.

The input projector $P$ is block diagonal in $r$, with diagonals $O(1/q)$ and off-diagonals $O(1/q^2)$. In one slice the projection of row $A_i$ onto its $g$-span is **exactly $A_i$ restricted to one plane**, since just one $h_{r,b}$ is nonzero at that output in this slice and the corresponding rectangle agrees with $A$. The slice half-difference $f=(A_i-B_i)/2$ for a survivor $B$ belongs to this span. We have $\|f\|^2=\langle A_i,f\rangle$ by the sign constraint, using zero extension. Replacing $A_i$ in the inner product by its projection counts exactly the changes in that plane. Consequently **all changes in the slice are inside it**.

This gives $b_i=O(1/q^2)$ in (1) since any pair of survivors differs on at most $q^2$ positions per slice in row $i$. It gives $O(dqL)$ in (2), with an extra factor $q$ since $\sum_i w_i=q^3$. This loss is real in that estimate. Each row permits a change on a whole plane by one negation, forcing $b_i\ge1/q^2$ by (3). The much stronger conclusion below uses the phases inside the planes.

Both $\operatorname{span}(V\odot V)$ and $\operatorname{span}(W\odot W)$ have dimension $\Omega(d)$. For the first, this dimension equals the rank of $F=(P_{jk}^2)_{jk}$, the Gram matrix of $p_j\otimes p_j$. Its trace is at least $n^2/d=q^2$, and $\|F\|_F^2=O(d/q^4+q^7/q^8)=O(1)$. Apply the trace-rank inequality. For the second, through any fixed $(a,y)$ the corresponding lines at two distinct $r,s$ have different directions since $z_r\ne z_s$ and $T$ is invertible. Their only common point is $(a,y)$. Products of the corresponding $h$ vectors therefore give every character $\chi(\alpha(r+s))$ with $r+s\ne0$ on each such point, up to a nonzero constant. This gives at least $(q-1)q^3$ independent vectors.

### Exact classification by the phases

Fix the slice $r$ and the active plane with label $b_0$. Suppose $\sum_b c_b g_{r,b}$ is supported on that plane. Its Fourier sum in $u$ at frequency $a$ must be its frequency-zero sum times $\chi(a(N(b_0)+(Tb_0)\cdot v))$. Compare frequencies in $v$ and use invertibility of $I+aT$. For $M_a=I+aT$ and $D_w=N(b_0+w)+N(b_0)$ this gives
$$
            c_{b_0+M_a w}=\chi(aD_w)c_{b_0+w}.
$$
Indeed the term with $b=b_0+w$ at frequency $a$ has $v$-frequency $b_0+z_r+aTb_0+M_a w$ and coefficient proportional to $\chi(aN(b_0+w))c_{b_0+w}$.

Suppose $c_{b_0+w}\ne0$ with $w\ne0$. Applying the identity in the two orders allowed by $M_a M_c=M_c M_a$ forces, for **every** $a,c$,
$$
  1=\chi\big((a+c)D_w+cD_{M_a w}+aD_{M_c w}\big)
   =\chi\big((c a^2+a c^2)N(Tw)\big).
$$
The last equality expands $D_{M_a w}=D_w+a \mathcal B(b_0+w,Tw)+a^2 N(Tw)$. The transitivity argument just below now makes every noncentral coefficient nonzero. For $q\ge4$, fix distinct nonzero $a,c$ and replace $w$ by $s w$ for each nonzero $s$. The last character argument runs over all nonzero field elements since $N(Tw)\ne0$ and squaring is bijective, contradicting nontriviality. For $q=2$ the map $I+T$ is invertible without a nonzero fixed point, so it cycles the three nonzero vectors. Multiplying the three coefficient relations around the cycle gives a sign of $\chi(\sum_{w\ne0}D_w)=\chi(\sum_b N(b))=\chi(1)=-1$, also impossible. Thus the intersection with the plane support is exactly the line spanned by $g_{r,b_0}$.

Consequently the sign constraint forces either no change or the entire active plane in each row slice. Orthogonality of the $g$'s now implies $B g_{r,b}/\sqrt d$ is supported on the line of $h_{r,b}$ and agrees with it up to pointwise signs. It belongs to $W$ by the action promise. At every fixed $(a,y)$ the characters in $\alpha$ separate the different slices $r$, with just one $b$ per slice. Thus if a linear combination of $h$'s vanishes there for every $\alpha$, all coefficients belonging to lines through that point vanish. A vector in $W$ supported on the given line must be proportional to $h_{r,b}$, since the other lines are distinct and of the same length. Norm fixes the scalar to be a sign.

This proves there are **exactly $2^n$ completions**. One entry from each disjoint rectangle identifies the completion in $n=q^3$ probes in one batch. Since the entries are binary this depth is optimal for identification.

### If the offsets are arbitrary

For arbitrary $t_{r,b}$ the same support argument works with $D_w=t_{r,b_0+w}+t_{r,b_0}$. The permutations $w\mapsto M_a w$ generate a transitive action on nonzero $w$. For noncollinear $w,u$ solve $w+aTw=u+cTu$, possible by independence of $Tw,Tu$. Connect collinear vectors through a third, noncollinear one. The coefficient relation therefore determines all coefficients except the central one from a single coefficient away from the center. Thus the subspace supported on a given active plane has dimension at most two for **any** offsets. Each row difference space has dimension at most $2q$ from its $q$ slices. Select $n$ pivot rows for $W$ and at most $2q$ pivot entries for each of their row difference spaces. This identifies every survivor in at most $2qn=2d$ probes in one batch. Computation between probes is unrestricted here.

The exact count above can fail for other offsets. When all offsets in one slice are zero, $\sum_b g_{r,b}=q e_{(r,0,0)}$. For $v\ne0$ the forms $b\cdot v$ and $(Tb)\cdot v$ are independent since $T^\top$ has no eigenvalues over the base field, so the sum vanishes. At $v=0$ only $u=0$ contributes. A negation of that one physical column preserves the fixed action. It differs from every union of rectangles, since each nonempty union changes at least $q^2$ columns.

### Charged action and a mask without learning the flips

Return to the norm offsets.

The classification also gives a [linear circuit](../kh-sprint-2026-12-19/h1/circuit.md) of size $\widetilde O(d)$ after these probes. Put $H=A/\sqrt d$ and let $Y$ have the $h_{r,b}$ as columns. For each set of chosen signs $\epsilon_{r,b}$ the normalized completion is
$$
        B/\sqrt d=(I+Y\operatorname{diag}(\epsilon_{r,b}-1)Y^\top)H .
$$
Both $Y$ and $Y^\top$ use $\widetilde O(d)$ arithmetic. For $Y^\top$ first transform the $\alpha$ coordinate at each $(a,y)$, then for each $(r,b)$ sum the resulting entries at $(r,a,z_r+(I+aT)b)$ over $a$ with multipliers $q^{-1}\chi(aN(b))$. This last part uses $q^4=d$ terms. Reverse the additions and multiplications for $Y$. Rectangles have immediate representatives, for example $v=0$, $u=N(b)$, $\alpha=a=0$, $y=b+z_r$. The field operations and the binary character transforms, also for $H$, are implementable in polylogarithmic work per entry using the public binary field presentation. Thus the circuit and all setup give charged sharp selection for arbitrary banks under this promise.

For the one flat input take
$$
                   s(r,u,v)=\chi(ru+v_1v_2).
$$
Then $Hs$ has all magnitudes one, by summing first in $u,v_2$. Moreover $|g_{r,b}^\top s|=1$ for every $r,b$. Substituting $u=N(b)+(Tb)\cdot v$ leaves a linear term plus $v_1v_2$ in the two-dimensional character sum and the scale is $1/q$. Each output sees just one $b$ for each of the $q$ slices, with $|h_{r,b}|=1/q$. At $r=a$ the active label satisfies $b+z_a+aTb=y$, giving $g_{a,b}^\top s=\chi(aN(b)+y_1 y_2)$ and $h_{a,b}(i) g_{a,b}^\top s=(Hs)_i/q$ for row $i=(\alpha,a,y)$. This slice can only decrease the signed baseline. The ratio to $(Hs)_i$ is therefore between $-1$ and $1+2(q-1)/q$. Thus this mask gives robust normalized peak at most $3-2/q$, below the HS threshold even at $q=2$, with **no probes** given the action promise. It keeps this guarantee up to the additive $\ell_1$ change in normalized input for nearby directions.

The gap between signing and learning here is conditional on knowing the fixed subspace action. The action is not given in the raw unrestricted problem. Controlling the projector mass in (1) while acquiring action remains open.
