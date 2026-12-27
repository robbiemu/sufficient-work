# A linear bound from the second floor

**Supported.** This internal Codex audit checks the [transport proof](../rank-endpoint/transport.md) in the [revision](../rank-endpoint/SHA256SUMS) beginning c299ac08dfd3. The [inputs](inputs.sha256) pin the proof itself at 7fb89da609dc. I used the [shared ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) with two bits per scalar, one reused weight draw, uncharged real axes, in-range adjacent rounding and $s_i=\|C_i\|_{\rm op}\le1$. Require both product means given the mode. A two-mode implementation supplies both sets of axes and one mode bit.

Take $N_i=\|C_i\|_*-\|C_i\|_F^2$. The first product $C_1$ has shape $m\times n_1$ and rank $q$. Here $k$ counts active private columns after compression. For nonscalar $H_2=C_2 C_2^\top$ use the smallest distinct eigenvalue spacing $g$ on the full output space, including zero when present. The [certificate (1)](../all-ranks/near-floor.md) must hold for **every** pair of orthogonal axes with the second Gram diagonal. For any $B\ge N_2$, $D_2\le B$ implies

$$
D_1\ge\max\{N_1,L_0-(1+\sqrt2)\sqrt{2mk}\,s_1s_2(B-N_2)/g\}.
$$

## Proof checks

* In each mode, integer product outputs and their means give $D_i+\|C_i\|_F^2\ge\|LC_iR_i^\top\|_{1,e}$. For a unit column of 1-norm $l$, the off-diagonal outer product has nuclear norm bounded by $l^2-1$, $l^2/2$, and $2$. For the middle estimate its only possible positive eigenvalue satisfies $1\le l/(2\sqrt\lambda)$ by the eigenvector equation. Splitting at $\sqrt2,2$ gives the [column estimate](../../axes/stability.md#a-sharp-cost-certificate) after rescaling and summing. The column Euclidean norms sum to at least the nuclear norm.
* Permute the common rows together. For $H=LH_2L^\top$, ordered diagonal $D$ and ordered eigenvalue matrix $\Lambda$, the squared eigenvector entries give the partial-sum inequalities. Thus $\operatorname{tr}((\Lambda-D)D)\ge0$. Expanding squares gives $\|H-\Lambda\|_F^2\le2\|H-D\|_F^2\le\|H-D\|_*^2$ by zero trace of $H-D$. Each assigned eigenspace has exactly its multiplicity in coordinates, even when ties straddle a cut. For its projector $P_j$, $\|(H-\Lambda)e_j\|\ge g\|(I-P_j)e_j\|$ by spectral expansion. Principal frames extend across zero singular values. Summing $2(1-\cos\theta)\le2\sin^2\theta$ gives $\|W-I\|_F\le\sqrt2\|H-D\|_*/g$. The replay includes a completely tied diagonal with a right principal angle.
* For rank $q$ the unit column outer products lie in dimension $q(q+1)/2$. A dependence has zero coefficient sum by trace. The feasible weight interval has two finite endpoints, and concavity gives an endpoint with a vanishing column and no greater cost. Preserving the row Gram permits an orthogonal private rotation. Hence $k=\min(n_1,q(q+1)/2)$ suffices. For $q\le3$ the [reflection](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection) gives $k=q$ since $q(1-a)/(1+a)\le1$ at $a\ge1/2$. These changes only compare entrywise costs. Multiplication by $W^\top$ changes that cost by at most $\sqrt{mk}\,s_1\|W-I\|_F$. Apply (1) there and average the affine inequality across modes.

## Examples and scope

The [six-axis example](../all-ranks/rank-two-endpoint.md#a-strict-gap-example-with-unequal-nonzero-angles) has two anisotropic private eigenbases. Aligning the longer projected column minimizes each block cost. In the [angular derivative](../../../tc-overnight/shared/theory/nuclear-axes.md#private-right-rotations-and-the-common-axis-tradeoff) the numerator factor $Q$ decreases to $2r(1-r)>0$ for $r=1/4,2/3$ and the denominator increases. The increasing concave cost composed with distance to each basis is therefore concave between candidates. The competing squared terms are $169/5<11881/265$, giving $L_0=(15+13\sqrt5)/40>11/10$. The unscaled first private Gram has trace 32 and determinant 204, giving $s_1<5/8$. With $g=1/4$, $m=6$, $k=2$ the slope is below $125/4$. At $B=201/400$ the allowed excess over $N_2=1/2$ is $1/400$, forcing $D_1>327/320$. The replay also verifies an attainable saving $3005/4000004$ at excess $1998/1000001$.

For the [plane family](../rank-endpoint/transport.md) with the **exact** endpoint as $L_0$, the first saving is $6/\sqrt{10}-3/2>0$ and the second excess divided by $g$ tends to $1/2$. Thus the inverse-gap order is necessary uniformly. A loose certificate such as $N_1$ can have zero slope.

**Boundary case.** Averaged means after undoing the axes are insufficient. Take $A=I_2/2$, $B_i=u_i/2$, $u_1=e_1$, $u_2=(3,4)^\top/5$. Choose either task $i$ uniformly, rotate $Lu_i=e_1$ and use $G=L^\top$. For a fair bit $Z$ take $U=ZI_2$, $V_i=Ze_1$ and $V_j=(1-Z)W_j$ for the other task, with $W_j$ rounded adjacently from $Lu_j$ independently of $Z$. Every coefficient has the required marginal. Each restored product equals $u_t$ with probability $1/4$ and zero otherwise. Both losses are $3/16$. Under conditional product means, $D_2=3/16$ forces $Lu_2$ onto an axis, giving $D_1\ge(7/5)/4-1/16=23/80$, attained by the identity weight lift.

The sharp six-axis slope remains open. The broader [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also requires clipping, general coupling and code geometry, overload and transform costs. The [rational replay](check.py) tests finite examples. The upstream transcript matched exactly. Run from the repository root with Python 3.11.

~~~sh
R=artifacts/tc-followup/reviews
shasum -a 256 -c "$R/slope-check/inputs.sha256"
(cd "$R/rank-endpoint" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$R/rank-endpoint/check.py" | diff -u "$R/rank-endpoint/check.txt" -
python3.11 -B "$R/slope-check/check.py" | diff -u "$R/slope-check/check.txt" -
(cd "$R/slope-check" && shasum -a 256 -c SHA256SUMS)
~~~
