# Checking the larger near-flat range

**Supported.** This internal Codex AI review checks the [proposed refinement](../flat-charge/review.md#provisional-refinement-for-this-angle) against the [near-flat note](../../axes/polar-support/near-flat/README.md) and [plan](../../plans/weighted-planes.md). The [input list](inputs.sha256) pins the refinement at fbc86a26ca01 and its manifest at 02256d296bae.

Assume the two full active left frames satisfy $U^\top V=cI_h$ with $(c,s)=(4,3)/5$. Allow arbitrary output padding and rectangular private frames with orthonormal columns. At any positive prices included in $a,b$, put $m_i=\min(a_i,b_i)$. Then (P) holds whenever $m_{\max}/m_{\min}\le62/61$. The argument needs the common ordinary angle and excludes extra positive singular directions.

## Overlap and padding

Use the note's notation with $z_0=7/5$. Let $E=I-UU^\top$ and $F=I-VV^\top$. On the disjoint $H_V,H_U$ block,
$$
cP=(-F-VV^\top E^2)_{H_V,H_U}.
$$
The indicated rows of $F$ and columns of $E$ have squared Frobenius norms $D_V,D_U$ by idempotence. Since $V^\top EV=s^2I$, $\|VV^\top E\|_{\rm op}=s$. Thus $c\|P\|_F\le\sqrt{D_V}+s\sqrt{D_U}$. Transposing and exchanging tasks gives the reversed bound. In the note's sandwich of $c(I-W^\top W)$ the two positive semidefinite deficits cost at most $cD_H$ since $\|P\|_{\rm op}\le1$. The remaining terms give
$$
c\|P\|_*\le cD_H+s\|P\|_F(\sqrt{D_U}+\sqrt{D_V})+B_L.
$$
Averaging the Frobenius bounds gives the coefficient $1+s(1+s)/c^2=5/2$ on $D_H$ after division by $c$. This allows ties and empty blocks.

The [six-row test](check.py) has $\|P\|_*-(5/2)D_H=36991/5256250>0$. The low rows cover the difference. On row five the slack changes from $-324864/525625$ at artificial unit mass to $235008/525625$ at the actual mass $(17/145)^2$.

## Scalar endpoints

The note's $Q_j$ sum to $2(c+s)I$. The trace of the negative part of $w(I-W^\top W)$ is at most $w\|P\|_*$ by comparison with the symmetric off-diagonal block matrix. Including that charge, low rows cost at most $(75/4)g$ each by $xy\le5q$ and $g\ge(2/5)q+As\sqrt p(1-\sqrt p)$. On high rows sorted $x\ge y$, the negative coefficient $1/y-1/c$ when $y>c$ costs exactly $y(y-c)/c$ on its own term. The residual square costs at most $s(c-s)(1-x^2)/c$. Hence it suffices to show
$$
B=y(y-c)_+/c+K(1-x^2)\le\lambda g_0,\qquad K=23/20,\quad\lambda=305/12.
$$
Here $g\ge g_0=(z-s)(1+c-z)+2(xy-c)_+$. At fixed $x$, $\lambda g_0-B$ is strictly concave in $y$ on either side of $xy=c$ since $y(y-c)_+$ is convex. Check the ends of $[z_0-x,x]$ and the kink. At $z=z_0$ we have $y<c$ and $\lambda g_0>K$. On $x=y$ the quadratic coefficients before subtracting the convex term are $K-4\lambda,K-2\lambda<0$. The endpoint $x=1$ gives $\lambda s(1-c)>(1-c)/c$.

On $xy=c$ equality holds at $x=1$. Otherwise divide the gap by $1-x$ to get
$$
J(x)=\lambda(x+c/x-s)(1-c/x)-c/x^2-K(1+x).
$$
Since $1+s=2c$, $J'(x)=\lambda-K+[2\lambda c^2(1-x)+2c]/x^3>0$ for $0<x\le1$. Thus $J(x)>J(76/85)=273/153425$ on $[\sqrt c,1]$. This also checks the diagonal kink. The high-row bound is strict except at $(1,c)$.

**Limit of this comparison.** Replacing $61$ by $60$ gives $J(\sqrt c)=(1277\sqrt c-1143)/20<0$. The tie $x=y=\sqrt c$ with $\langle u,v\rangle=31/40$ is feasible in rank two. The row $(u,(v-cu)/s)$ has norm one and extends to an orthogonal matrix. This rules out the unchanged scalar comparison at $60$. The optimal global constant remains open.

## Contact at a positive price

Expanding gives $A\Delta-\sum g=2(\sum\min(c,xy)-hc)\ge0$ by projecting away first factors with $xy>c$ as in the note. With $A\lambda=61$ and $75/4<\lambda$, $N=\operatorname{tr}((T-AI)_-)$ is **strictly below** $61\Delta$ whenever $\Delta>0$. Indeed any positive $g$ gives strictness, and if all vanish then $N=0$. For $\Delta>0$ the note's weighted lower bound $m_{\min}\Delta-(m_{\max}-m_{\min})N$ is positive even at the ratio endpoint. Thus equality in (P) forces $\Delta=0$.

All slacks then vanish. Each nonzero low row has $p=1,q=0$, hence lengths $(s,0)$ up to exchange. High rows have lengths $(1,c)$ with the shorter vector equal to $c$ times the unit vector. Thus $U^\top V=cI$ gives $W^\top W=I$. The unit high rows $r_j$ of $W$ form an orthonormal basis.

Equality in the two row root mean square bounds makes both scales constant on each $\operatorname{supp}r_j$. Lowering to $m_i$ on the shorter row forces that task to be cheaper or tied. Equality of entrywise and row sums makes every row one-sparse or zero. Consequently each private frame maps the $r_j$ to distinct signed coordinate vectors. Expanding a low row in this basis, its nonzero task has positive scales, so sparsity allows just one $r_j$. Column normalization in this basis requires exactly one such low row on the shorter side of each high row. This gives whole-plane assignments up to rotations among identical scale pairs.

## Consequences and replay

Under the [ternary assumptions](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integral outputs and conditional product means transfer the support to excesses above the separate floors. If both unpriced lists pass the ratio test, componentwise minima pass at every positive price. With operator norms at most one and free real transforms, the common partial identity lift and isolated private columns attain all assignments by in-range adjacent rounding with one shared weight. Mixing consecutive assignments in decreasing unpriced $a_i/b_i$ order gives the exact conditional polygon for unconditional budgets with one mode bit beyond $2k(m+n_1+n_2)$ scalar bits.

The proposed three-plane example gives $(0,738),(245,492),(492,244),(736,0)$ in units $1/620$, second excess first. Its first segment tests the endpoint ratio. With fixed axes, positive-price contact requires an assignment, including any subset of tied planes. For $a=b=(62,61)/62$ the possible second excesses on the price-one chord are $\{0,61,62,123\}/155$. Both interior assignments touch, while the midpoint does not. At a missing budget on a decreasing segment even limiting contact is impossible by compactness of the outer axes and continuity of the entrywise bounds. The exact deterministic gaps, general lists and [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open. Could joint control of overlap and tied high rows bypass the scalar obstruction?

Both supplied replays matched. The independent Python 3.11.15 checks use rational arithmetic and enumerate all atoms of one common rounding draw per assignment. Run from the repository root.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/flat-improvement
shasum -a 256 -c "$d/inputs.sha256"
for p in artifacts/tc-followup/axes/polar-support/near-flat artifacts/tc-followup/reviews/flat-charge "$d"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~
