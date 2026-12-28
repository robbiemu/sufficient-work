# Review of the common coordinate space through thirty degrees

**Supported.** I checked the [proposed bound](../small-angles/common-coordinates.md) at SHA-256
`a2eafdb17e6da7b8b6f0f5b9b31351efd70671bb5e9271c59780b0a3251f73cd`.
This is an internal Codex AI review. The [input hashes](inputs.sha256) identify the evidence.

For real subspaces in a common finite Euclidean space, write $D(S)=\sum_j\|P_S e_j\|-\dim S$ and $f(t)=\cos t+\sin t-1$. If every ordinary principal angle lies in $[0,\pi/6]\cup\{\pi/2\}$, then $D(S)+D(T)\ge\sum_i f(\theta_i)$ in every orthonormal basis. Either space may have surplus directions. The restriction concerns the angles before any folding.

## Motion and dimension

I checked the [angular transport step](../principal-angles/review.md#perturbing-and-folding-the-angles) for one moving frame vector. Use arc length as time, so $\dot V=z e_j^\top$ with unit $z$ perpendicular to the frame. For the fixed projector $P$, use all eigenvalues $\cos^2\theta_i$ of $V^\top P V$ in decreasing order. If the fixed rank is smaller, the extra angles are a constant padding of $\pi/2$. The zero projector is immediate.

For each unit $w$, distance on the sphere from $Vw$ to the unit vectors of $\operatorname{im}P$ changes at speed at most one. Min-max gives the same Lipschitz bound for each ordered angle. At times of common differentiability the endpoint angles have zero derivative. For $M=V^\top P V$ take an orthonormal eigenbasis $w_i$ obtained as a limit of ordered eigenbases $w_i(t+h)$ along a subsequence. For $\lambda_i=\cos^2\theta_i$,
$$
 w_i^\top(M(t+h)-M(t))w_i(t+h)=(\lambda_i(t+h)-\lambda_i(t))\langle w_i,w_i(t+h)\rangle.
$$
Thus $\dot\lambda_i=w_i^\top\dot M w_i$ even at multiplicities. For interior angles the vectors
$$
 h_i=\frac{PVw_i-\cos^2\theta_i\,Vw_i}{\sin\theta_i\cos\theta_i}
$$
are orthonormal by $P^2=P$. Thus $|\dot\theta_i|=|\langle h_i,z\rangle\,\langle w_i,e_j\rangle|$. Cauchy–Schwarz and Bessel give $\sum_i|\dot\theta_i|\le1$. Integration bounds the total length of the intervals between corresponding ordered angles by the move size $\delta$.

Compressing to the fixed hyperplane places its $i$th angle between the $i$th and $(i+1)$st angles of both frames. Therefore those change intervals have disjoint interiors. For $a=\pi/6$, $b=f(a)$ and $g=f(\min(\cdot,a))$, integrating its nonnegative decreasing derivative on their union costs at most $g(\delta)$. This works across the corner at $a$ and for a move through a right angle.

Write $p\le q$ for the two ranks, $k=\dim H$ and $j_0$ for the number of paired right angles. Rotate each space toward $H$ in its own orthogonal principal planes. If $k\le p$ the images share $H$. For $p\le k\le q$ they are nested. For $k\ge q$ their span has dimension at most $k$. The final sum of $g$ is at most $b[(p-k)_++(k-q)_+]$. Initially it equals $F+j_0b$, with $F=\sum_i f(\theta_i)$. This proves (1) including both rank endpoints.

## Charging the rows

Put $c=\sqrt3/2$, $s=1/2$. In the notation of the proof, $r=2c-3/2$, $R=3c-2$, $d=c+r=s+R$ and $cr=(1-s)(1-R)=bd/2$. The two secants have slopes $1-1/d$ and $1/d-1$, respectively below the incoming derivatives $1-1/(2c)$ and $1/(2s)-1$. Their sum stays at $b$ past $s^2$ and both terminal values equal $b/2$.

Split a rank-$m$ frame into selected rows $X$ and the rest $Y$. The matrices $I-XX^\top$ and $YY^\top$ have the paired positive squared sines in common since $Y^\top Y=I-X^\top X$. Additional ones have counts $(k-m)_+$ and $(m-k)_+$ respectively. Missing zeros cost zero. Concavity on the diagonals gives (2) even for the empty and full selections. Since the squared projection lengths sum to the rank, subtracting $D$ leaves exactly the two piecewise quadratics in the proof after multiplication by $d$.

For the row lengths $x\le y$ of $U,V$, the nonzero singular values of $P_U|_V$ are at least $c$. Removing the two kernels gives equally sized spaces $U_1,V_1$. On $U_1$ the projection to $V^\perp$ has norm at most $s$, so the adjoint projection from $V^\perp$ to $U_1$ has the same bound. Hence $c\|P_{V_1}e\|\le x+s\sqrt{1-y^2}$. If there are no positive singular values the left side vanishes. This establishes (4) even when the larger length belongs to the smaller space.

If $y\le R$ both exclusion costs are nonpositive. If $x\ge r$ both inclusion costs are nonpositive. In the remaining region $x<r$ and $y>R$ let $A,B,C$ denote the scaled costs and allowance of (5). With $w=\sqrt{1-y^2}$, $(C-A)_x=d-2(1+\tau)x-2\tau sw>0$ and $(C-B)_x=-2\tau(x+sw)\le0$. I checked the two switches as follows.

* On $[R,c]$, $A-B=(r-x)(c-x)+cr-sR$. At $x=11/100$ this is negative. In (6), $(1-y)(y-s)$ attains its minimum at $R$ and $w$ its maximum there. At $R$, $B=0$ and $cR-x>s\sqrt{1-R^2}$ gives $C>0$.
* On $[c,1]$, $x=1-y$ gives $A-B=2(1-d)(1-y)$ and $C-B=(1-y)[y-s-\tau(1-s)-2\tau sw]$. The bracket exceeds zero since $c-s-\tau>0$. At $y=1$, $x=0$ both choices cost exactly $cr$.

The [replay](check.py) certifies the strict signs using only $866/1000<c<867/1000$. It also tests two rows where both additions are positive. Take $U=\langle e_1\rangle$, $V=\langle ce_1+se_2,e_3\rangle$ and a unit axis $(x,z,h)$ with $cz-sx=\sqrt{1-y^2}$. Here (4) is sharp. For $(x,y)=(1/20,4/5)$ only exclusion fits the allowance $crh^2$. For $(4/25,24/25)$ only inclusion fits.

The axis can charge either orthogonal part, so its summed allowance divided by $d$ is at most $(b/2)(2j_0+q-p)$ by the trace identity. Subtracting this from the two rank contributions in (2) leaves precisely
$$
 b\big[(p-k)_++(k-q)_+-j_0\big].
$$
This is the correction needed in (1).

**Equality example.** Use $S=\langle e_1,e_3\rangle$ and $T=\langle ce_1+se_2,e_4,e_5\rangle$. The angles are $a,\pi/2$ and $D(S)+D(T)=b$. With $H=\langle e_1\rangle$, the final rank term in (1) pays $b$. Each of the three exclusive axes consumes $b/2$ of allowance. The replay checks 1,155 such rank equalities with up to eight exclusive axes per side and every count of these ties included in $H$.

## Weighted support and limits

I used the [leading-line inequality](../../axes/polar-support/README.md#consequence-for-the-two-products) under its [reviewed hypotheses](../leading-charge/review.md). In each whole product, including the commuting remainder, **at most one entry** of the singular list may exceed the smallest positive scale, counting multiplicity. At positive price $\lambda$ scale the second matrix by $\lambda$ in its entrywise excess. Below both base scales the images are full. Common eigenvectors of the remainder add only zeros, right angles and unpaired directions. At higher levels one space is empty or a line. A line pays its distance to the nearest axis through $f$ capped at $\pi/4$. At the cap this covers one fold. Otherwise move it to the axis and split the opposite frame into that row and its complement. Their nuclear norms sum to the opposite rank plus the remaining fold cost. For two lines move both to axes. The fold is Lipschitz in the angle and capped $f$ is subadditive.

Thus each active reducing plane contributes $f(\alpha_i)$ exactly while both scales survive. Integrating proves [support (P)](../../plans/weighted-planes.md) with $\sum_i\min(a_i,\lambda b_i) f(\alpha_i)$ for $0<\alpha_i\le\pi/6$. Zero price is immediate. In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) the unpriced products have operator norm at most one. Conditional product means and integral outputs give this bound on excesses over the respective nuclear-minus-squared-Frobenius floors. The active planes and active common eigenvectors lie in the shared factor's image. Lifting those axes and scaling a kernel basis supplies a common deterministic partial identity. Private singular columns and in-range adjacent rounding attain the vertices in decreasing $a_i/b_i$ order. With supplied free transforms, one mode bit beyond $2k(m+n_1+n_2)$ scalar bits joins neighboring vertices under an unconditional budget.

For the three planes in the proposal the replay uses a shared weight $[I\ e_1]$, both signs of private entries and a nonzero kernel row scaled by $1/7$. It checks the common lift and integrates adjacent rounding for all eight assignments. Adding one common direction, one exclusive first direction and two exclusive second directions at scale $1/2$ changes the floors from $(1/2,11/16)$ to $(1,23/16)$. At price $4/3$ the minimizing excesses remain $(2/13+3/25,3/17)$, giving support $2813/5525$.

The proposed $45/53$ boundary defeats both per-axis choices on the first row. The lines themselves still satisfy the inequality since $0<\arcsin x<\arcsin y<\pi/4$ and $f$ increases there. A question left by that example is whether another row can cover the deficit for larger angles. General singular spectra, deterministic budgets between contacts and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Reproduction

The two source replays matched their transcripts. The independent finite checks use Python 3.11.15 and exact rational arithmetic. The general argument above is analytic. Run from the repository root.

~~~sh
set -e -o pipefail
for name in small-angles leading-charge common-coordinates
do
  d=artifacts/tc-followup/reviews/$name
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
