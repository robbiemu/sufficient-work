# Independent check of the averaged price theorem

**Supported for a table chosen for each budget.** This internal Codex review checks [the price theorem](../../axes/averaged-prices.md) at `3f7580d81a52` and the required [contract and lift](../../axes/averaged.md#contract) at `35055cc3e957`. [Full input digests](inputs.sha256) identify both revisions. The known pair, free real table and budget precede the draw. Each mode obeys the adjacent scalar means. The two restored products have their prescribed means after averaging over modes.

## Cut and endpoint checks

The integer inequality $\|Z_i\|_F^2\ge\|Z_i\|_{1,e}\ge\|W_i\|_*$ and convexity give $D_i\ge N_i$. A singular frame for the second product and ordinary adjacent rounding for both outputs reach $N_2$ in the slice. Every entry of either rotated target is in range by $\|C_i\|_{\rm op}\le1$.

With both weights positive, completing squares in (30) leaves the weighted squared distance to the closest rotated integer pair. At fixed axes, rounding each entry to either nearest integer bounds the distance by $\sum_i w_i mn_i/4$. On bounded price neighborhoods the candidate integer lists are uniformly finite. Compactness of the axes gives continuity and the negative quadratic term ensures a maximizer.

If the means were outside the convex hull of the active pairs, choose a strict separator $J$ with $\sum_i\langle J_i,C_i-W_i\rangle>0$ there. The direction $J_i/(2w_i)$ raises each active affine function in the minimum representation, with uniformly positive slope on a neighborhood of the active set. Outside it compactness gives a positive gap and bounded slopes. This contradicts maximality, including at ties. The resulting mixture has the prescribed means and realizes the bound. Each active pair satisfies $\|P_i-W_i\|_F\le\sqrt{mn_i}/2$. Convexity gives the same estimate for $P_i-C_i$. Thus nearest integers have magnitude at most $\|C_i\|_{\rm op}+\sqrt{mn_i}/2+1/2$, giving the floor in $H$.

Adding the quadrant to the compact convex loss slice gives a closed convex set. Any excluded point has a strict separating minimum with nonnegative weights, which remain separating after a small positive perturbation by compactness of the slice. The unrestricted bound excludes improvements by any policy. In particular apply separation to $(v(b)-\epsilon,b)$ just below the feasible optimum and normalize the first weight to one. This proves the supremum formula even at $b=N_2$.

## Implementation and vector reduction

Each center group contributes its designated row of $T$ before rounding and zero after rounding. Each signed pair contributes its chosen sign or zero with fair input marginals. Opposite signs cancel in the real centers. All columns share the same rounded weights. The identity rows make $Y$ injective. The map $Yv\mapsto B'v$ matches the kernel intersections of dimension $n-\operatorname{rank}T$. Extending across the two kernels leaves exactly $m-\operatorname{rank}T$ matching lifts to complete $G$. This uses both factor ranks and $k\ge4m(1+H)+n$.

The ambient dimension $mn+2$ permits $mn+3$ modes, charged by $\lceil\log_2(mn+3)\rceil$ index bits in addition to $2k(m+n)$ bits. At an optimum even $mn+2$ modes suffice. In a full-dimensional hull the optimum lies on a supporting hyperplane since decreasing $h_1$ alone is infeasible. All positive-mass atoms lie there. Otherwise the affine dimension is already at most $mn+1$. Apply Carathéodory in either case.

No decoder random seed is required. With algebraic data including $b$, finite enumeration and polynomial feasibility with a quantified optimality condition suffice. Real table design, transport, private sampling and transform work stay outside this payload.

At positive mass the vector block says $M_K^\top M_K\preceq\pi_K^2K$. This respects the kernel of any witness $Z$ and gives a contraction on its range. Zero extension followed by singular-value sign mixing realizes it with orthogonal maps. At mass zero the cross block must vanish. Projecting means onto the target span preserves their sum and weakens the bound, with isometric embedding reversing the reduction. One predecessor per reachable Gram suffices since all witnesses differ by a left orthogonal map. The stated polynomial count follows by bounding the three integer entries independently. This gives no numerical certificate for an approximate SDP solution.

## A curved frontier with four modes

Take $m=2$, $n_i=1$, $k=26$, $A=[I_2\ 0]$, $B$ equal to the targets padded by zero rows. Let $u=(1,1)^\top/\sqrt2$, $e=(1,0)^\top$, $C_1=2u/3$, $C_2=2e/3$. For $0\le\theta\le\pi/4$ set $c=\cos\theta$, $s=\sin\theta$, $g=(c+s)/\sqrt2$ and $z=1/[3(c+g-1)]$. Use the following restored vector pairs.

| First | Second | Mass |
| --- | --- | --- |
| $u$ | $0$ | $2/3-gz$ |
| $0$ | $e$ | $2/3-cz$ |
| $(c,s)$ | $(c,s)$ | $z/2$ |
| $(s,c)$ | $(c,-s)$ | $z/2$ |

Each pair is a rotated pair of coordinate vectors or zeros. Concavity gives $c+g\ge1+1/\sqrt2$, so the masses are nonnegative. They sum to one and give the prescribed means with

$$
 D_1=2/9+z(1-g),\qquad D_2=2/9+z(1-c).
$$

For interior angles put $\ell=1-c+s$, $p=s/(\sqrt2\ell)$, $q=(c-s)/(2\ell)$ and $\lambda=(1-\sqrt2s)/\ell$. Then $1/2<p<1/\sqrt2$, $\lambda\ge\sqrt2q>0$ and $h=2p-1=2q-\lambda$. Every unrestricted atom with lengths $r_i$ satisfies

$$
 2p\,u^\top W_1+2q\,e^\top W_2-r_1^2-\lambda r_2^2\le h .
$$

If $r_2=0$ or $r_2\ge\sqrt2$, its contribution is nonpositive and the first is at most $h$ by integrality of squared lengths. When $r_2=1$ and $r_1\ne1$ reverse roles. For two unit outputs, one is a signed copy or a quarter turn of the other. The maximum linear term is $2\sqrt{p^2+q^2+\sqrt2pq}=2q+1$ since $pu+qe=(c,s)^\top/(2\ell)$. All four rows attain the bound. Averaging therefore proves optimality for $D_1+\lambda D_2$.

Here $D_2'=\ell/[3\sqrt2(c+g-1)^2]>0$ in the interior and $dD_1/dD_2=-\lambda$. At the second floor, each interior support bounds the first loss from below by its interior value, so passage to the limit gives $2/9+(\sqrt2-1)/3$. At and beyond the opposite endpoint the first floor $2/9$ applies.

The slope increases strictly from $-\infty$ to zero. Any **single fixed finite table** has only finitely many rounded outputs. Even relaxing to their mean-constrained convex hull gives a polygonal price function obeying all the supports above. Such a table cannot attain this whole curve. This illustrates why the per-budget quantifier matters.

## Replay and scope

[The exact replay](check.py) matched 625 arrays to 90 Grams and checked the four tight Grams at each of four interior angles. For a Gram with entries $a,b,d$ the squared maximum of the linear term is $4(p^2a+q^2d+\sqrt2pq(b+\sqrt{ad-b^2}))$ by the two singular values of the orthogonal alignment problem. A separate rank-one target checks all 104 scalar means in each mode at width 26, using the integer matrix with rows $(2,-2),(-1,1)$ with probability $1/4$ and zero otherwise. Both losses are $15/16$. This tests feasibility alone.

The result covers a restricted correlated rounding case of [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Smaller widths, paid transform design, clipping and general codebooks remain open here. A follow-up is the number of preinstalled entries needed for uniform additive error on this curve.

From the repository root, using Python 3.11.15 and its standard library with no random seed, compare [the transcript](check.txt) as follows.

~~~sh
D=artifacts/tc-followup/reviews/average-prices
shasum -a 256 -c "$D/inputs.sha256"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$D/check.py" | diff -u "$D/check.txt" -
~~~
