# Alternating corrections for spread-out errors

Use one flat input, absorbing any known signs in the mask. Set $H=A/\sqrt d$ for the actual raw sign Hadamard, $\lambda=\sqrt{2\ln(4d)}$, $h=1/(100\lambda)$, $b=\lambda-4h$. As in [the correction method](clip.md#fast-rounding-from-a-loose-selector), suppose we have a deterministic loose selector on each requested set $J$ returning signs with
$$
        \|H_{:,J}s_J\|_\infty\le B\sqrt{|J|/d},
$$
and bounded-integer forward and transpose products. Assume $B\ge 1$ polylogarithmic, and charge all setup. The new point is a conversion from **total squared** overshoot to sharp selection even if total absolute overshoot is as large as $d/\mathrm{polylog}(2d)$.

Suppose the table obeys an uncertainty principle
$$
        \|H_{I,J}\|_{\rm op}\le 1-\gamma\qquad(|I|,|J|\le k)         \tag{1}
$$
for some $0<\gamma\le1$ and $1\le k\le d$. Both $1/\gamma$ and $d/k$ are at most polylogarithmic. This is a promise about the actual table. We also give a version with an unconditional stopping test. Use
$$
  R=\lceil 20\ln(2d)/\gamma\rceil,\qquad
  \alpha=h^2/(1000 B^2),\qquad
  \theta=\alpha/(2R),\qquad
  e=\theta\sqrt{k/d}/4.
$$
Given signs $s$ with
$$
               \|(|Hs|-b)_+\|_2\le e\sqrt d,                          \tag{2}
$$
one can attain the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in $\widetilde O(d)$ charged work if the loose selector and products have that total cost per call. The cost of obtaining the starter $s$ is separate. All estimates hold at sufficiently large widths.

## Small supports at successive clips

First use exact operations, allowing the right side of (2) to be doubled. Start at $s$. For $r=1,\ldots,R$, alternate between output and input coordinates, beginning in output. Switch basis by $H$ or $H^\top$, then clip each coordinate at radius $b+r\theta$ in output or $1+r\theta$ in input. Write $f_r$ for the vector discarded at this clip, in that basis.

The first discarded vector has norm at most $2e\sqrt d$ and support at most $k$. Indeed each positive discard costs at least $\theta^2$ in the squared overshoot at $b$. Just before every later clip the transformed vector equals the previous clipped vector in this same basis **minus** the transform of $f_{r-1}$. At the second clip the previous vector is $s$. The radius has grown by at least $\theta$. Thus
$$
       |\operatorname{supp} f_r|\le\|f_{r-1}\|_2^2/\theta^2,\qquad
       \|f_r\|_2\le(1-\gamma)\|f_{r-1}\|_2.                           \tag{3}
$$
First obtain the support bound by isometry, then the norm bound by (1) on the two consecutive supports since the magnitude of every discard is at most that of the incoming error. Induction keeps all supports of size at most $k$.

The last discard has norm at most $d^{-10}$ at large widths. The final point in input coordinates, $x$, obeys
$$
 \|x\|_\infty\le1+\alpha/2+d^{-10},\qquad
 \|Hx\|_\infty\le b+\alpha/2+d^{-10},\qquad
 \|x-s\|_2\le 2e\sqrt d/\gamma .
$$
The first two bounds use the two most recent boxes. The last one sums the discarded norms.

In implementation take all approximate transforms to coordinate accuracy $d^{-10}$, as in [the product convention](clip.md), including a last return to input coordinates if needed. By nonexpansiveness the total Euclidean error is at most $(R+1)d^{-10}\sqrt d\le d^{-8}$. Divide the computed point by $1+\alpha$ to obtain $w$ inside the cube with
$$
       \|Hw\|_\infty\le\lambda-3h,\qquad
       \frac1d\sum_j (1-s_jw_j)/2\le 2\alpha .
$$
For the latter use the Euclidean distance estimate and $2e/\gamma\le\alpha/2$. Apply the [dyadic rounding argument](clip.md#fast-rounding-from-a-loose-selector) with $\gamma_j=1/d$ and initial average probability at most $2\alpha$. Its peak charge is at most $h+5B\sqrt{2\alpha}<2h$.

Only (3) along the visited supports was used. In fact one can simply check the last two displayed inequalities with a small safety allowance, directly from the computed $w$ and a forward product. For example accept a cube point with estimated peak at most $\lambda-2.8h$ at additive precision $h/10$, and measured average at most $2\alpha$. The same rounding succeeds on every remaining completion, whether (1) holds or not. One can also test the final mask. This is a genuine stopping rule even for the unrestricted raw model. A failed check supplies no near-linear bound on subsequent searches.

## Obtaining a starter

A charged example allows arbitrary disagreement positions. Supply a known sign Hadamard $G$ in normalized scaling with an available mask of peak at most $b$ on $G$. Suppose $H$ differs from $G$ on at most $Kd$ entries, with
$$
                     K\le e^2\sqrt d/(64 b).                          \tag{4}
$$
Then that mask satisfies (2). In particular one can use a Walsh reference at powers of four. The allowed number of edits is as large as $d^{3/2}$ divided by polylogarithmic factors. The loose selector, products and (1) still concern the **actual** table. These are extra hypotheses.

More generally suppose that on each remaining completion of a known finite promise such a $G$ exists among at most $\exp(E)$ normalized sign Hadamards, $E=\widetilde O(d)$. Allow an arbitrary signed permutation of the **output rows** of each center at no increase in this count. No mask need be supplied for this version. In the probe model a starter then costs polylogarithmically many product checks. In particular the statement applies to families with $E=\widetilde O(d)$ and no approximation, taking $K=0$. We do not need to know which center accounts for the supplied matrix.

Here is the estimate behind both claims. Write $z=Gs$, $q=\|(|z|-b)_+\|_2$ and $r=\|(H-G)s\|_2$. By orthogonality,
$$
 r^2=2\langle (G-H)s,z\rangle
      \le 4bK\sqrt d+2rq .
$$
Indeed the clipped part uses the total edit count and the residual uses Cauchy–Schwarz. Hence
$$
     \|(|Hs|-b)_+\|_2\le q+r\le 3q+2\sqrt{b K\sqrt d}.
$$
It suffices that $q\le e\sqrt d/8$.

As in [the entropy argument](clip.md#a-product-only-consequence-for-a-small-family), for fair signs the probability of violating this last condition is at most $\exp(-e^2 d/2048)$ at large widths. This uses convex Lipschitz concentration for distance to a box, with operator norm one. Signed row permutations leave the distance unchanged. A list of $\lceil 4096(E+1)/(e^2d)\rceil$ independent draws therefore has positive probability of covering every center. Choose one such list by search. Test candidates on the actual table at tolerance $e\sqrt d/4$ in the overshoot norm, accepting at estimated norm at most $1.5e\sqrt d$. A passing candidate is guaranteed and the doubled budget used above is safe. The list is common even though the selected starter can depend on the supplied matrix.

**Boundary.** At $d=4^n$ a Walsh transform maps a normalized indicator of a subspace of size $\sqrt d$ to the normalized indicator of its annihilator of the same size. That submatrix has norm one, so the uniform condition (1) fails. In fact if $G$ is Walsh in (4), partition both axes into these cosets. Some $\sqrt d$ by $\sqrt d$ block has at most $K$ edits. Testing on the two normalized signed indicators of the rank-one block gives norm at least $1-2K/d$, excluding inverse-polylogarithmic $\gamma$ for large $d$. A Walsh starter is relevant to the **stopping test** and the trajectory condition only. On the unchanged Walsh table with the tensor of $(1,1,1,-1)$ as starter every discard vanishes. We do not infer (1) from orthogonality or from small edit counts.
