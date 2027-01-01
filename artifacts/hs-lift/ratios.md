# The input direction is almost determined by the scale and edge flags

Consider the [initial flat packet call](marginals.md#the-physical-request), on any promised bin. Write $G=\max(1,|f|)$, $a^2=s_0/(M W_N)$, $M=2d$, and take any fixed power saving on the number of additional errors, in particular $\lfloor N^{3/4}\rfloor$. Use the [scale and edge parameters](../hs-flags/lift.md#one-signed-subtotal-despite-bad-edge-information)
$$
 R=\operatorname{pow2ceil}(10^7\ell W_* M/s_0),\qquad
 \tau=R^{-6},\qquad
 \|\mathcal M-\mathbf1\mathbf1^\top/M\|\le\xi=1/(1000R^4)
$$
with the public mixing matrix $\mathcal M$. Taking the larger ambient trial size in the numerator of $R$ also works. In particular $1/R=o(a^2)$, $G^2a^2\le25/W_N=o(1)$, and all these parameters and their inverses are bounded by fixed log powers.

Any two boxed witnesses consistent with the same scale and edge flags, even on **different tables**, have inputs $v,w$ obeying
$$
                \|w-cv\|\le C\sqrt d/R,\qquad 1/5\le|c|\le4 .       \tag{1}
$$
Use Euclidean norm and an absolute constant $C$. The error positions can differ. In particular all these inputs give approximately the same direction up to sign. We also give an efficient way to apply an approximation to the projector onto that direction using only **bounded-degree polynomials of the physical flags** and a scalar normalization.

## A proof by comparing two witnesses

Write $x=(v,v)$, $y=(w,w)$ for the packet entries, in the public repetition order. The [copy count](../hs-flags/clipping.md#how-large-a-subtotal-suffices) gives
$$
          \|x\|^2\ge s_0/(32 W_*)=\Omega(Ma^2),
           \qquad \|x\|_\infty\le1/G ,
$$
and likewise for $y$. Here $W_N,W_*$ are comparable. At each measurement use a designated physical copy. Call a packet position bad if either error set affects a designated scale or incident edge reading. There are at most four times the error allowance many such positions, fewer than $M$ divided by any fixed log power eventually.

On the other positions take the set $J$ reporting set at the smallest scale $1/R$. Outside $J$ on good positions both magnitudes are below $2/R$. Thus $|J|=\Omega(Ma^2)$ and $|x_i|,|y_i|>1/R$ on $J$. At the largest reporting scale $s$, each magnitude is between $s$ and $4s$ by the next scale or the unit bound. So $h_i=y_i/x_i$ satisfies $1/4\le |h_i|\le4$.

For a measured edge inside $J$, order its endpoints so $|x_i|\le|x_j|$. Choose the sign and grid point $\lambda$ within $\tau$ of the ratio in absolute value so that $|x_i\pm\lambda x_j|\le\tau$. The bit at half this magnitude must be clear, giving $|y_i\pm\lambda y_j|<4\tau$. Hence $|h_i-h_j|\le (4+4)\tau R$.
Expanding the square and using the mixing bound on the three terms gives
$$
 \frac1{M}\sum_{i,j\in J}(h_i-h_j)^2
      \le 64\tau^2 R^2 |J|+64\xi |J|.
$$
For instance the error on the $h_i^2$ term is at most
$\xi\|1_J h^2\|\sqrt{|J|}\le16\xi |J|$. For $c$ the average of $h$ on $J$ the sum on the left before dividing by $M$ is $2|J|\sum_{i\in J}(h_i-c)^2$. Thus this last single sum is $O(M/R^4)$. As $|J|\gg M/R^4$, some $h_i$ is within $o(1)$ of $c$, giving the lower bound on $|c|$. On $J$ multiply by $x_i$ and use $|x_i|\le1$. On the remaining good positions both entries are below $2/R$ in magnitude. The bad positions have negligible squared cost by the box. This proves (1).

## Constructing the lift

The estimator below needs no information about the supplied table beyond one reply. It acts on the $M$ packet coordinates. In the analysis take just one witness $x$ and its own bad positions. Write $x_J$ for $x$ zeroed off the good active set $J$, and $u_i=1/x_i$ on $J$, zero elsewhere.

At a site $i$ use differences of consecutive reported scale bits $b_i(s)-b_i(2s)$ for $1/R\le s\le1/2$ dyadic. On good sites the bits are nonincreasing with scale since a set bit at $2s$ forces a set bit at $s$. The scale-one bit is clear. Thus exactly one difference is one at an active good site, and all vanish at inactive good sites. For each edge $ij$ and hypothetical selected scales of the two sites, do the following.

* In the order with $x_j$ as denominator and its hypothesized scale $s_j$, retain the grid of step $\tau/s_j$ from zero through one, for both signs. Each clear comparison $|x_i-\lambda x_j|/2$ offers the signed $\lambda$ as a candidate for $x_i/x_j$. Here a negative $\lambda$ uses the adding measurement.
* Use the other order with step $\tau/s_i$ as well, offering the reciprocal of the signed grid point. Omit zero offers in both orders. All these points are on the measured grid because the scales and $\tau$ are dyadic powers.

On good active endpoints at the correct scales the nearer grid point in the order with larger denominator gives residual at most $2\tau$ before halving, since the denominator magnitude is at most four times its scale. That point is nonzero since the numerator magnitude exceeds $1/R$. For each order the wrong sign cannot be clear. At most nine points can be clear per order since $|x_i-\lambda x_j|<4\tau$ restricts $\lambda$ to an interval of length at most $8\tau/s_j$. Every direct offer has error at most $4\tau R$. For a reverse offer the signed grid value has modulus at least $1/(2R)$ by $|x_j|>1/R$, $|x_i|\le1$, and $4\tau=o(1/R)$. Thus the reciprocal error is at most $8\tau R^2$.

Let $C$ be the number of offers. Take the sum of the offers times the fixed polynomial of degree at most 17 interpolating $1/j$ at $j=1,\ldots,18$, evaluated at $C$. Both the count and the sum of offers are linear combinations of clear indicators. Multiply the answer by the two scale differences, then sum over the hypothetical scale pairs. This gives an estimate $\rho_{ij}$ of degree at most **20**. On good active endpoints it is the average of the offers. On good pairs with either endpoint inactive it vanishes. On all bad edges it is bounded by a fixed polylogarithm even for arbitrary bits, since the total grid size, reciprocal values, number of scales and interpolation degree have these bounds or are constant.

Form the sparse matrix and scalar
$$
       T_{ij}=\mathcal M_{ij}\rho_{ij},\qquad
       B=\frac1M\sum_{ij}\mathcal M_{ij}\rho_{ij}^2 .
$$
Use a separate version $T_c$ with offers averaged as above and the final $\rho_{ij}$ clipped to $[-2R,2R]$. One can apply either $TT^\top/B$ or $T_cT_c^\top/B$ to any given vector in $\widetilde O(M)$ charged operations. The two sparse multiplications suffice. The unclipped numerator and the scalar denominator have degree at most 40. For each **fixed bilinear contraction** of the numerator each bit has only polylogarithmic incidence in the expanded expression, by counting two-step paths through incident edges and using the fixed degree. The clipped matrix need not have a polynomial expression of this degree.

### Approximation error

Write $\lambda=\|x_J\|\|u\|/M\ge |J|/M=\Omega(1/R)$. Off bad edges the entrywise ratio error costs at most $8\tau R^2$ in operator norm by majorization by $\mathcal M$. Clipping has no effect there. Let $D$ be the set of bad sites. On edges incident to $D$, the ideal ratios $x_{J,i}u_j$ are zero and the clipped estimates cost at most $4R(\sqrt{|D|/M}+\xi)$, by majorizing separately on rows and on columns and using the mixing estimate. The difference between $\operatorname{diag}(x_J)\mathcal M\operatorname{diag}(u)$ and $x_J u^\top/M$ has norm at most $R\xi$. Thus
$$
                 \|T_c-x_J u^\top/M\|_{\rm op}=O(R^{-3}).
$$

For $B$, using the ideal ratios gives $\lambda^2$ up to
$\xi\|x_J^2\|\|u^2\|/M\le R\xi\lambda$ with coordinatewise squares. The absolute change of a squared estimate on good edges is $O(\tau R^3)$, and bad edges have total weight at most $2|D|/M$ in this average so even the unclipped estimates there are negligible. Thus $B=\lambda^2(1+O(1/R))$. For the clipped version, writing $P_x=xx^\top/\|x\|^2$,
$$
 \|T_c T_c^\top/B-P_{x_J}\|_{\rm op}=O(1/R),\qquad
 \|P_x-P_{x_J}\|_{\rm op}=O(1/(aR)).
$$
The second bound follows from the norm of the omitted entries.

For any fixed $r,s$ with peaks at most one, the same approximation works for the unclipped bilinear form,
$$
       M^{-1}\left|r^\top(TT^\top/B-P_x)s\right|=O(1/(aR)).
$$
Indeed $T^\top r,T_c^\top r$ have polylogarithmic peak and differ only on bad sites and their graph neighbors, numbering at most $|D|$ times a polylogarithm. The same holds for $s$. After division by $MB$ the change is smaller than any fixed inverse log power. This distinction matters because an arbitrary polynomial on a corrupted edge might be large.

### Recovering a direction

An orientation can be chosen efficiently too. Use the [signed adjacency procedure](../hs-flags/lift.md#a-deterministic-starting-coordinate) directly on the sites reporting set at $1/R$. Its proof needs only that this set has size $\Omega(M/R)$, few corrupted sites and reliable relative signs on good edges. Indeed the normalized signed adjacency differs from $ss^\top/M$ by $O(\xi+\sqrt{|D|/M})$ in operator norm, with $s_i=\operatorname{sign}(x_i)$ on $J$ and zero elsewhere. This follows by the same majorization and the mixing bound. Thus the ratio of the other eigenvalue magnitudes to the top eigenvalue is $O(R^{-3})$. The powered-column and sign procedure there yields a sign vector $z$ on the reported set disagreeing up to reversal with $s$ on only $O(|J|R^{-6}+|D|)$ sites. It uses $\widetilde O(M)$ exact-real operations including the starting-column choice.

In particular $c_0=u^\top z/M$ has $|c_0|\ge |J|/(2M)$ eventually since every correct site contributes at least one in the common orientation and each disagreement costs at most $2R$. By the operator estimate
$$
         \|T_c z-c_0 x_J\|=O(\sqrt M/R^3).
$$
The computed vector is nonzero and its unit direction differs from that of $x$, up to sign, by $O(1/(aR))$. Averaging the repetitions recovers the direction on original coordinates with the same order of accuracy. One may represent a direction by an unnormalized vector or use a dyadic norm approximation of smaller relative error by comparisons.

### A boundary

If $x_i=1/2$ and $x_j=-1/4$, the measured grid can see the exact cancellation in the reverse order at $-1/2$, offering ratio $-2$. The absolute scale is not determined this way. Also a small angle cannot by itself certify the peak of the image. A perturbation of Euclidean norm $\epsilon\sqrt d$ along a normalized row can change one normalized output by $\epsilon\sqrt d$, large for inverse-log $\epsilon$. The result extracts an approximation from a full report. It gives no way to acquire the report cheaply on an arbitrary table.
