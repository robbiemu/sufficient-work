# Certifying a simultaneous relative guarantee using only a small Gram

Use the [width theorem](width.md) with $r\ge64$, (14) passed at the fixed header, and two nonzero targets. Put $C=[C_1,C_2]$, $G=C^\top C$, $F_i^2=\operatorname{tr}(G_{ii})$, $s^2=pq$. Diagonal blocks have size 32. The following rational test brackets the **optimum** in (16), even when the two products do not share a system of left singular vectors. An approximate eigenvalue alone is never used as a proof. The test also applies after dividing $C,s$ by the same positive scale.

## Upper certificate

Choose any two rational 64-by-64 matrices $Q,X$. Put $R=I-QX$, $B=R^\top G R$. Then a valid upper bound on (16) is
$$
 U=\max_i\frac{rs^2+s^2\operatorname{tr}(Q^\top G Q)+
              \operatorname{tr}(B_{ii})+\|X_i\|_F^2}{F_i^2}.        \tag{17}
$$
Indeed use the relaxed trial $M=CQ$ and batches $X_i$ in the normalization of the [biased model](shrink.md), padding zeros up to $r$. Here $M$ is the weight center divided by $\sqrt p$, and $X_i$ is the input center times $\sqrt p$. The four numerator terms are the noise constant, weighted shared size, squared bias, and batch size. Thus the relaxed optimal weighted loss at **every** price is below the corresponding weighted sum of trial losses. By (14), the actual optimum agrees with that support. The all-budget theorem gives the bound. The trial need not itself satisfy the range or common-map constraints. This last distinction is essential.

## Lower certificate

For any price $0\le t\le1$ put $W=\operatorname{diag}(tI_{32},(1-t)I_{32})$. Use a candidate $C R/\eta$ for $\eta>0$. Require, on the support of the diagonal $W$ and with the reciprocal taken there,
$$
             \eta^2s^2 W^{-1}-B\succeq 0.                          \tag{18}
$$
A lower bound on (16) is
$$
 L=\frac{rs^2+2\operatorname{tr}(W G R)/\eta
                  -\operatorname{tr}(W B)/\eta^2}{\operatorname{tr}(WG)}.       \tag{19}
$$
To see this, write $Y=C R/\eta$. Equation (18) says $\|Y\sqrt W\|_{\rm op}\le s$. For arbitrary centers $M,V$, including any number of columns in $M$ consistent with width $r$, expand the nonnegative quantity $\|(C-MV-Y)\sqrt W\|_F^2$. The cross term with $MV$ is covered by
$$
 2\langle MV\sqrt W,Y\sqrt W\rangle\le
  2s\|M\|_F\|V\sqrt W\|_F\le s^2\|M\|_F^2+\|V\sqrt W\|_F^2.
$$
Adding the constant proves (19). Only this lower bound is valid without a no-wrap attainment certificate, still under the additive independent noise model. In a wrapping model even that noise assumption can fail.

## Finding the small matrices

For a trial price write $D=\sqrt W$ and $DGD=V\operatorname{diag}(\tau^2)V^\top$. Set
$$
 z_j=(\tau_j/s-1)_+,\quad
 Q=DV\operatorname{diag}(\sqrt{z_j}/\tau_j),\qquad
 X=\operatorname{diag}(1/(1+z_j)) Q^\top G ,
$$
taking a zero quotient at zero. This is the relaxed optimal frame and its common input ridge solution. Its residual has singular values $\min\{\tau_j,s\}$ **after price weighting**, exactly the needed dual cap at $\eta=1$. For a single positive price or at the endpoints use the optimal conditional choice of the unpriced batch as in the width theorem. The two task losses are uniquely determined by $MM^\top$ at that price, which is the continuous spectral function $(\sqrt{C W C^\top}/s-I)_+$. No projection is lost at the width cut. If the first relative loss is larger than the second, the upper envelope in (16) has positive slope there, otherwise nonpositive. In detail the derivative of $h(t)$ is the first loss minus the second by comparison with optimizers at neighboring prices. The sign of the ratio derivative is the sign of $D_1 F_2^2-D_2 F_1^2$. Concavity of $h$ makes this sign cross at most once, allowing an interval of equality. This supplies a one-dimensional bisection, with endpoints included.

Quantize the proposed $Q,X$ on dyadic meshes and permit $\eta$ a small rational slack above one. All traces, comparisons and the denominator of (19) can now use integers and rational numbers. Certify (18) independently. Failed checks leave the proposed lower endpoint unproved. The data needed are one **exact** 64-by-64 Gram and the format. No stored singular direction among the $m$ outputs is needed.

## A lower matrix test using small integers

Take the required positive-support submatrix in (18), rescale by any positive rational, floor every entry and subtract $nI$ for its dimension $n$. The new symmetric matrix is a Loewner lower bound by diagonal dominance of the difference. For a strictly positive pivot $a$ and its column $v$ below the diagonal, subtract $\lfloor vv^\top/a\rfloor+(n-1)I$ from the trailing block. This is again a lower bound on the exact Schur complement by the same dominance argument. If all pivots are positive the original test passed. Reject any nonpositive pivot as inconclusive. The calculation can use exact integer quotients, including floor toward negative infinity, with no floating positivity decision.

This test is **sufficient** and may lose near singularity. The two rational certificates can instead be checked using ordinary exact arithmetic on all leading minors when positive definiteness has slack. Dense replay needs a constant number of $64^3$ scale matrix operations per certificate plus scalar rational comparisons. Storage of this analysis evidence and obtaining the original products and exact Gram are separate from the transmitted bit costs.
