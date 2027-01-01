# A missed set of columns, and how to find it

In the [two-set problem](../../docs/hs-pair.md#next-investigation) put $r=\sqrt n$, $U=F_R/\sqrt n$, $V=(FD)_T/\sqrt n$, $G=[U;V]$. The systems individually have orthonormal rows. Can a rough word always be repaired by an alteration small at **every** site, as in the first part of [balancing](balance.md)?

## Small positive eigenvalues can matter at every row

Take binary vector spaces $X,Y$ each of size $r=4^k$, $k$ large, and raw Walsh on $X\times Y$. Use rows
$$
                     R=X\times\{0\},\qquad T=X\times\{q\}
$$
where $\chi_q(y)$ is the first-bit sign. In $Y$ take a linear subspace $A$ of size $m=2\sqrt r$ containing the first unit vector. Put $E=X\times A$, $D(x,y)=\chi_q(y)(-1)^{1_A(y)}$ on the diagonal. This is balanced by toggling that bit. The two systems agree off $E$ and are opposite on $E$. Thus $UV^\top=(1-2m/r)I_r$ and $GG^\top$ has $r$ small positive eigenvalues $2m/r=4/\sqrt r$.

For every real $z$, adding the two squares and using Parseval in $x$ gives
$$
       \|Gz\|^2=\frac2r\sum_x\left[
            \big(\textstyle\sum_{y\in A}z(x,y)\big)^2+
            \big(\textstyle\sum_{y\notin A}z(x,y)\big)^2\right].            \tag{1}
$$

Partition $X$ into any $K$ cosets of a coordinate subspace of even dimension. On each coset take a sign $a(x)$ with raw Walsh peak $\sqrt{r/K}$ when extended by zero. For a space of dimension $2l$ use $(-1)^{u\cdot v}$ on pairs of $l$-bit strings. Summing in $v$ leaves one term of magnitude $2^l$ in every Walsh coefficient. Use the same construction on $Y$, replacing its values on $A$ by $+1$, to obtain $b(y)$. The peak of $b$ and of $\chi_q(-1)^{1_A}b$ is at most $\sqrt r+2m=5\sqrt r$ by comparing each with the original word or its modulation.

On each piece the word $a(x)b(y)$ has both raw peaks at most **five times** the square root of its support size. The pieces satisfy the rough premise used in the correction procedure. Under **every** choice of one orientation per piece their joined word $s$ is constant on each $\{x\}\times A$. Consequently
$$
         \|Gz\|^2\ge 2m^2(1-\delta)^2=8r(1-\delta)^2
                  \quad\text{if }\|z-s\|_\infty\le\delta\le1 .
$$
Even $\delta=1/4$ cannot meet the target $2(1+10^{-5})r$. For a sign at Hamming distance $f$ from $s$, Cauchy–Schwarz in (1) gives at least $2(m-2f/r)_+^2$. Passing needs at least $(2-\sqrt{1+10^{-5}})r^{3/2}/2$ changes. This lower bound is sublinear in $n$. It limits uniform corrections to these words. Other partitions and unrestricted replacement remain possible. The sign $z(x,y)=\chi_q(y)$ has energy zero.

## A product can locate an unknown defect through a rotation

Suppose there exist a real orthogonal $r$-by-$r$ matrix $O$ and a set $E$ with
$$
        V=O U S_E,\qquad
        \|U_E U_E^\top\|_{\rm op}\le 1/2-\kappa,\qquad
        |E|/n\le(8L)^{-2},                                               \tag{2}
$$
where $S_E$ flips the columns in $E$, $U_E$ is the restriction to those columns, and $1/\kappa,L\ge1$ are known and polylogarithmic. Assume the [rough call](balance.md#a-sufficient-algorithm-under-two-explicit-hypotheses) for $U$ alone on arbitrary supports with factor $L$. The algorithm needs neither $O$ nor $E$ nor a pairing of rows. In (1) the defect density and the operator norm of $U_E U_E^\top$ both equal $2/\sqrt r$, so (2) applies eventually even though the unmodified spectral hypothesis fails.

Get actions of $C=VU^\top$ via the physical tables. Then
$$
             C=O M,\qquad M=I-2U_EU_E^\top,\qquad 2\kappa I\preceq M\preceq I.
$$
For any fixed row index $i$ of $U$, compute
$$
     V^\top C\sum_{j=0}^{J}\binom{2j}{j}4^{-j}(I-C^\top C)^j e_i .
$$
The infinite series is $M^{-1}$ by the binomial theorem. The vector therefore approximates $V^\top O e_i=S_E U^\top e_i$. Since $\|I-C^\top C\|\le1-4\kappa^2$ and the coefficients are at most one, choose $J=O(\kappa^{-2}\log(2n/\kappa))$ to make the geometric tail less than $1/(2\sqrt n)$. The signs determine $E$ by comparison with row $i$ of $U$ at all positions at once. The scalar denominator for a $C$ application is $n$ in raw units. Keeping the factor $1/\sqrt n$ in the last transpose separate, all numerators have $O((J+1)\log(2n))$ bits. As in [product accounting](balance.md#product-accounting-and-a-failure-test), signed digit splitting costs polylogarithmically many bounded products and near-linear extra work.

Use the rough call once on $E$. It gives $\|U_E z_E\|\le\sqrt r/8$. On the remaining columns $J_0$, $U_{J_0}U_{J_0}^\top=I-U_EU_E^\top\succeq I/2$. Apply the [balancing algorithm](balance.md) with $b=1$, $e=1/4$, $p=0$, $\gamma=1/2$, $h=r$, to $U_{J_0}$, retaining the original $n$ as the normalization and padding each product by zeros. To spell out the restriction, divide $J_0$ into $K$ nearly equal classes of size at most $2n/K$, increasing $L$ by $\sqrt2$ for the column norm bounds. The residual satisfies $EE^\top\preceq (2n/K)(I-B)^{2t}B$ in that proof's notation, with no exceptional eigenvalues. Its trace is still at most $2h/K$. All coordinate and rounding estimates use at most $n$ positions, and the rough call is still available on every requested subset. Thus $\|U_{J_0}z_{J_0}\|\le\sqrt r/4$. The joined word satisfies
$$
     \|Gz\|^2=2\|U_E z_E\|^2+2\|U_{J_0}z_{J_0}\|^2
                   \le 5r/32 < 2r.
$$
The costs are polylogarithmically many rough calls and physical bounded products, with near-linear remaining work, for sufficiently large dyadic widths as above. The localization step does not require the rough call.

The polar calculation can fail if the largest eigenvalue of $U_EU_E^\top$ reaches $1/2$. Even a small set can carry a whole direction, so the operator bound cannot be inferred from density. For example take $E=\{x_0\}\times Y$ in the Walsh layout. The unit constant on that fiber belongs to the row space of $U$. Then $M$ acts by $-1$ on the corresponding coefficient vector and the orthogonal polar factor of $C$ absorbs this reflection. The inferred defect set is empty. In this example $V$ itself is an orthogonal rotation of $U$, so an empty defect is also a correct alternative representation. The test addresses discovery of sufficient structure, not unique recovery.
