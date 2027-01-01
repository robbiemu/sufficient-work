# What every early answer must look like

The [row-trial lower bound](trials.md) applies to two copied rows. Here is a statement about **every** sign word after a short transcript in the same model. On the same adversarial path any guaranteed word must distribute its squared Walsh coefficients over a positive fraction of the ambient dimension. Even choosing the contributing frequencies after seeing all replies cannot avoid this condition.

Use the same public columns, $D$, order $n=r^2\ge256$, and strengthened trials revealing all eight physical assignments of one queried frequency block. Allow the queries by row label or by frequency. In addition one can give the solver an arbitrary entry or any part of a row by counting it as one such trial. There are no other observations. After $t\le r/4$ trials use the answers in [the row-order construction](trials.md#hiding-the-row-order). For any guaranteed passing sign $z$, write $\widehat z=Wz/n$ for its normalized Walsh coefficients. Then
$$
      \sum_{i\notin J}\widehat z_i^2\ge 1/32
        \quad\text{for every } |J|\le n/256,\qquad
      \|\widehat z\|_1\ge\sqrt n/40 .
$$
The same statements hold for $Dz$. A sign chosen without observations can have all the spreading needed here. No lower bound on the work to construct an arbitrary sign is asserted.

## Four reserved measurements in each block

For block $b$ indexing all bits above the first three, let
$$
 e_b=\widehat z_{0,b}^2+\widehat z_{4,b}^2+
          \widehat{Dz}_{1,b}^2+\widehat{Dz}_{5,b}^2,\qquad
 q_b=\sum_{a=0}^7\widehat z_{a,b}^2 .
$$
Here $e_b$ is precisely the contribution to $E(z)/n$ when the four designated roles in that block are assigned as in a bad block. Since $D$ preserves the block, $q_b$ is unchanged on replacing $z$ by $Dz$, and $e_b\le2q_b$.

For every sign $z$,
$$
                              \sum_b e_b\ge1/4.
$$
Indeed fix the high input bits. On each slice $x_2=c$ of the remaining eight sites let $u_c$ be the sum of the four signs, $v_c$ their inner product with $(-1)^{x_0 x_1+x_0+c}$. The product of these four test signs is negative. Thus either $|u_c|\ge2$ or the four signs are balanced and $|v_c|=2$ by parity. The four low-bit raw responses have sum of squares $2\sum_c(u_c^2+v_c^2)\ge16$. Divide by $8^2$ and average over the fixed high bits. Parseval on those high bits gives the claim. This also explains the minimum 16 in the [eight-column enumeration](trials.md).

## Completing the most consequential blocks

In addition to the blocks already assigned, declare the $r/4$ largest $e_b$ among unassigned blocks bad. This is feasible since at most $r/2$ blocks in total are involved. Complete arbitrarily. A successful word on all completions has sum of $e_b$ on these two lists together at most $2(1+10^{-5})/r$. Thus on the remaining blocks
$$
              \sum_{\rm remaining} e_b\ge1/9,\qquad
              \max_{\rm remaining} e_b\le 9/n .
$$
The constants use $r\ge16$.

Discard also every remaining block meeting $J$. The sum of $e_b$ left is at least $1/9-9/256>1/16$. Applying $q_b\ge e_b/2$ gives the squared tail bound. For the norm, sum $\sqrt{q_b}\ge\sqrt{e_b/2}\ge e_b\sqrt{n/18}$ on the original remaining blocks. Each block contributes at least $\sqrt{q_b}$ to the absolute sum of either coefficient vector, which proves both assertions.

For example, a word obtained by applying one common pointwise function to the low three bits and the same $k$ adaptively chosen Walsh rows at every site is supported on at most $8\cdot 2^k$ frequencies by expansion as a function on binary inputs. Thus on this path such a choice requires $k>\log_2 n-11$, even with arbitrary nonlinear processing of those bits. The squared tail lower bound also prevents rescue by fewer than $n/128$ sign changes from any word with the specified sparse support. This argument permits either globally signed choice of each row.

This is a constraint on successful outputs under the stated observations. One full product on a freely designed vector or cheap reads in many different rows can change the set of consistent completions. On the present layout even a blind quadratic sign already gives both exact flat spectra.
