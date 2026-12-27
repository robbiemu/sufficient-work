# When the encoder may bias the factors

Keep the pre-agreed nested lattices, independent subtractive dithers, no wrap and fixed message lengths of the [gauge model](frontier.md#contract). Now the encoder may choose the centers given to the quantizers. They need not multiply exactly to the original products before rounding. This includes deterministic pre-clipping that puts every vector in the allowed set. The optimal encoder can be implemented by **one common pair of linear maps** on the factors. The conclusion holds even for rank-deficient weights and batches with just a few columns.

## Two models with the same answer

Allow arbitrary real centers $W\in\mathbb R^{m\times k}$ and $V_i\in\mathbb R^{k\times n_i}$ at the encoder satisfying (1) in the gauge note. Give the encoder the two original products or their factors. A more restricted encoder must take $W=AL$ and $V_i=RB_i$ for one common pair of $k\times k$ matrices $L,R$. They may be singular. They must be fixed before the dither and are needed only at encoding. Both formulations charge exactly the same fixed fields, including fields with zero centers. One may also impose a finite spectral ceiling
$$
                  \|WP^{-1/2}\|_{\rm op}\le a,\qquad 0\le a\le\infty .
$$
Here $a=\infty$ omits that extra constraint. This ceiling limits transformed weight size, independent of which batch is served. We measure squared product error relative to the **original** $C_i=AB_i$.

Use $S_i=P^{1/2}Q_iP^{1/2}$, $c_i=\operatorname{tr}S_i$ as before. Work directly with $T_i=C_iC_i^\top$. For mixture weight $\lambda$ on task one, let $\tau_j^2$ again be the top $k$ eigenvalues of $T_\lambda=\lambda T_1+(1-\lambda)T_2$ in decreasing order, padding with zeros if needed. The common weight ensures rank at most $k$. Let $s_j$ be the $k$ eigenvalues of $S_\lambda$ in increasing order. Put
$$
 z_j=\min\{a^2,\,(\tau_j/\sqrt{s_j}-1)_+\},\quad
 w_a(\lambda)=c_\lambda+\sum_{j=1}^k\left(s_j z_j+\frac{\tau_j^2}{1+z_j}\right).
 \tag{8}
$$
Without the spectral ceiling this simplifies to
$$
       w_\infty(\lambda)=c_\lambda+
                 \sum_j\bigl(\tau_j^2-(\tau_j-\sqrt{s_j})_+^2\bigr).
$$
Each weighted product singular value competes with its own noise level. In the high-signal range with all $\tau_j\ge\sqrt{s_j}$ and no ceiling, $c_\lambda=\sum s_j$ cancels exactly, leaving the weighted nuclear expression $2\sum_j \tau_j\sqrt{s_j}$. At lower signal the quadratic branch is essential.

**Test before use.** Let $t_+=\max_i\|C_i\|_{\rm op}$, $s_-=\min_i\lambda_{\min}(S_i)>0$, and $u=\min\{a,\sqrt{(t_+/\sqrt{s_-}-1)_+}\}$. Check that every field has the following Euclidean headroom inside its eroded coarse cell $V_c\ominus V_f=\{z:z+V_f\subseteq V_c\}$.
$$
 r_{\rm weight}\ge u\sqrt{\lambda_{\max}P},
 \qquad
 r_{\rm column\ j\ of\ task\ }i\ge
 \frac{\|C_i[:,j]\|_2}{2\sqrt{\lambda_{\min}P}}.                \tag{9}
$$
Each $r$ denotes the centered inradius of that field. Any smaller certified radius, including the bounds from the gauge note, suffices in the test. In an offline setting these quantities need no individual quantization trials. If direct products are costly one can use upper bounds, for example $\|A\|_{\rm op}\|B_i[:,j]\|_2$. Very short or rank-deficient batches require no change to the formula. Code geometry and the number of columns still affect $P,Q_i$. The test is a sufficient certificate. For a specific budget the actual centers can be checked directly.

**Result.** Under (9) the all-budget answer is (4) of the [gauge note](frontier.md#every-budget) with $w_a$ in place of $w$, in both models. One deterministic pair of encoder matrices attains it whenever feasible. The lower support holds even if (9) fails. No conclusion of infeasibility follows from a failed test alone.

## Proof and construction

Put $M=WP^{-1/2}$ and $Z_i=P^{1/2}V_i$. By centering, independence and the same trace calculation, loss $i$ equals
$$
 c_i+\operatorname{tr}(S_iM^\top M)+\|Z_i\|_F^2+\|MZ_i-C_i\|_F^2.
$$
Dropping the cell constraints for a lower bound, both last terms together have the unique minimizer
$$
 Z_i=(I+M^\top M)^{-1}M^\top C_i.                               \tag{10}
$$
This holds separately for both tasks with the **same** $M$. Replacing an unpriced input at an endpoint by (10) can only improve it. Substitution gives
$$
 D_i=c_i+\operatorname{tr}(S_iM^\top M)+
             \operatorname{tr}(T_i(I+MM^\top)^{-1}).             \tag{11}
$$

Sort the squared singular values of $M$ in decreasing order, padding to $k$ with zeros. As in the [two-trace minimization](frontier.md#why-the-scalarization-is-sharp), place the largest on the top $T_\lambda$ axes and the bottom $S_\lambda$ axes. The lower bound is now the minimum of (8) with each $0\le z_j\le a^2$ variable. The displayed $z_j$ follow by one derivative. They are already ordered, and vanish wherever $\tau_j=0$. Thus there are at most $\min(m,k)$ active singular values. For equality take $M$ with singular values $\sqrt{z_j}$ and those two eigenframes. Extra zero singular spaces need no matching. All left singular vectors with positive coefficient are in $\operatorname{im}A$, because the two signals live in that space.

These centers can be reached with just two common transforms,
$$
       L=A^+MP^{1/2},\qquad
       R=P^{-1/2}(I+M^\top M)^{-1}M^\top A.
$$
Here $A^+$ is the Moore–Penrose inverse and $AA^+M=M$. The weight and column norms obey (9) since $\|M\|_{\rm op}\le u$ and the filter in (10) has singular values $h/(1+h^2)\le1/2$ at each singular value $h$ of $M$. Thus all those solutions satisfy (1).

As in (6), a minimizing pair of symmetric orbit matrices for (11) ranges independently over rotations in the repeated blocks of $T_\lambda,S_\lambda$. For $m\ne k$ append the required zero weights on the larger side, using the value one for zero modes of $(I+MM^\top)^{-1}$. Positive modes never occur in a zero signal eigenspace. These choices give a compact graph with interval fibers in the second loss. The [sorting, interpolation and supporting-line argument](frontier.md#why-one-deterministic-gauge-suffices-at-a-kink) proves (4), including the endpoint extrema. Restricting to (10) at zero mixture weights causes no loss of the relevant endpoints. To see this even for the constrained problem, a constrained minimizer must meet the unconstrained lower bound, attained under (9), and replacing its unpriced input by (10) remains feasible by the uniform estimate. The construction by rotations requires no extra signaling.

## Interpretation

For one active signal direction of length $\tau$, the unconstrained product of the centers has length $(\tau-\sqrt{s})_+$. With a spectral cap it has length $\tau z/(1+z)$. Even choosing a zero center transmits a coset and decodes a random fine-cell error. An encoder that can skip a field or turn the dither off has a different low-signal limit. A result about feedback or arbitrary stochastic product codebooks cannot be inferred from (8).

The inverse in (10) and the spectral calculation take cubic dense arithmetic in $k$ once the thin product data are available. A thin left basis of $A$ suffices for the nonzero $T_\lambda$ modes, reducing the data preparation to $O((m+n_1+n_2)k^2+k^3)$. Exact certification of boundaries, code preparation, solving for $L,R$, applying them and decoding remain separately charged as in the [cost discussion](frontier.md#work-and-limits).
