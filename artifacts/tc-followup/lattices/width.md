# Reusing a short batch at a fixed bit budget

Suppose a server holds $A$ with $k$ input coordinates and two batches $B_i$ of 32 columns each. A receiver only has to recover $C_i=AB_i$ for those columns. It will receive one shared quantized matrix of $m$ rows and two quantized batches. This can describe shipping the factors for two preselected groups of requests to another decoder. Each matrix has inner width $r$ specified publicly. This task is different from serving arbitrary later inputs. It permits a joint, data-dependent encoding stage. Measure the two expected squared Frobenius errors separately.

Use the [no-wrap, independently dithered nested fields](frontier.md#contract). Weight fields have unit fine steps, $2^b$ coarse steps and $b$ bits per coordinate. Input fields have fine step $d$, coarse step $256d$ and 8 bits. The field indices use $r(bm+512)$ bits. A common 16-bit unsigned header $u=256e+j$ means $d=(1+j/256)2^{e-128}$ with $0\le e,j<256$. There is no scale for individual columns or rows. No saturation or skipping. The receiver decodes all fields with the shared randomness and multiplies. The [measurement rule](../plans/lattices.md) chooses one header **before** varying the price. We prove exact optimality at that header. Optimizing over code formats or all headers is a different question.

## A rank limit costs exactly the spectral tail

In the [biased model](shrink.md), allow maps $L\in\mathbb R^{k\times r}$ and $R\in\mathbb R^{r\times k}$ with centers $AL,RB_i$. In this section
$$
 P=pI_r,\quad Q_i=qI_r,\quad p=m/12,\quad q=32d^2/12,\quad \sigma=\sqrt{pq}.
$$
Writing $\tau_j$ for decreasing singular values of $[\sqrt\lambda C_1,\sqrt{1-\lambda} C_2]$ and padding with zeros, define
$$
 h(\lambda)=r\sigma^2+\sum_j\tau_j^2-\sum_{j\le r}(\tau_j-\sigma)_+^2. \tag{13}
$$
This is a universal lower bound on the weighted objective. If every price admits its minimizing frames inside the cells, including the interpolation at ties described below, it is the exact support. [The all-budget formula](frontier.md#every-budget) then gives infeasibility, a deterministic attaining construction at every feasible budget and a matching lower bound. The loss includes all $r$ noise directions even when the product is zero. For $r\ge64$ no nonzero mode is removed by the rank constraint.

To prove this, take $M=W/\sqrt p$ and optimize the two batches by (10) in the biased model. The weight trace charges $\sigma^2\|M\|_F^2$. In (11) a squared singular value $z_j$ of $M$ captures $\tau_j^2 z_j/(1+z_j)$ relative to zero. Rearrangement pairs the largest $z_j$ with the largest $\tau_j$. At most $r$ can be positive. The best $z_j$ are $(\tau_j/\sigma-1)_+$ on the first $r$ and zero elsewhere. Substitution gives (13), including the **whole** discarded squared tail. Active left vectors lie in $\operatorname{im}A$, hence the maps in the biased proof still work with their new sizes.

At a tie across the rank cut, choose any subspace of the tied block of the prescribed retained dimension. The corresponding orthogonal projectors form a compact connected set. Indeed orthogonal conjugation by determinant-one matrices suffices, using a sign flip that commutes with the diagonal projector if necessary. In a one-dimensional block there is a single choice. The unpriced task's distortion therefore sweeps an interval. The other modes either have a fixed projector and equal coefficients or vanish. All right rotations have the same losses. Compactness of the graph follows from the uniform singular value bound and closed optimality equations. This supplies the endpoint and kink argument even if the joint rank exceeds $r$.

## A test using only three types of norm

Let $a$ be the largest row norm across the individual $C_i$, $c$ the largest column norm, $F_i=\|C_i\|_F$. For $r$ a power of two set
$$
 \gamma^2=\min\{1,\ (347/250)\lceil\log_2(4r(m+64))\rceil/r\}.
$$
Use the smallest positive header step for which
$$
 \sigma\ge\gamma^2 ma/[3(2^b-1)^2],\qquad
 \sigma\ge\gamma\sqrt{32/12}\ c/255.                    \tag{14}
$$
If none exists abstain. **Passing (14) guarantees the exact support at every price.** Only a different internal rotation may be needed for each construction. The same test also works for tighter rank cuts.

Here are the bounds behind the test. Let $T_\lambda=\lambda C_1C_1^\top+(1-\lambda)C_2C_2^\top$. Since $MM^\top\preceq\sqrt{T_\lambda}/\sigma$, each shared row has squared norm at most $pa/\sigma$ by Cauchy–Schwarz on its diagonal. The estimated input columns have lengths at most $c/(2\sqrt p)$ from (10). Both statements hold for **every** minimizing frame just constructed.

A normalized Hadamard matrix times a diagonal of independent signs simultaneously makes all absolute components at most $\gamma$ times their vector's norm. More precisely at least half the sign patterns do this, and one suffices. For a given nonzero vector each normalized component has moment generating function bounded by $\exp(t^2/(2r))$, by multiplying $\cosh x\le\exp(x^2/2)$. The chance of exceeding a threshold $g$ in magnitude is at most $2\exp(-rg^2/2)$. Take a union bound over $r(m+64)$ coordinates using $347/500>\log 2$. Where $\gamma=1$ the assertion holds deterministically by orthogonality. Rotate all weight rows and input columns by the same matrix, preserving the product, noise terms and the linear-map condition. Equations (14) put the components within $(2^b-1)/2$ and $255d/2$ respectively. A sign search verifies actual ranges before encoding. Exhaustion has a finite $2^r$ bound. Independent uniform trials with verification need at most two tries in expectation. An arbitrary sign pattern need not succeed.

For $r\ge64$ and both products nonzero, a stronger usefulness requirement is guaranteed by
$$
      r\sigma^2+16\sigma\max_i F_i\le\tfrac14\min_i F_i^2.    \tag{15}
$$
Every mixed product has rank at most 64, hence nuclear norm at most $8\max_i F_i$. Equation (13) is bounded by the left of (15). The least simultaneous relative error is exactly
$$
       \max_{0\le\lambda\le1}
            \frac{h(\lambda)}{\lambda F_1^2+(1-\lambda)F_2^2}. \tag{16}
$$
Indeed the two target losses must dominate every supporting price, and by the all-budget theorem this suffices. A failed (15) leaves room for a favorable (16). In the other direction $4r\sigma^2>\min F_i^2$ rules out the target at this header even for wholly unrestricted centers.

## Cost and a boundary

Computing the test directly costs the original products and a scan. Exact dyadic inputs permit testing (14) and (15) by squaring nonnegative quantities, followed by binary search over 65,536 headers. A bound on $a,c$ also suffices. Searching for a price and evaluating (13) use only the $64\times64$ Gram of the concatenation. Forming that Gram takes $O(64^2m)$ arithmetic operations. Each spectral evaluation costs $O(64^3)$ in dense numerical arithmetic. Lifting an eigenframe, computing the centers and verifying a trial add work proportional to $64^2 m+r(m+64)\log(2r)$ when $r\ge64$. The maps can be implemented through the product factors without explicitly forming $A^+$. A tied price may need the additional subspace search from the all-budget argument. Exact equality checks require appropriate exact arithmetic. The packet cost excludes encoder computation, shared randomness and any rounding of real dither by a hardware implementation. Multiplication at the receiver costs $64mr$ multiply-adds versus $64mk$ at the original width. The sender can already incur the entire original cost. Comparing to $16\cdot64m$ raw output bits is a size check alone.

For $m=r=64$, $k=64$, $A=I$ and both batches zero, every price costs $r\sigma^2$ even though a zero output would have zero error. More generally, take both batches to have just their first entry equal to $8\sigma$. Even the constant term excludes a quarter of the zero-predictor loss. Shrinking the step changes that comparison. For a fixed nonzero case where (14) fails, the optimum may still fit. In particular the row bound discards the subtractive threshold in $z_j$. [Permitting whole-period wrap](wrap.md) gives a separate phenomenon even when the no-wrap optimum fits.
