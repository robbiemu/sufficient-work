# Finite-rate invariants with adapted scales and shared factors

GaugeFloors targets the whole published Open Problem 4. The source asks for a finite-rate converse across clipping, correlated rounding, and vector or nested-lattice quantization, including how codebook geometry, overload, and factor reuse enter. Sao et al.'s proved lower bound uses an independent dither model with separate ranges for the rows of the first factor and columns of the second. The [fixed-grid GF draft](gauge-floors.pdf) studies absolute ternary grids and adjacent rounding. This note crosses the grid assumption and the reuse assumption in an explicit finite-rate model. [Sao et al., §3 and Open Problem 4](https://arxiv.org/html/2609.05641v1#S10)

## One pair with separate row and column ranges

Assume a signed scalar grid includes zero and both endpoints, each first-factor row and second-factor column uses its own maximum absolute coefficient as range, and the real transforms and scales have no charge in the objective. For every rectangular pair $A,B$, free outer orthogonal axes and an invertible inner change admit **zero product error**, with nearest rounding or with any coupling of adjacent-level marginals.

To see this for arbitrary ranks, put $r=\operatorname{rank}(AB)$, $a=\operatorname{rank}A$, $b=\operatorname{rank}B$, and let the inner dimension be $k$. Choose outer axes from the singular directions of $AB$, extending the left basis within $\operatorname{im}A$ and the right basis within $(\ker B)^\perp$. Select $r$ paired inner coordinates, with coefficients $\sqrt{\sigma_i}$ in both factors, giving the nonzero singular values of the oriented product. Use a further $a-r$ inner coordinates for the extra left directions and a disjoint $b-r$ coordinates for the extra right directions. This fits because $a+b-r\le k$. The additional coefficients can be ones. The pair has the same oriented product, exterior image of the first factor, and exterior kernel of the second factor. The inner-orbit lemma in Appendix B of the [fixed-grid draft](gauge-floors.pdf) places it in the original inner orbit. Each row of the left factor and each column of the right has at most one nonzero, which is already an endpoint. Every rounding law specified above is exact.

Forced proportional clipping gives a different exact law in inner dimension one. If independently selected row and column ranges are $\alpha$ and $\beta$ times their own maxima with $\alpha,\beta\in[0,1]$, the factors clip to $\alpha A,\beta B$ in every gauge, and the clipped entries lie on endpoints. Thus the exact squared error is $(1-\alpha\beta)^2\|AB\|_*^2$, since the product has rank at most one. This identifies one precise setting where the overload rule supplies a positive nuclear-norm term.

For general fixed decoder budgets, any decoded product $Z=UV$ with $\|U\|_F\|V\|_F\le M$ satisfies $\|Z\|_*\le M$. This holds atomwise, so it survives arbitrary correlation. If $\sum_i\sigma_i(K)>M$, projection onto the nuclear ball gives the spectral lower bound $\sum_i\min(\sigma_i(K),\tau)^2$, where $\sum_i(\sigma_i(K)-\tau)_+=M$ when $M>0$. For $M=0$, the bound is $\|K\|_F^2$; for $\|K\|_*\le M$, it is zero. This follows by singular alignment and Euclidean projection onto the nonnegative simplex. The choice of available code cells and the ability to reach alignment determine whether equality holds.

## A sharp same-Gram separation with reuse

Use one stored decoded ternary factor for five products $C_i=A B_i$, where $A$ is invertible $2\times2$ and each $B_i$ is a column. The inner change and the left axes are shared. The right axes may be chosen separately. Use the signed ternary grid with an AbsMax range for each row of $A$ and each column $B_i$. The loss is the sum of the five squared errors after the transforms are undone.

In each realization a decoded right column lies on one of four lines, those of $e_1,e_2,e_1+e_2,e_1-e_2$. The common left decoder and outer inverse send them to at most four output lines. Five unit targets therefore force at least one pair to share a line, unless one output is zero and already costs one. For unit $u,v$, the minimum sum of squared distances to a common line is

$$
2-\lambda_{\max}(uu^\top+vv^\top)=1-|u^\top v|.
$$

The corresponding lower bound for the five products is $\min_{i<j}(1-|C_i^\top C_j|)$. It holds pointwise for any coupling and for any exact change of basis. More generally, with at most $R$ output lines and unit targets, a lower bound is the number of targets minus the maximum sum of these leading group eigenvalues over partitions into at most $R$ groups, using each group's sum of outer products. This lower bound allows each line to be chosen freely. A shared finite codebook can constrain their relative placements further.

Take the five unit targets

$$
 \frac{(5,1)^\top}{\sqrt{26}},\quad
 \frac{(5,-1)^\top}{\sqrt{26}},\quad
 e_2,\quad
 \frac{(1,1)^\top}{\sqrt2},\quad
 \frac{(1,-1)^\top}{\sqrt2}.
$$

The maximum absolute pair inner product is $12/13$. With $A=I$ and identity transforms, nearest rounding attains the converse $1/13$. Only the small coefficients of the first pair are rounded to zero, costing $1/26$ each. Thus $1/13$ is the exact global nearest-rounding loss. The lower bound applies to stochastic policies with the same reuse, including all marginal-preserving couplings.

Now use the five targets

$$
e_1,\quad e_1,\quad e_2,\quad
(\sqrt6,\sqrt7)^\top/\sqrt{13},\quad
(\sqrt6,-\sqrt7)^\top/\sqrt{13}.
$$

Again take supplied $A=I$. The inner change $\operatorname{diag}(\sqrt6,\sqrt7)$ makes the decoded shared factor and every right column exact with their own ranges. The exact error is zero for deterministic and adjacent stochastic rounding. Both families have the same individual singular values and the same aggregate Gram $\sum_i C_i C_i^\top=\operatorname{diag}(38/13,27/13)$. In particular both the individual nuclear norms and the nuclear norm of the stacked product agree. The angular relation between separate products supplies the missing information in this example. [Exact replay](../scripts/exact_gf_followup_examples.py)

## Exact zero-error criterion with finite vector directions

The same setup allows matrix right factors $B_i\in\mathbb R^{k\times n_i}$ when the shared left factor $A$ is $k\times k$ invertible and the combined products $C_i$ span the output space. Consider any finite set of right code vectors, with one free common scalar per column, and a specified set of admissible decoded shared left factors. Assume the decoded factors reproduce themselves as inputs to their quantizers. With shared left orthogonal $L$ and separate right orthogonals, zero error is attainable exactly when some invertible admissible shared left code $S$ and some shared $L$ satisfy

$$
S^{-1}L C_i C_i^\top L^\top S^{-\top}
 =\sum_{j=1}^{n_i} s_{ij}^2 z_{ij}z_{ij}^\top
$$

for every $i$, for nonnegative scalars $s_{ij}$ and allowed vectors $z_{ij}$. In the necessary direction take any realization with zero error. The combined rank implies $S$ is invertible and the equality follows from the decoded right columns. For sufficiency form $D_i$ from these columns. The row-Gram equality gives $S D_i=L C_i R_i$ for some orthogonal $R_i$. Take the common inner gauge $A^{-1}L^\top S$, which produces the exact factors $S,D_i$; rounding then preserves them. Fixed codewords without free scaling give the same implication using their allowed magnitudes. This describes zero attainability and shows why a shared congruence of separate Grams matters even if every task uses its own right axes.

## What remains in the published problem

These results resolve named regimes with a common loss function. Adaptive scales can remove the ordinary nearest-rounding floor for one pair, while reuse can restore a sharp floor with matched aggregate Gram matrices. Absolute decoder budgets yield a pointwise spectral converse. Positive distortions for arbitrary shared vector codebooks still require controlling the admissible placements of the decoded outputs. A nested-lattice rate model also has to specify index budgets and what the decoder obtains as side information. In the cited nested-lattice work the separate encoders obey a bits-per-entry budget and the Gaussian converse is for a stated source distribution, alongside constructive guarantees for individual deterministic pairs. That is a different optimization regime from a prescribed finite set of decoded rays. A model-explicit OP4 solution needs sharp converses and matching constructions in those regimes as well. [Ordentlich and Polyanskiy, Optimal Quantization for Matrix Multiplication](https://arxiv.org/abs/2410.13780) · [Sao et al., static reuse](https://arxiv.org/html/2609.31641v1#S4)
