# One strict ranking pair with two possible update decisions

**Reproduced [contrast.py](../../span/contrast.py) under the [fixed-set contract](../../plans/paid-radius.md).** For `public_relations` at $(8,8,9,9)/34$, the 330 full observations determine the strict full order. With the supplied head order, they leave the centered cosine on either side of $4/5$.

The [independent check](check.py) rebuilt both archived binary64 key tables. Both strict orders match the signed squares $(d_i^\top w)|d_i^\top w|/n_i$ computed exactly, and the measured orders agree at this request. The top 16 share 13 rows. Head alone selects 13, 26 and 28, full alone 35, 42 and 52, using zero-based IDs. The radius is $1/17<1/16$. Even allowing ties, the winner inequalities for these two sets have empty intersection on each of the four rays. The masks match the [paid witness](../../span/regions/paid-04.json). This check does not establish the first refusal radius.

## Construction

Use the 64 squared lengths, 256 dots and ten entries of the **symmetrized** query Gram. The raw full table is slightly asymmetric. For a fixed orthogonal head subtract its observations first. Exact elimination gives four positive query pivots and 64 positive residual squares. The original claim takes no fixed block and supplies the head list separately.

Scale each centered update by 64, giving coefficients 3 and $-1$. On the 58 common rows the largest weighted residual length is smaller than the sum of the rest. By [planar polygon closure](../../probes/completion.md) their contribution to both updates can vanish. Align the head-only residuals on one axis and the full-only ones with sign $s=\pm1$ on that axis. For their respective length sums $U,V$, the two residual contributions are $3U-sV$ and $-U+3sV$. Two dimensions beyond the query span suffice. Rounding lengths down on a $2^{-48}$ grid costs at most 12 grid units per contribution. The checker propagates this error through both squares and the product.

## Separate test with a fixed orthogonal head

Let $P$ be the entire measured $68\times68$ readout Gram and $M$ the forward binary64 sum of [all 52 components](../../selection/qwen.py), including both tied cross terms. Replacing the 330 observations with archived values gives $P_0,M_0$, retaining every candidate off-diagonal. All leading minors of $P,P_0,M-P,M_0-P,M_0-P_0$ are strictly positive, so each has rank 68. A single realization of the indicated head stays fixed while only the orthogonal complement changes. The constructed pairs use at most six dimensions plus the fixed block. Each displayed cosine is truncated with error below $10^{-9}$.

| Full observations | Fixed block | $s=+1$ | $s=-1$ |
| --- | --- | ---: | ---: |
| Archived | Supplied order only | 0.921788024 | 0.602765022 |
| Archived | $P$ | 0.930931071 | 0.702253396 |
| Archived | $P_0$ | 0.930931071 | 0.702253396 |
| Measured | $P$ | 0.930931071 | 0.702253396 |

The original adverse angle is **impossible** with both sets of archived observations and an orthogonal head. In each block project onto its own queries, giving projected updates $p,q$ and residual lengths $r_i$. Sum over head and complement to get
$$
L=\sum\|p+q\|^2,\qquad
D=\sum\left(\|p-q\|^2+16\Big(\sum_{i\text{ switched}} r_i\Big)^2\right).
$$
For full updates $x,y$, orthogonality and the triangle inequality give $\|x+y\|^2\ge L>D\ge\|x-y\|^2$. By AM–GM the cosine is at least $(L-D)/(L+D)>0.679$, even with all head candidate off-diagonals free.

## Numerical reference and scope

$M$ gives **0.932148936** at the same precision. Exact component summation and $M_0$ agree to those digits. The measurements differ from the archive on 296 full and 299 head entries, all within the $1/1024$ allowance. This separates the measured reference from the exact archived contract.

For LESSER this shows ambiguity in update alignment despite strict rankings. The witnesses allow arbitrary residual orientations. They impose no anchor means, stochastic independence or model equations. The tied readout need not be an orthogonal parameter block. Acquisition, ideal gradients, population risk and the cutoff savings required by [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain unchecked. One follow-up is which extra aggregate measurement rules out the adverse completion.

Internal Codex audit using Python 3.11.15 and the standard library. Run from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/strict-pair"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/span/contrast.py" | cmp - "$x/span/contrast.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
