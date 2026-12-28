# Which head information excludes the adverse update?

**Supported under the stated observation contracts.** On `public_relations` at $(8,8,9,9)/34$, the [original example](../../span/contrast.py) and [orthogonal extension](../strict-pair/README.md) reproduce byte for byte. The supplied head list allows a cosine near 0.602765. An orthogonal head matching the archived head observations excludes that angle. Both contracts still allow centered cosine on either side of $4/5$.

## Independent calculation

The [checker](check.py) recomputes both strict orders by signed squares, matching the stored keys and fresh orders. Thirteen winners coincide. Head alone takes rows 13, 26, 28 and full alone takes 35, 42, 52. On rays 0 and 2, head row 28 loses to 52 up to radius $1/25$ and full row 35 loses to 13 from there through 1. On rays 1 and 3, head row 28 always loses to 42. Key differences are affine along each ray, so endpoint comparisons cover each interval. This excludes all four rays for the pair at radius $1/17$, without locating first refusal.

Write $P$ for the measured readout Gram and $M$ for the forward binary64 sum of all 52 groups. Subscript 0 replaces the 330 observed entries by archived values, using a symmetric query Gram and retaining candidate off-diagonals. Respectively 299 and 296 entries change within the $1/1024$ allowance. The centered reference on $M,M_0$ and the exact component sum truncates to **0.932148936416**.

| Full observations | Fixed orthogonal block | Same direction | Opposite directions |
| --- | --- | ---: | ---: |
| Archived with supplied list | None | 0.921788024086 | 0.602765022006 |
| Archived | $P$ or $P_0$ | 0.930931071946 | 0.702253396780 |
| Measured | $P$ | 0.930931071946 | 0.702253396780 |
| Measured or exact component sum | Whole tied embedding $T$ | 0.930789762914 | 0.711722547419 |
| Archived | Adjusted tied embedding $T_0$ | 0.930789762914 | 0.711722547419 |

The first three rows check the extension. The last two are additional controls. Entries are witnesses truncated at 12 decimals. The checker verifies positive definiteness of $P,P_0,M-P,M_0-P,M_0-P_0$ by positive pivots, flooring each scaled Schur complement and subtracting its dimension times the identity. The symmetric rounding error has smaller absolute row sums, so this gives a lower bound in the positive semidefinite order at each step.

Subtract the fixed block and project onto the four remaining queries by exact cofactors. All 64 residual lengths are positive. Scale the centered updates by 64. The 58 common rows have weights 3 or $-1$ and can [close a polygon](../../probes/completion.md), giving zero contribution to both residual sums. Align each switched group internally. For length sums $U,V$ the switched contributions are $3U-sV,-U+3sV$ with $s=1,-1$. Enclosing lengths on a $2^{-96}$ grid and bounding the squares and product independently gives the displayed digits. Four query dimensions plus a residual plane suffice beyond the fixed block.

For the exclusion, let $p_j,q_j$ be projected updates and $r_{ij}$ residual lengths in each of two orthogonal blocks, projecting each on its own queries. For full updates $x,y$ and switched set $E$,
$$
L=\sum_j\|p_j+q_j\|^2\le\|x+y\|^2,\qquad
D=\sum_j\left(\|p_j-q_j\|^2+16\left(\sum_{i\in E}r_{ij}\right)^2\right)\ge\|x-y\|^2 .
$$
Only switched rows enter the residual difference. Since $L>D$, the dot is positive and AM–GM gives $\cos(x,y)\ge 2x^\top y/(\|x\|^2+\|y\|^2)\ge(L-D)/(L+D)$. With the 330 archived entries of each of $P_0,M_0$, this exceeds **0.679241181784** even with candidate off-diagonals free.

## The shared embedding changes the split

The [collector](../../selection/qwen.py) adds readout $P=RR^\top$, input $J=BB^\top$ and both cross terms $C=RB^\top+BR^\top$. Their sum $T$ is the tied block. For zero-based IDs $(43,29,14,3,61,12,24,21,35,30,16,34)$ give $v$ coefficients $(-3,-2,1,-2,2,-1,4,-2,-1,3,3,13)$ and zero elsewhere. The [receipt](check.txt) gives $-224<v^\top(J+C)v<-223$. Thus $T-P$ cannot be an orthogonal remainder even though $M-P$ is positive definite. With $J,C$ wholly unconstrained one could take $B=-R$ and put the entire full realization in the remaining coordinates.

For the extra controls keep $J,C$ measured, using $T_0=P_0+J+C$ in the adjusted case. The joint matrix with diagonal blocks $P,J$ and off-diagonal blocks $C/2$ is positive definite, also with $P_0$. Thus a common algebraic realization exists and can stay fixed in both completions. Only the remaining parameter coordinates vary. With just the 330 entries of the tied block and of the full Gram, the same bound exceeds **0.666711023827** for measured and adjusted observations. The bound here falls below 0.679. Its sharpness is open.

For the [LESSER question](../../../tc-overnight/reports/selection.md), the ambiguity survives strict rankings and even a fixed tied block. The completions assume unrestricted residual orientations. Token support, model equations, saved anchors and a particular checkpoint's attainable gradients could restrict them. The [paid contract](../../plans/paid-radius.md) already buys full dots. These results leave [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md)'s individual cutoff savings open. Which additional measured aggregate would exclude the adverse completion?

## Replay

Internal Codex audit with Python 3.11.15 and its standard library. Only saved numerical data were used. Run from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
p="$x/reviews/strict-pair"
r="$x/reviews/tie-geometry"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/span/contrast.py" | cmp - "$x/span/contrast.txt"
python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
