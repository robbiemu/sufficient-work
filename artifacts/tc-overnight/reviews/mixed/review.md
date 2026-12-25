# Independent review of the joint cutoff and the register split

**Supports** lines 64–81 and 255–311 of [the fixed-point argument](../../shared/theory/positive-fixed.md) at the revision in [inputs.sha256](inputs.sha256). I found no material objection. The split comparison takes the stated costs at the proposed split as inputs. I did not independently redo the earlier integer case analysis for those costs.

The [four-draw contract](../../shared/theory/positive-vectors.md#contract) matters. The sixteen registers share a split and stay fixed. The three received indices determine the products exactly. The coin cap counts a worst-case number of independent fair bits on each draw, with no other randomness. Let $K=2^{b-1}$, $R=2^d$, $T=R^2$ and $C=1565/7252$.

## Assignment and split checks

[Exact enumeration](check.py) gives 16 mixed first tables and 16 second choices per table, allowing an unused word. Eight relabelings attain $C$. The next cost exceeds it by $15/1813$. In the other eight first tables the low outputs are collinear. When the first targets are exact, the common first book is invertible by the high block, so the low matrix has identical rows. Each low second target then costs at least 2, giving mean at least 1. This bound is attained by the local words in the note. Locality forces both low draws into one row for exact first output since they have the same matrix input.

For $D_1$ small, each of the four labels has a cell within $\eta=2\sqrt{D_1}$. Their minimum separation is $\sqrt2$, so the cells are distinct and every wrong cell costs more than 1 for small $\eta$. Each conditional mistake probability is at most $4D_1$. Write $S$ for the mean second loss with nearest words on the four designated rows. Then $B\ge(1-4D_1)S$.

For $B\le C-\delta$ with fixed $\delta>0$, mixed tables are excluded as $D_1\to0$. Their finitely many normalized least-squares costs vary continuously at the targets since both blocks are invertible. For pure tables the following gives a direct check of the [real cap comparison](../../shared/theory/positive-uniform.md#statement).

Use real matrices $M,H$ for the low and high words and $V$ for the first book. In low slot order set $a=(1,1)MV/2$, $y=(-1,1)MV$, $x=(0,1)HV$. Then $a\to(1,2)$, $y\to0$ and $x$ tends to $(7,20)$ or its reversal. Thus $y=\lambda a+\beta x$ with both coefficients vanishing, and
$$
D_1\ge\|y\|^2/8\ge (36/5-o(1))\beta^2/8
$$
by projection off $a$. Cancel $V$ and apply the identity to a common nearest low second word. Its low prediction stays bounded and its transverse difference is at least $2(1-\sqrt B)-o(1)$ by the two low costs in $S$. The unused high coordinate has magnitude at most $2A^2$ for $A=K/R$. Hence $A^2|\beta|\ge 1-\sqrt B-o(1)$.

With $\alpha=K/T$, the resulting lower bound on $4K^2D_1$ has leading term $18(1-\sqrt B)^2/(5\alpha^2)$. Since $\sqrt C<7/15$, for smaller splits it exceeds $2048/125$ at odd width or $512/125$ at even width, with strict slack. The even bound exceeds 8 when $B\to0$. For larger splits a nonzero integer first residual costs at least $\alpha^2$ on this scale, at least 16 or 64 respectively. All-zero residuals would give $S\ge C$. These comparisons cover the proposed tables away from the cutoff.

## A uniform integer test at the cutoff

Suppose $\eta<1/(12000K)$. Here $U,V$ denote integer books. For any invertible target block with physical rows $x,y$ and any target row $r$, form the integer row
$$
N=\det(x,y)U_r-\det(r,y)U_x-\det(x,r)U_y.
$$
The subscripts identify corresponding rows of the integer stack. The absolute coefficient sum is at most 231 over all 24 tables, so every entry of $NV/T$ is at most $231\eta$ in magnitude. The target block determinant has magnitude at least 3. Stack $U_x,U_y$ as $U_0$. The realized block $P=U_0V/T$ has determinant magnitude greater than 2 since the change is at most $80\eta+2\eta^2$. Every inverse entry is below 11 in magnitude. Recovering $N=(NV/T)P^{-1}U_0$ bounds each entry by $4\cdot231\cdot11\eta K<1$. Thus $N=0$, uniformly in the split.

Consequently the designated second predictions factor through the target blocks. A pure table would force $S\ge1$. For a mixed table $S\ge C$ and $4T^2S$ is integral. Since $T$ is a power of two, $S\ge C+1/(7252T^2)$. Deterministic joint decisions are impossible in this small-error regime for $B\le C$. With coins,
$$
D_1\ge C-B+1/(7252T^2)
$$
follows from $B\ge(1-4D_1)S$ and $4(C+1/7252)<1$. Also some draw must take a wrong cell, costing at least $2^{-s_b}/4$ in the mean with a fair-bit cap. Since $T\le K^2$, combining these inequalities with the complementary regime $\eta\ge1/(12000K)$ yields the claimed lower orders.

## Switch, boundary and exact first output

For the proposed switch write $t=1-(R\bmod5439)^2/T$. Before switching, the losses are $149(1-t)^2$ and $C+(234125/7252)(1-t)^2$. The conditional second saving and extra first loss on $L_1$ are respectively
$$
g(t)=t(472000t-362600)/3286969,\qquad 2t(3t-2).
$$
For $d\ge16$, $t>99/100$, $g(t)>1/32$, and even at $C-B=K^{-2}$ the required probability $4(D_2-B)/g(t)$ is below 1. Rounding upward costs at most $2^{-s_b}/2$ in mean first loss. The strict-cap pure construction with numerator 10 works at $K=T$ and $K=2T$ for the coarser $O(K^{-2})$ bound. Together these attain the stated orders. At $d=13$ the mixed registers fit but the required probability at $C$ exceeds 108. This example shows why the eventual qualification matters. The [replay](check.txt) checks 696 rounded cases, including the preceding infeasible grid point for the same switch.

With exact first output the normalized second words are $V^{-1}w_j$. Every minimizing real assignment uses two words with denominators dividing 5439. Some $w_j-Vu_j^*$ is nonzero by the same dyadic obstruction. Thus a normalized error has norm at least $1/(2K\cdot5439)$. Each optimal Gram matrix has determinant 32634 and trace 596, so its least eigenvalue is at least $32634/596$. Dividing the quadratic excess by four gives the required positive multiple of $K^{-2}$. Nearest choices suffice with coins. Rounding at $K=32R$ adds at most $149/R^2$ by the same trace bound.

These checks address the four-draw vector example. The leading stochastic constant, unequal register allocations and the [full GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open.

## Reproduction

Both output comparisons passed with Python 3.11.15. Run from the project root.

    set -o pipefail
    dir=artifacts/tc-overnight/reviews/mixed
    theory=artifacts/tc-overnight/shared/theory
    shasum -a 256 -c "$dir/inputs.sha256"
    (cd "$dir" && shasum -a 256 -c SHA256SUMS)
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$theory/check_positive_fixed.py" | cmp - "$theory/check_positive_fixed.txt"
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$dir/check.py" | cmp - "$dir/check.txt"
