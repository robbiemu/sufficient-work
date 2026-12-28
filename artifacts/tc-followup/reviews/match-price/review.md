# Audit of the two opposite amplitude groups

**Supported.** This internal Codex AI review covers [the matching proof](../dual-price/matching.md) at SHA-256 e4603c896d736acf4d637834695f90fb9b07a34b4aa17a5d5fdaa79480fa564b, with manifest 29f7818a00d72a418414b8d086524575d7c1531db0b1406b99e3ae43bc2a29c9. The [inputs](inputs.sha256) pin the comparisons. The result establishes [support (P)](../../plans/weighted-planes.md) under (4), the conditional polygon under (1), and all deterministic contacts on its declining part.

## Clipping and equality

The split dual has squared operator norm at most two by orthogonality of the outputs. Both row and column squared lengths obey this cap. Keeping **strict** overshoots is essential. For $P$ onto $e_1$ and a single column $(3,4)^\top/5$, the dual $(1,1)^\top$ ties twice in one column. Neither entry contributes a clipping penalty. With strict overshoots the signed mask is a coordinate isometry on its active columns. Compressing $P$ there gives paired singular values $\sqrt x,\sqrt{1-x}$ for the two blocks. Interchanging the two projections preserves the nonzero compression spectrum, and the net endpoint contributions vanish. Bounding each new block by its sum of row lengths gives (2), including an empty mask.

Take priced scales with $m=\max a_i\le\min b_i$ and $P=VV^\top$. The projected columns of $U$ stay orthogonal within each block, so the two nuclear norms sum to $\sum_i a_i(c_i+s_i)$. At equality in (5) we get
$$
 e(N)=\sum_i a_i w_i-e(M)
 \le \|M\|_{\max}\sum_{|G_{jk}|>1}(|G_{jk}|-1)
 \le m F(P,P_J)\le mD(P)\le e(N).
$$
Here the final inequality uses the weighted arithmetic mean below the row root mean square, then lowers the scales only on nonnegative terms $V_{ji}^2(1/\sqrt{p_j}-1)$ for $p_j>0$. If $D=0$ the second cost vanishes. Otherwise the row equalities give disjoint normalized nonzero columns of $N$. Splitting on $J$ keeps them orthogonal within each block. Nuclear equality with the sum of row lengths then permits at most one entry of each column on each side. Every two-entry column has scale $m$.

Every overshoot requires $|M_{jk}|=m$, so $e_j$ lies in the top left singular space and $R^\top e_k=\pm d$ with $d=U^\top e_j$. Interior angles give $0<p_j=\sum_i d_i^2 c_i^2<1$. The exceptional rows therefore pick precisely one end of every two-entry column. For the stated polar dual, the overshoot plus one is $\sum_i d_i^2(c_i+s_i)$. Its Jensen bounds $\sqrt{p_j}+\sqrt{1-p_j}$ must all be tight since their excesses sum to $D(P)$. Thus $c_i$ is constant on each support and $Vd=Pe_j/\sqrt{p_j}$ equals the selected normalized column up to sign. Each $d$ uses only indices with $a_i=b_i=m$ at that same ordinary angle. Orthogonality limits their number to the group multiplicity. This proves the claimed subset costs, with the reverse order obtained by exchange.

For example, rotate two tied unit planes together by cosine $3/5$ in the aligned axes and in their perpendicular partners, compensating on the private columns. With both ordinary cosines $3/5$ equality persists. Changing one cosine to $4/5$ leaves both overshoots at $2/5$ but raises $D$ to $2(\sqrt{337}+\sqrt{288})/25-2>4/5$. Equal folds alone cannot justify the Jensen step.

## Prices and losses

At $a_L/b_H$ the entire priced second list lies below or at the first, with the reverse at $a_H/b_L$. Affinity between breaks and monotonicity beyond the last give all prices, including coincident breaks and absent groups. Integer outputs and conditional product means preserve these inequalities. At positive price $\lambda$ a limiting contact forces the budget slack and both gaps between actual and entrywise excesses to vanish, since their positively weighted sum tends to zero. Compactness is needed only for the outer rotations. The [partial identity lift](../../../tc-overnight/shared/theory/nuclear-axes.md) realizes the assignments because the whole joint span lies in the weight image. The two input blocks share one finite kernel rescaling. The free transforms, unit operator norm bounds before pricing and conditional in-range ternary assumptions justify the scalar charge and one extra mode bit.

The [exact checks](check.py) integrate one common uniform draw for both inputs in all 16 assignments of the example and three variants with one or both lists constant. The first face spends $0,80,104,184$ in units of $1/325$. Its midpoint spends $92/325$ and has first excess $15913/18850$, strictly below the deterministic infimum there. The [replay](check.txt) also checks (2) on all 15,625 three-by-two integer matrices with entries in $[-2,2]$ for projection onto $(3,4,12)/13$, where $C=4/13<D=6/13$, and reproduces the sharp factor example.

The four distinct folds and repeated top amplitudes go beyond the [equal-fold](../../../tc-overnight/shared/theory/weighted-planes.md), [two-plane](../../axes/superlevels/README.md) and [leading-line](../../axes/polar-support/README.md) hypotheses. The switch ratio $5/3$ misses the [price separation](../../axes/ratio-support/README.md), and within a tie equal amplitudes at distinct angles preclude [magnitude separation](../../axes/polar-support/separated-planes/README.md). The stronger [flat deterministic formula](../../../tc-overnight/shared/theory/deterministic-planes.md) already covers two constant lists. Interior deterministic values, general (P) and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. Can the charge be restricted to selected singular directions? For $a=(1,1/2,1/4)$ and $b=(1,1,1)$ neither order in (4) works at price $1/2$.

## Replay

Python 3.11.15 with the standard library reproduced the supplied transcript exactly. From the repository root both comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/reviews/dual-price artifacts/tc-followup/reviews/match-price
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | diff -u check.txt -)
done
~~~
