# Sharp budgets for repeated pairs of lines

These deductions arose during the [independent review](review.md). They extend the evidence revision and can be checked separately before use as manuscript claims.

## An exactly attainable mixed budget curve in every even dimension

Let \(k\ge1,\ 0<d_1,d_2\le1\), set \(A=I_{2k}\) and give each product exactly \(k\) columns. In each of \(k\) disjoint coordinate planes, task 1 has one column \(d_1(1,1)^\top/\sqrt2\) and task 2 has one column \(d_2e_1\). Write \(\beta=\sqrt2-1\) and \(E_i=D_i-k(d_i-d_i^2)\). The least first excess with a second excess budget \(b\ge0\), allowing supplied axes and a mode bit, is
\[
 E_{1,\min}(b)=d_1(k\beta-b/d_2)_+.
\]
The deterministic policies attain exactly \(k+1\) points of the sloping segment, namely \(((k-j)d_1\beta,jd_2\beta)\) for \(j=0,\ldots,k\).

Each block of the Gram commutator has two singular values \(d_1^2d_2^2/2\). The operator norms are \(d_i\) and the spectral widths are \(d_i^2\). The reviewed lower certificate therefore reduces to \(E_1/d_1+E_2/d_2\ge k\beta\) for every common axis choice, including ones mixing the blocks. Align task 2 in every block. The partial identity reaches \((kd_1\beta,0)\). Exchanging the aligned task reaches \((0,kd_2\beta)\). Mixing the two policies attains their segment. Choosing which blocks align task 1 attains the \(k+1\) asserted deterministic pairs.

To see these exhaust deterministic equality, first inspect equality in the column estimate. For a unit column with \(1<l=\|x\|_1<\sqrt2\), the entrywise estimate \(l^2-1\) is strictly smaller than \((1+\sqrt2)(l-1)\). For \(\sqrt2<l\le2\), \(l^2/[2(l-1)]<1+\sqrt2\). For \(l\ge2\) the bound \(2\) is strictly smaller as well. At \(l=\sqrt2\), equality requires the off-diagonal outer product to have equal nuclear and entrywise norms. Its nonzeros must form a partial matching. Three or more nonzero coordinates in \(x\) give two entries in a single off-diagonal row, so precisely two coordinates occur, of equal magnitude. The other equality possibility is an axis, \(l=1\).

Every oriented column of task \(i\) has length \(d_i\) because \(C_i^\top C_i=d_i^2 I_k\). The two spectral-width multipliers are positive. Equality of the final certificate forces equality in each nonnegative column deficit and in the entrywise integer bound for each task. Each column thus contributes either \(0\) or \(d_i\beta\) to its excess. The line equation forces the two counts to sum to \(k\). For this choice \(A=I\), every fixed set of axes attains its entrywise cost by setting \(G=L^\top\). The resulting continuous entrywise costs on compact orthogonal groups also show that the deterministic minimum is strictly above the segment at budgets between consecutive grid points.

## Rates and their dimension dependence

In this family \(\epsilon=\|[H_1,H_2]\|_F=\sqrt{k/2}\,d_1^2d_2^2\). Three consequences follow.

- At \(k=1,d_2=1,b=0\), the exact first excess is \(\beta d_1=2^{1/4}\beta\sqrt\epsilon\). Aligning a fixed-gap second task with no uniform positive singular floor on its partner has sharp power \(1/2\). More generally, with \(d_2=\sqrt g\) the corresponding expression is \(2^{1/4}\beta\sqrt{\epsilon/g}\).
- At \(k=1,d_1=a,d_2=\sqrt g,b=0\), the same excess equals \((2-\sqrt2)\epsilon/(ag)\). This exhibits the joint \(a,g\) dependence in the bound for an exactly aligned second task.
- At \(d_1=d_2=d\), the best possible maximum excess with conditional mixing is \(k\beta d/2\). Therefore any matching uniform bound \(C_{2k}\epsilon^{1/4}\) on both excesses requires \(C_{2k}\ge2^{-7/8}\beta k^{7/8}\). This rules out a dimension-independent constant for these unnormalized norms. Taking \(d\downarrow0\) is permitted for every \(k\).

The dependence on the positive singular floor in the square-root rate also has a witness. In a two-dimensional full output take \(H_i=a^2 I_2+\delta P_i\) for the same unit projectors at \(45^\circ\), with \(0<\delta\le a^2\le1/2\). The spectral widths are \(\delta\), the common operator norm \(s\) of the products is at most \(\sqrt2\,a\), and \(\epsilon=\delta^2/\sqrt2\). The certificate forces \(E_1+E_2\ge\beta\delta/s\ge 2^{-1/4}\beta\sqrt\epsilon/a\). This permits \(a\) to vary with the instance.

Direct sums also quantify dimension dependence for the remaining rates. With \(k\) copies of these shifted Grams, the nuclear commutator grows by \(k\) and its Frobenius norm by \(\sqrt{k}\). Thus the constant multiplying \(\sqrt\epsilon/a\) for both excesses grows at least as \(k^{3/4}\). For \(k\) copies of the two lines at a common angle \(0<\theta\le\pi/4\), set \(d_1=a,\ d_2=\sqrt g\). At \(E_2=0\), the certificate gives \(E_1\ge2k\beta a\sin\theta\cos\theta=\sqrt{2k}\beta\,\epsilon/(ag)\). Both conclusions hold along sequences approaching commutation with the dimension fixed before taking that limit.

## A sharper constant for diagonal truncation

Let \(P\succeq0\) have rank \(q>0\), with sorted eigenvalues \(\lambda_j\) and sorted diagonal entries \(d_j\). Orthogonal invariance and the trace rearrangement inequality give
\[
 \|\mathcal O(P)\|_F^2
   =\|P-\operatorname{diag}P\|_F^2
   \ \ge\ \sum_j(\lambda_j-d_j)^2.
\]
Indeed the cross trace is a sum of \(\lambda_i d_j\) against squared orthogonal overlaps and is at most the sum of the pairwise sorted products. By equality of traces, \(\sum_{j\le q}(\lambda_j-d_j)=\sum_{j>q}d_j\). Cauchy–Schwarz on those \(q\) terms gives
\[
 \|\mathcal O(P)\|_F^2\ \ge\ \sum_{j>q}d_j^2+
 \frac{(\sum_{j>q}d_j)^2}{q}\ \ge\
 (1+1/q)\sum_{j>q}d_j^2 .
\]
The tail ratio \(q/(q+1)\) is attained by \(P=I_{q+1}-\mathbf1\mathbf1^\top/(q+1)\), whose discarded entry is \(q/(q+1)\). Consequently (3) can use the coefficient \(\sqrt{(r-1)q(2q+1)/(q+1)}\). When \(q=r\) the tail is empty and \(\sqrt{(r-1)q}\) suffices. The sharpness demonstrated here concerns the discarded-diagonal estimate. Determining the best distortion coefficient in (3) is a separate problem. [Exact checks](check.py) · [Output](check.txt)
