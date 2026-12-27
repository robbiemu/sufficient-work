# A frame bound removes both private width restrictions

This is a new mathematical result proposed for independent review. It concerns the fixed, in-range, product-unbiased ternary model with free real axes, as specified in the [shared-factor model](../../../tc-overnight/shared/theory/nuclear-axes.md#model). The linear algebra lemma itself uses no quantization assumptions.

## An orthonormal frame for an arbitrary partial isometry

Let \(T\in\mathbb R^{m\times n}\) be a rank-\(p\) partial isometry, so its nonzero singular values are all one. Write \(\|T\|_{1,e}=\sum_{ij}|T_{ij}|\). Define

\[
f(x)=\cos x+\sin x-1\quad(0\le x\le\pi/4).
\]

**Lemma.** There is an orthonormal basis \(v_1,\ldots,v_p\) of \(\operatorname{im}T\) such that, with \(\alpha_i=\arccos\|v_i\|_\infty\),

\[
\sum_{i=1}^p f(\min\{\phi,\alpha_i\})\le\|T\|_{1,e}-p
\qquad(0\le\phi\le\pi/4).
\tag{1}
\]

The same basis works for all \(\phi\). It suffices to prove (1) for \(\phi=\pi/4\) by monotonicity of \(f\). For each column \(a_j\) of \(T\), put \(r_j=\|a_j\|_2\), \(l_j=\|a_j\|_1\). We have \(r_j\le1\), every row has Euclidean norm at most one, and \(\sum_jr_j^2=p\).

Select the columns \(J=\{j:l_j<\sqrt2\,r_j^2\}\). For each selected column its largest magnitude \(d_j\) exceeds \(1/\sqrt2\), since \(r_j^2\le d_j l_j\). The maximizing coordinates are unique and distinct, by the unit bounds on column and row norms. Change the selected column signs and order the output coordinates so the matched coordinates come first, with positive diagonal. With \(k=|J|\) the selected matrix then has the form

\[
A=\begin{pmatrix}D+E\\B\end{pmatrix},\qquad D=\operatorname{diag}(d_1,\ldots,d_k),\quad E_{jj}=0.
\]

Write \(L_j=l_j-d_j=\|E_{:j}\|_1+\|B_{:j}\|_1\). Since \(l_j<\sqrt2\,r_j^2\le\sqrt2<2d_j\), we have \(L_j<d_j\). The strictly column diagonally dominant matrix \(D+E\) is invertible, as \(\|ED^{-1}\|_{1\to1}<1\). Consequently \(k\le p\) and the column space of \(A\) is the graph of \(Z=B(D+E)^{-1}\). If \(J\) is empty, skip the graph step.

For \(z_j=\|Z_{:j}\|_2\), the identity \(Z(D+E)=B\) gives

\[
d_j z_j\le \|B_{:j}\|_2+\sum_i |E_{ij}|z_i.
\]

At a maximizing \(j\), this implies \(z_j\le \|B_{:j}\|_2/(d_j-\|E_{:j}\|_1)<1\). Substituting the common bound \(z_i\le1\) back into each column's inequality gives \(z_j\le L_j/d_j\) for every \(j\).

Use the orthonormal graph frame

\[
V=\begin{pmatrix}I_k\\Z\end{pmatrix}(I_k+Z^\top Z)^{-1/2}.
\]

Its matched entry in column \(j\) is at least \((1+z_j^2)^{-1/2}\). Indeed, diagonalizing \(Z^\top Z\) makes this entry a convex combination of \((1+\lambda)^{-1/2}\) with the same weights that average \(\lambda\) to \(z_j^2\). The scalar function is convex. Thus the angle \(\alpha_j\) to the nearest signed coordinate is at most \(\arctan z_j\le \arctan(L_j/d_j)<\pi/4\). It follows that

\[
1+f(\alpha_j)
\le \frac{d_j+L_j}{\sqrt{d_j^2+L_j^2}}
\le \frac{l_j}{r_j}
\le l_j+\sqrt2(1-r_j^2).
\tag{2}
\]

The middle inequality uses \(L_j\) at least the Euclidean length of the tail. For the last one, \((1/r_j-1)l_j\le\sqrt2\,r_j(1-r_j)\le\sqrt2(1-r_j^2)\). This includes \(r_j=1\).

Extend the \(k\) columns to an orthonormal basis of \(\operatorname{im}T\). Each additional column costs at most \(\sqrt2\) when its cost is written as \(1+f(\min\{\pi/4,\alpha_i\})\). Summing (2) and adding these \(p-k\) costs bounds the total by

\[
\sum_{j\in J}l_j+\sqrt2\left(p-\sum_{j\in J}r_j^2\right)
=\sum_{j\in J}l_j+\sqrt2\sum_{j\notin J}r_j^2
\le\sum_j l_j.
\]

The last inequality is the definition of the discarded set, including ties and zero columns. Subtracting \(p\) proves (1).

## Consequences for deterministic and conditional budgets

Suppose both products have rank \(p\ge1\), with singular amplitudes \(d_i\in(0,1]\) each repeated \(p\) times, and their image spaces have common principal angle \(\theta\in[0,\pi/2]\). Both private widths can now be arbitrary. Put \(\phi=\min(\theta,\pi/2-\theta)\), \(\beta=f(\phi)\), \(N_i=p(d_i-d_i^2)\), and normalize actual squared losses by \(e_i=(D_i-N_i)/d_i\).

Fix any proposed common and private axes. Integer product decoding and unbiased product means imply \(e_2\ge\|T\|_{1,e}-p\), with \(T\) the oriented second product divided by \(d_2\). Choose the basis of (1) in that image, even if the actual second product has many more columns. Set \(u_i=f(\min\{\phi,\alpha_i\})\). Then \(\sum_i u_i\le e_2\). For \(\phi>0\), retain the basis columns with \(\alpha_i<\phi\). Their nearest signed coordinate axes are distinct, since each matched magnitude exceeds \(1/\sqrt2\). The [two-projection estimate](../../axes/isoclinic.md#why-mixing-the-planes-cannot-help) only requires the retained vectors to be orthonormal in the second image and to have these matched angles. In particular, their individual entrywise costs play no role in that estimate. It gives

\[
e_1\ge \sum_{\alpha_i<\phi} f(\phi-\alpha_i)=\sum_i G(u_i),\qquad G(u)= f\bigl(\phi-f^{-1}(u)\bigr).
\]

For a second normalized budget \(b=(B-N_2)/d_2\), strict concavity and monotonic decrease of \(G\) give the same minimum as in the thin case. For \(0\le b<p\beta\) write \(b=j\beta+u\), \(0\le u<\beta\). The least first loss is

\[
N_1+d_1\big[(p-j-1)\beta+G(u)\big].
\]

The lower bound is attained by the existing plane construction, which puts extra private coordinates at zero. A budget below zero in normalized units is infeasible, and \(b\ge p\beta\) allows the first floor. At \(\phi=0\) both floors are simultaneously attainable. For the conditional two-mode model the chord gives the exact first loss \(N_1+d_1(p\beta-b)_+\) for \(b\ge0\). The endpoint mixture realizes it.

For an unequal-rank pair let the second product be flat of rank \(p\), while the first has rank \(q\ge p\), least positive singular value \(d_1\), output Gram \(H_1\), and image projector \(P\). Require all singular values at most one and the scalar compression \(V_2^\top P V_2=\cos^2\theta\,I_p\) for an orthonormal second image frame \(V_2\). Use \(N_1=\|C_1\|_*-\|C_1\|_F^2\). Applying (1) to the flat second product supplies the same retained orthonormal frame. The [unequal-rank trace estimate](../../axes/unequal.md#proof) gives the same deterministic and conditional expressions as lower bounds. The plane constructions attain them throughout when \(\operatorname{im}(PV_2)\) lies in the left singular subspace at \(d_1\). Both private widths are arbitrary. For \(0<\theta<\pi/2\) the necessity of that condition for exactness at every budget follows from the [second-floor argument](../rank-three/review.md#unequal-ranks-and-the-eigenspace-at-the-second-floor), which uses only the coordinate second image forced at its floor. At \(\theta=0\) the endpoint condition is invariance of that image under \(H_1\); at \(\theta=\pi/2\) the two images are orthogonal.

## A small example and a boundary

Take the hyperplane in \(\mathbb R^3\) with normal \((3,4,12)/13\). Its orthonormal graph frame over the first two coordinates has columns \(v_1=(316,-12,-75)/325\) and \(v_2=(-12,309,-100)/325\). Give the partial isometry three columns \((399v_1/401,\,v_2,\,40v_1/401)\). Its first two columns pass the strict test. The two matched rows have nonzero off-diagonal entries, and the graph slopes have lengths \(1/4\) and \(1/3\). The total entrywise excess is \((439/401)(403/325)+421/325-2<2(\sqrt2-1)\), so charging both basis vectors the cap would fail here. Their graph angles give (1). For the single unit column \((1,1)^\top/\sqrt2\) the strict test selects no column, and the cap is attained exactly. Ties can therefore be discarded.

The lemma controls capped angular costs in fixed output coordinates. A requirement to decrease every row's entrywise sum under one private compression is stronger and has a [dimension-four obstruction](../../axes/compression.md#a-four-dimensional-obstruction). Paid real axes, clipping, biased products and general codebooks lie outside the quantization model used in the budget application. [Full settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
