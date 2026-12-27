# An exact shared-factor frontier in unbounded joint rank

Consider the [in-range, product-unbiased ternary model](../../tc-overnight/shared/theory/nuclear-axes.md#model) with a shared quantized weight, unrestricted invertible inner map and free orthogonal axes. The earlier explicit noncommuting budget law required joint image dimension two. Here the number of active planes is arbitrary. The private rotations may mix planes. The lower bound also allows all ambient output dimensions.

**Class.** The products $C_i=AB_i$ both have rank $p\ge1$, each has a single positive singular value $d_i\in(0,1]$ of multiplicity $p$, and their column spaces have a common principal angle $\theta\in[0,\pi/2]$. Equivalently, if $U,V$ are orthonormal bases of the images, $(U^\top V)^\top U^\top V=\cos^2\theta\,I_p$. Such subspaces are called isoclinic. Initially require that **at least one** product has exactly $p$ columns. This includes a pair of equal-width subspace bases in any output dimension. The matrices $A,B_1,B_2$ need no individual rank assumptions beyond those forced by their products.

Let $N_i=p(d_i-d_i^2)$ be the separate loss floors. Define
$$
 \phi=\min(\theta,\pi/2-\theta),\quad
 f(x)=\cos x+\sin x-1\quad(0\le x\le\pi/4),\quad
 \beta=f(\phi).
$$
When $\phi=0$ the individual floors are attained together. Otherwise set
$$
 G(u)= f\big(\phi-f^{-1}(u)\big),\qquad 0\le u\le\beta .
$$
The inverse uses only the increasing branch. For a hard budget $B$ on the second **mean squared loss** take $b=(B-N_2)/d_2$.

* $b<0$ is infeasible.
* $b\ge p\beta$ allows $D_1=N_1$.
* For $0\le b<p\beta$ write $b=j\beta+u$, $0\le u<\beta$. Then the least first loss is
$$
 \boxed{N_1+d_1\big[(p-j-1)\beta+G(u)\big].} \tag{1}
$$

The axes are fixed before sampling the ternary words. If instead the encoder may randomize between two supplied configurations and send a mode bit, conditional product unbiasedness and conditional in-range rounding give the exact expected-budget answer $N_1+d_1(p\beta-b)_+$ for $b\ge0$. Every deterministic interior arc in (1) lies strictly above this line except at the knots.

This extends a suggestion from the [independent stability review](../reviews/stability/supplement.md) for repeated $45^\circ$ planes. The proof below derives all claims directly, including the intermediate deterministic budgets and arbitrary common angle.

## Reading and attaining the formula

The inverse in the formula satisfies
$$
 \cos f^{-1}(u)=\frac{1+u+\sqrt{2-(1+u)^2}}2,\qquad
 \sin f^{-1}(u)=\frac{1+u-\sqrt{2-(1+u)^2}}2 .
$$
A change of orthonormal bases makes the cross Gram $\cos\theta\,I_p$. For $0<\theta<\pi/2$ this gives $p$ mutually orthogonal planes in the joint image, with one unit line of each task per plane. Indeed, subtract the projection of each second vector onto the first space and divide by $\sin\theta$. Private orthogonal rotations independently place one scaled basis vector per coordinate column and fill any remaining columns by zero. This uses the equal singular values. All active lines lie in the image of the shared weight.

In a single plane, consider axes modulo a right angle. Join the two line directions by a shortest arc of length $\phi$. An axis at distance $x$ from the second line class yields normalized excesses $(f(\phi-x), f(x))$ in the first and second tasks. To spend $b=j\beta+u$, take $j$ planes aligned to the first task, one at $x=f^{-1}(u)$ and all remaining planes aligned to the second task. At either extreme use just the endpoint choices. Extend this common basis inside $\operatorname{im}A$ first. Choose columns of the inner map lifting the image basis through the shared weight, then an enlarged kernel basis so both private kernel blocks are in range. The decoded weight is a deterministic rectangular partial identity. Adjacent input rounding realizes these entrywise costs, since each active entry $z$ in $[-1,1]$ contributes $|z|-z^2$ in expected squared loss. This is one construction for both products. The commuting endpoints $\theta=0,\pi/2$ use a shared orthonormal basis directly.

## Why mixing the planes cannot help

It is enough first to treat a second product of width $p$. Work in the coordinates after any proposed common and private rotations. Divide both products by their respective $d_i$. The second product consists of $p$ orthonormal columns $v_i$. The first product is a partial isometry $T$ of rank $p$, with orthogonal image projector $P=TT^\top$. Its width can exceed $p$. For a matrix $W$ let $\|W\|_{1,e}$ denote its entrywise 1-norm. Any integer-valued decoded product of the required mean has second moment at least the sum of the absolute mean entries. Thus for the normalized actual excesses $e_i=(D_i-N_i)/d_i$ we have
$$
 e_2\ge \sum_{i=1}^p h_i,\qquad
 h_i=\|v_i\|_1-1,\qquad e_1\ge\|T\|_{1,e}-p .
$$

### Keep only columns whose costs are informative

Retain the $g$ columns with $h_i<\beta$. If none remain the next lower bound is zero. Each retained column has a unique coordinate with magnitude strictly greater than $1/\sqrt2$, since $\|v_i\|_\infty\|v_i\|_1\ge1$ and $1+\beta\le\sqrt2$. No two columns can use the same dominant coordinate, by the unit bound on every row norm of an orthonormal frame. Sign these coordinate axes to have positive dot with their corresponding columns, put them in the columns of $S$, and denote the matching frame of retained vectors by $R$. Let $\alpha_i$ be the angle between each retained vector and its coordinate axis. Then
$$
 0\le \alpha_i <\phi,\qquad f(\alpha_i)\le h_i .
$$
Indeed the remaining coordinates have Euclidean norm $\sin\alpha_i$, so their 1-norm is at least this large.

### A two-projection estimate

Put $c=\cos\phi$ and $s=\sin\phi>0$. Use $W=P$ if $\theta\le\pi/4$, and $W=I-P$ otherwise. The common angle gives $R^\top W R=c^2I_g$ and $R^\top(I-W)R=s^2I_g$. Define
$$
 X=\|S^\top W\|_*,\qquad Y=\|S^\top(I-W)\|_* .
$$
Here all nuclear norms are unnormalized. Three inequalities suffice.

1. $\|T\|_{1,e}\ge X+Y+p-g$. Split $T$ into the chosen coordinate rows and their complement. Each part's entrywise norm dominates its nuclear norm. On the chosen rows the singular values are the square roots of the $g$ eigenvalues $\lambda_i$ of $S^\top P S$. On the other rows they are $\sqrt{1-\lambda_i}$ together with $p-g$ ones, up to zero padding. To see this choose an orthonormal frame $U$ of the image of $P$ and use $U^\top(I-SS^\top)U=I_p-U^\top SS^\top U$. The sum of the two nuclear norms therefore has the indicated form even if $W=I-P$.
2. $\sum_i\cos\alpha_i\le cX+sY$. The sum is $\operatorname{tr}(S^\top R)$. Insert $W+(I-W)$, use idempotence, and bound each trace by the nuclear norm of the projected coordinate frame times the operator norm of the projected retained frame. The latter norms are $c,s$.
3. $X\le\sum_i\cos(\phi-\alpha_i)$. Bound the nuclear norm by the sum of row lengths. Each retained vector has angle $\phi$ to $\operatorname{im}W$. Its coordinate axis at angle $\alpha_i$ therefore has angle at least $\phi-\alpha_i$ to that space by the spherical triangle inequality. This bounds its projected length.

As $c\ge s$, we get
$$
 \begin{aligned}
 X+Y &\ge \frac{\sum_i\cos\alpha_i-(c-s)X}{s}\\
 &\ge\sum_i\big(\cos(\phi-\alpha_i)+\sin(\phi-\alpha_i)\big).
 \end{aligned}
$$
All sums in these inequalities run over the retained columns. Subtracting $g$ yields the decisive scalar bound
$$
 e_1\ge \sum_{i=1}^p G\big(\min(h_i,\beta)\big), \tag{2}
$$
since $G$ is decreasing and $G(\beta)=0$. This proof needs neither a common block division of the proposed axes nor a constraint on how a private rotation mixes columns.

### Concentrating the budget

The function $f$ is strictly increasing and strictly concave on $[0,\pi/4]$. Its inverse is strictly convex. Consequently $G$ is strictly concave and decreasing on $[0,\beta]$, with values $\beta,0$ at its endpoints. To minimize the right side of (2) over the box with total cost at most $b<p\beta$, use the full budget. If two coordinates are interior, moving along their fixed-sum segment to one endpoint cannot increase the objective. Repeat to leave at most one interior coordinate. This proves the lower bound in (1). The arc function is an involution, and the frontier is strictly decreasing between its two extremes. Reflecting the result in the two normalized coordinates therefore proves exactly the same formula when only the first product has width $p$. The chord inequality $G(u)\ge\beta-u$ proves the conditional mixture bound. Mixing the two common endpoint configurations attains it for every feasible expected budget.

## Example, test and scope

For $p=2$, orthogonal planes each containing a pair of unit lines at $\pi/4$, put $d_1=d_2=1$. With $b=\beta$ the two tasks each pay $\sqrt2-1$. With $b=\beta/2$ the first pays $\beta+G(\beta/2)$, strictly above the mixed value $3\beta/2$. Arbitrarily rotating all four output coordinates or rotating either private basis cannot beat this. With principal angles $0$ and $\pi/2$ instead, the same individual singular lists allow cost zero in both tasks. The isoclinic hypothesis cannot be inferred from those lists.

To recognize the class, compute the two output Grams, their ranks, positive eigenvalues and projectors. Test equality of the ranks, the prescribed positive spectra and the scalar compression $P_2P_1P_2=\cos^2\theta\,P_2$. This is an exact equality condition. Nearby spectra and angles need separate bounds. Once the data pass, evaluating one normalized budget uses a quotient, a remainder and square roots, followed by basis construction for a witness. Account for the initial products, spectral decompositions, lift and transformations. The fixed scalar format still uses $2[mk+k(n_1+n_2)]$ bits for $A$ of shape $m\times k$. These real axes remain free side information. There is no claim of a faster implementation or a total-bit solution to [Sao et al. Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).
