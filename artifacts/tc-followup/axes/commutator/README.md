# When does the commutator give the exact price?

Consider two noncommuting output Grams in the [in-range ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model). A sharp universal inequality need not be sharp for the particular pair. The following test decides whether the [trace-norm certificate](../stability.md#a-sharp-cost-certificate) is attained **anywhere**. It also lists the deterministic prices at contact and distinguishes them from the prices attainable with a supplied mode bit. It uses just the two output Grams. [Plan](../../plans/commutator.md)

## Test

The products $C_i=AB_i$ have $m$ output rows and $n_i$ private columns at inner width $k$. Let $H_i=C_iC_i^\top$, $s_i=\|C_i\|_{\rm op}\le1$, $l_i=\lambda_{\min}(H_i)$ on the **full** output space, $\Delta_i=s_i^2-l_i$, and $K=[H_1,H_2]\ne0$. Write
$$
          E_i=D_i-(\|C_i\|_*-\|C_i\|_F^2),\qquad
          \beta=\sqrt2-1,\qquad p=\tfrac12\operatorname{rank}K.
$$
Losses are expected squared Frobenius errors. The same rounded weight is used twice. Common left and private right orthogonal axes and a common invertible inner gauge are fixed before rounding. Every center is in range. Round each field adjacently and without bias on $\{-1,0,1\}$, allowing arbitrary dependence with both product means correct. A supplied mixture must meet these conditions given each mode. Charge $2k(m+n_1+n_2)$ bits for the fields plus one bit for two modes, with real transforms free.

**Theorem.** There is contact with
$$
                  s_1\Delta_2 E_1+s_2\Delta_1 E_2
                      \ \ge\ \beta\|K\|_*                          \tag{1}
$$
if and only if both tests pass.

1. At least one $l_i$ is zero.
2. Every nonzero singular value of $K$ equals $\Delta_1\Delta_2/2$.

For deterministic axes the possible contacts in first, second order are precisely
$$
                  (j s_1\beta,(p-j)s_2\beta),\qquad j=0,\ldots,p,
                                                                    \tag{2}
$$
where $l_1>0$ forces $j=0$ and $l_2>0$ forces $j=p$. The same list describes all limiting contacts. With conditional mixtures the contact set is the convex hull of that list.

In particular, when **both** least eigenvalues vanish and test 2 passes, the exact first excess at any second excess ceiling $b\ge0$ with the mode bit is
$$
                         s_1(p\beta-b/s_2)_+ .                      \tag{3}
$$
Below zero the request is infeasible. Rule (2) and compactness give a strict deterministic gap between successive knots of (3). When just $l_1=0$, the only contact is at the second floor and fixes the optimal first excess there to $p s_1\beta$. Interchanging tasks gives the other case. For a commutative pair both floors hold simultaneously, and a zero multiplier in (1) could give other trivial equalities. The noncommutation assumption keeps the test meaningful.

## Necessity

Work in any fixed outer axes and let $M_i$ be the oriented products with Grams $G_i$. Write $O_i$ for the off-diagonal part of $G_i$ and $J_i$ for its diagonal part. The [proof of (1)](../stability.md#a-sharp-cost-certificate) uses
$$
 \|[G_1,G_2]\|_*\le
 \|[O_1,G_2]\|_*+\|[J_1,O_2]\|_*
 \le \Delta_2\|O_1\|_*+\Delta_1\|O_2\|_* ,
$$
and, writing $z$ for the columns of $M_i$,
$$
 \beta\|O_i\|_*
 \le \sum_z \|z\|_2(\|z\|_1-\|z\|_2)
 \le s_i\sum_z(\|z\|_1-\|z\|_2)
 \le s_i(\|M_i\|_{1,e}-\|M_i\|_*)\le s_i E_i.                      \tag{4}
$$
Everything must be tight since both widths and scales are positive.

First, equality of $\sum_z\|z\|_2$ and $\|M_i\|_*$ forces the nonzero columns to be orthogonal. Indeed the corresponding columns of a dual maximizing contraction must be exactly the normalized columns $z/\|z\|_2$. Two unit columns of a contraction are orthogonal by testing their sum and difference.

Second, each nonzero column is on a coordinate axis or has **exactly two equal nonzero magnitudes**. Here is the equality step of the [column estimate](../../reviews/stability/supplement.md#an-exactly-attainable-mixed-budget-curve-in-every-even-dimension). For a unit column with $L=\|z\|_1$, the bounds on the off-diagonal nuclear norm are $L^2-1$, $L^2/2$ and $2$. Their minimum is strictly below $(1+\sqrt2)(L-1)$ except at $L=1,\sqrt2$. At $\sqrt2$ the entrywise and nuclear norms of the off-diagonal part coincide. Its nonzeros must form a partial matching by the dual contraction condition. The support of $z$ has at most two members and both magnitudes must be $1/\sqrt2$.

Every two-entry column has full length $s_i$ by the second inequality in (4). Within this task two such pairs cannot share just one coordinate by orthogonality. They cannot share both either, since orthogonality and equal lengths would cancel their off-diagonal parts exactly, making the first inequality in (4) strict. No axial column meets a pair. Thus each nondiagonal block is a rank-one projector onto a diagonal line of a coordinate plane, times $s_i^2$. Each such pair contributes $s_i\beta$ to the excess and forces $l_i=0$.

Finally, $[J_1,O_2]$ has disjoint skew blocks. On each pair of task two its nuclear norm contribution equals the absolute difference of the two corresponding diagonal entries of $G_1$ times that pair's contribution to $\|O_2\|_*$. Equality requires a difference of $\Delta_1$ on **each** pair. Those coordinate vectors are therefore extreme eigenvectors of $G_1$, since they attain the extreme Rayleigh quotients. Apply the same argument after reversing the order in the commutator expansion. Every pair of task one likewise sees the two extreme eigenvalues of $G_2$ on its two coordinates. Thus the tasks' tilted pairs are disjoint from one another. On each of them the commutator has both singular values $\Delta_1\Delta_2/2$. It is zero elsewhere. Since it is nonzero at least one pair occurs. This proves both tests and (2) as necessary conditions.

For converging contact costs pass to a subsequence of the outer orthogonal maps. At a limiting equality the continuous entrywise lower bounds in (4) must already be tight, so the same classification applies. Compactness of the inner gauges is unnecessary. For a conditional mixture each component on the line has to be tight almost surely. Approaching the line in mean likewise puts limiting costs in the convex hull, by compactness of the image of the outer axes under the entrywise lower bounds and compactness of its convex hull.

## Sufficiency

Center and normalize $H_1,H_2$ to symmetric contractions $P,Q$ by sending their spectral intervals to $[-1,1]$. Then $K=(\Delta_1\Delta_2/4)[P,Q]$. On the invariant range $S=\operatorname{im}K$ test 2 says $\|[P,Q]z\|=2\|z\|$ for every $z$ there, because $K$ is skew symmetric. The triangle inequality forces
$$
 PQz=-QPz,\qquad
 P^2z=Q^2z=z,\qquad P^2Qz=Qz,\quad Q^2Pz=Pz .
$$
Indeed all four contractive steps preserve length and equality of length under a symmetric contraction forces its square to fix the vector. Now $[P,Q]Pz=-2Qz$ and $[P,Q]Qz=2Pz$, so $P,Q$ each preserve $S$ as well as its orthogonal complement. On the complement they commute.

On $S$, $Q$ exchanges the positive and negative eigenspaces of $P$ isometrically. Take an orthonormal basis of the positive eigenspace and adjoin its images under $Q$. Each resulting pair gives
$$
             P=\begin{pmatrix}1&0\\0&-1\end{pmatrix},
             \qquad Q=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
Thus the two original Grams on each of the $p$ planes have extreme eigenvalues and preferred axes differing by $45$ degrees. This argument makes no assumption about other eigenvalues on the commuting complement.

Align one task in the plane, charging the other task only if that other Gram has least eigenvalue zero. In that case its block is rank one with singular amplitude $s_i$ for the product. It can occupy one private column with two entries of magnitude $s_i/\sqrt2$. The aligned task can put both nonzero singular components, if present, on separate matching axes. Different reducing planes have orthogonal private row spaces within each task, so a single private orthogonal change suffices for each. On the commuting complement align both. Every active output direction belongs to $\operatorname{im}A$, so one can complete the basis through that space. The [partial-identity gauge](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) attains both entrywise bounds by adjacent input rounding. This realizes every listed choice at the original width. Under the permitted mixture one bit chooses two endpoints.

The [Frobenius certificate](../stability.md#a-sharp-cost-certificate) has equality at a noncommuting pair precisely under the same tests **and $p=1$**, since nonzero skew singular values occur in pairs and more than one pair makes the norm comparison strict.

## Example, outside cases and work

Use $A=I_6$. The first two planes each have a rank-one line of length $3/4$ on a diagonal for task one and length $2/3$ on the horizontal for task two. The last two coordinates are common axes with respective lengths $(1/3,1/4)$ and $(1/2,1/3)$. Give each active singular direction one private column. The Grams fail to commute on four dimensions. Neither product has a flat spectrum. There are four nonzero singular values of $K$, all $1/8$. The deterministic contacts are
$$
                      \beta\{(3/2,0),(3/4,2/3),(0,4/3)\}.
$$
At second excess $\beta/3$ the conditional minimum first excess is $9\beta/8$ by (3). It is strictly below every deterministic policy at that ceiling. Charge 168 scalar bits, plus one bit in the conditional construction.

* Fill the missing eigenline of the second Gram in each plane with eigenvalue $1/9$. Its least eigenvalue becomes $1/9$ and all four nonzero commutator singular values are $3/32$, still maximal. Only $(3\beta/2,0)$ remains. Fill task one's missing eigenlines as well with eigenvalue $1/16$. All four singular values are still maximal for the new widths, but there is no contact. These two examples take 192 and 216 scalar bits.
* Instead start with the original ranks and replace one first diagonal slope by $4097/4096$, keeping the length fixed. The smaller commutator singular value divided by the allowed maximum is $33562624/33562625$. Despite the small change, (1) is now strict for every policy. Strictness alone does not bound the practical size of the gap.

Compute the products and both full Grams, then the extreme eigenvalues and $K$. Test 2 also has a polynomial identity $KK^\top K=(\Delta_1\Delta_2/2)^2 K$. The check and paired bases use dense matrix products and spectral decompositions, with cubic arithmetic in the output dimension under standard dense numerical implementations. Exact equality requires exact algebra or certificates. No numerical tolerance is part of the test. The lift, sampling, dense transforms and ordinary decoder products are additional costs. These results give a price and distortion guarantee, without a measured speedup.

The [replay](check.py) checks these Grams, the contact coefficients and both nearby slopes by rational arithmetic. It also tests the necessity calculation on 48 frames with two orthogonal axial or diagonal-line columns in four coordinates. Of 1,680 ordered noncommuting pairs, 384 attain the trace price in those axes and all satisfy the predicted singular-value rule. These counts are for a finite comparison family, with no claim of model prevalence. [Transcript](check.txt)

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/commutator
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
