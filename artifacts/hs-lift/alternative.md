# Prescribing the unobserved test rows

For any pair of tables in the [first flat call](marginals.md#the-physical-request),
let $H,K$ be their normalized orthogonal matrices including the public
input signs. Write $U=KH^\top$ and put
$$
      a^2=s_0/(MW_N),\qquad
      G=\max(1,|f|),\qquad b=\beta\sqrt d,\qquad
      q=\left\lceil d a^2(G^2+2b^2)\right\rceil .
$$
Omit **any** $q$ test rows together with their copies and halvings.
There is a common answer to all remaining flags, including every
public measurement, with one shared packet input. The two test
magnitudes coincide exactly on all retained rows. One can prescribe
the relative signs there as well.

The [promised-bin estimate](marginals.md#exact-common-means)
gives $q\le 1+27d/W_N$ since $b\le1$. The number of possibly
conflicting physical bits in the **full** word is
$O(q(1+\log(1/\tau)))=o(d)$ with the
[single test register](../hs-flags/clipping.md#just-bounded-products).
This bound does not reach the $\lfloor N^{3/4}\rfloor$ error budget.
The omitted rows are chosen before constructing the common input.
In particular the conclusion covers arbitrary adaptive observations
restricted to a fixed retained list and all public flags. With
$E=\lfloor N^{3/4}\rfloor$ errors on each side, one may also read
up to $2E$ distinct individual bits on the omitted rows adaptively.
Start with the two complete error-free words and, on first reads of
disagreements, alternate which word to copy. Repeat answers on later
reads. At most $E$ bits have to change in either word to realize
the path. Choosing the omitted list after seeing the public flags
is outside this claim.

## A vertex of the three boxes

Use the [vertex argument for clear replies](clear.md#a-vertex-after-imposing-the-requested-zeros)
with both test boxes. Let $T$ denote the retained rows. On the packet
input $v$ impose
$$
 (Hv)_i=\sigma_i(Kv)_i\quad(i\in T),
 \qquad
 G\|v\|_\infty\le1,\qquad b\|Hv\|_\infty,b\|Kv\|_\infty\le1 .
$$
Here the $\sigma_i$ are arbitrary fixed signs. The equalities leave
dimension at least $q$. At a vertex of this nonempty compact polytope,
at least $q$ box constraints are tight. Otherwise some nonzero
direction preserves the equalities and all tight constraints, so a
small step in either direction is feasible. By orthogonality,
$$
      q\le G^2\|v\|^2+b^2\|Hv\|^2+b^2\|Kv\|^2
        =(G^2+2b^2)\|v\|^2.
$$
Thus $\|v\|^2\ge da^2$ and the repeated packet supplies $S/W_N$.
Set the free register to zero. The boxes enforce both input and
residual bounds and both test bounds. Clear all tiny internal
registers and use common flags on every retained test and every
public measurement. Only the omitted rows can conflict. Each has
a constant number of [copies per level](../hs-actions/flags.md#parameters-and-the-common-construction)
and only $O(1+\log(1/\tau))$ levels before both magnitudes are at
most $\tau$.

## A singular value test for the full list

Fix any diagonal sign matrix $D$. A **complete common reply with
no errors** exists if, for some $s\ge0$, the number of singular
values of $H-DK$ at most $s$ is strictly greater than
$$
              d a^2\big(G^2+2b^2+b^2s^2/\tau^2\big).
$$
Indeed restrict $v$ to the span of the corresponding right singular
vectors. Impose the same three boxes and a fourth box
$b\|(H-DK)v\|_\infty\le \rho\tau$, where $\rho<1$ is sufficiently
close to one that the displayed inequality still holds with
$\rho\tau$ in place of $\tau$. The fourth box contributes at most
$b^2s^2\|v\|^2/(\rho\tau)^2$ to the count of tight bounds at a
vertex. The same comparison therefore gives $\|v\|^2\ge da^2$.
The test magnitudes differ by less than $\tau$ at every level, so
the [common flag rule](whole.md#from-the-draw-to-all-physical-bits)
applies everywhere.

For $s=0$ one can use the non-strict bound $\dim\ker(H-DK)\ge q$
by the original vertex argument. For example, if $U=KH^\top$
exchanges coordinates in disjoint pairs, positive signs leave
dimension $d/2$, enough for the complete reply. More generally,
changing $r$ column signs of the second table changes the rank of
$H-K$ by at most $r$. Thus even after those
changes $d/2-r\ge q$ suffices. When $U$ cyclically shifts all the
labels in a single cycle, any fixed signs leave dimension at most
one for the full list. The zero-singular-value test alone gives no
conclusion in that example.

## A local minimum with few mismatched pairs

Here is a related rank bound when no exceptional set is fixed.
It holds for arbitrary real orthogonal $H,K$ and any polyhedron,
including the three boxes above. Fix a factor $R>1$ and define
$$
 F(x,z)=\begin{cases}
 (1-1/R)z^2-(R-1)x^2 & R|x|<|z|,\\
 (1-1/R)x^2-(R-1)z^2 & R|z|<|x|,\\
 (|x|-|z|)^2 & \text{otherwise}.
 \end{cases}
$$
Take $t\in(0,1)$ close enough to one that
$$
 c=R+R^{-1}-2-\frac{1-t}{1+t}>0,
 \qquad 0\le\eta<c(1-t^2).
$$
For any fixed $g$, at any local minimum of
$$
      \sum_i F((Hv)_i,(Kv)_i)+\eta\|v-g\|^2
$$
let $I,J$ index the first and second cases, $B$ the remaining rows
and $m$ the rank of the active constraints. Then
$$
                        \max(|I|,|J|)\le m .                        \tag{1}
$$

Keep the quadratic expressions on $I,J$ and on $B$ use
$(x_i-\sigma_i z_i)^2$ with a sign making this equal to
$(|x_i|-|z_i|)^2$ at the minimum. This gives a local upper bound
touching at the minimum, so the new quadratic also has a local
minimum there. Indeed in the first case the difference between the
absolute-value square and $F$ is $R(|x|-|z|/R)^2$, and likewise in
the second case. This handles both zero pairs and boundary ratios.

Write $P_L$ for coordinate projection on $L$ and $D$ for the diagonal
with entries $\sigma_i$ on $B$ and zero elsewhere. For $u$ supported
on $I$ use the direction $H^\top w$ where
$$
                   w=(I_d-tDU)^{-1}u .
$$
The inverse exists by contraction. We have $w_I=u_I$, $w_J=0$,
$P_Bw=tDUw$ and hence
$$
 (1-t^2)\|w\|^2\le\|u\|^2,\qquad
 \|P_{I\cup J}Uw\|^2=\|u\|^2-(1-t^2)\|P_BUw\|^2\le\|u\|^2 .
$$
The quadratic coefficient along this direction is at most
$$
 \begin{aligned}
 &-(R-1)\|u\|^2+(1-1/R)\|P_I Uw\|^2+
                    (1-t)^2\|P_B Uw\|^2+\eta\|w\|^2\\
 &\hspace{18mm}\le\left(-c+\frac{\eta}{1-t^2}\right)\|u\|^2 .
 \end{aligned}
$$
Here we dropped the nonpositive term on $J$. The bound is strictly
negative for every nonzero $u$. The resulting space of directions
has dimension $|I|$. The directions preserving all active
constraints have codimension $m$ and allow small steps of both signs.
The quadratic coefficient must be nonnegative on those directions.
This proves $|I|\le m$, and exchanging the bases gives (1).

For instance, take $1<R<2$, $0<\eta<\min(1,c(1-t^2))$, and just
the three boxes above. Choose $g=(10a/\eta)\varepsilon$ for a sign
vector $\varepsilon$ whose two images have peak at most
$3\sqrt{\ln(100d)}$. The sign tail bound on the $2d$ unit rows
gives such a choice, and $g$ fits the boxes eventually because
$aG=o(1)$ and $a^2\ln d=o(1)$. At a global minimum compare with
$v=\eta g/(2+\eta)$, using $0\le F(x,z)\le x^2+z^2$. This gives
$$
 \|v-g\|^2\le \frac{2}{2+\eta}\|g\|^2,\qquad
 a\sqrt d\le\|v\|\le 2\|g\|.
$$
For the lower bound use $1-\sqrt{2/(2+\eta)}\ge\eta/10$.
Thus the packet length holds, and the tight constraints have rank
at most $(G^2+2b^2)\|v\|^2=O(q)$ for fixed $R,t,\eta$. Outside
$O(q)$ rows the common flag rule now has a strict ratio margin.

The factor two in $|I|+|J|\le2m$ can be attained. Take $U$ exchanging
two coordinates, $x=Hv=(0,1)$, the single constraint $x_1=0$,
$\eta>0$ as above and $Hg=(0,1+2(1-1/R)/\eta)$. Locally the sum of
the two terms of $F$ is $2(1-1/R)x_2^2-2(R-1)x_1^2$, so $x$ gives
a local minimum on the line and both rows violate the ratio.

## Removing the input factor for sparse correlations

Suppose each row and column of $U$ has at most $(\ln d)^{o(1)}$
nonzero entries. In the preceding application with $1<R<2$ the
number of exceptional rows drops to $O(da^2)$ **even when $G$ is
large**. The set is chosen by the proof. This conclusion concerns
the ratio criterion, with no prescription of relative signs.

To see this, keep $R,t,\eta$ fixed and write
$\delta=c-\eta/(1-t^2)>0$. Let $P$ project orthogonally onto the
span of all active box normals in the input basis. Let $Q$ be the
symmetric matrix of the touching quadratic in that basis, including
the term with $\eta$. It has norm at most $4+\eta$, since each
two-variable quadratic has norm at most two and
$v\mapsto(Hv,Kv)$ has norm $\sqrt 2$. For $i\in I$ put
$$
            p_i=H^\top(I_d-tDU)^{-1}e_i .
$$
We proved $p_i^\top Qp_i\le-\delta$ and
$\|p_i\|\le1/\sqrt{1-t^2}$. The form is nonnegative on
$(I_d-P)p_i$, a feasible two-sided direction. Subtracting the two
values and bounding by $2\|Q\|\|p_i\|\|Pp_i\|$ gives
$$
           \|Pp_i\|\ge \frac{\delta\sqrt{1-t^2}}{2(4+\eta)}
                    =:\kappa >0 .
$$

Let $P_0$ project onto just the tight input coordinates. They number
$O(da^2 G^2)=O(d/W_N)$. In the geometric series for $p_i$, truncate
at a fixed degree $k$ so large that $t^{k+1}/(1-t)<\kappa/4$.
Before applying $H^\top$ the truncated vector has bounded norm and
support at most $(\ln d)^{o(1)}$, since each step grows support by
at most that factor. Flatness of $H$ bounds the peak after applying
$H^\top$ by $(\ln d)^{o(1)}/\sqrt d$. Thus
$\|P_0p_i\|<\kappa/2$ eventually. The remaining projection $P-P_0$
has rank at most the number of tight output bounds, which is at
most $2b^2\|v\|^2=O(da^2)$. Consequently
$$
 |I|\kappa^2/4
 \le \|(P-P_0)H^\top(I_d-tDU)^{-1}\|_F^2
 \le \frac{\operatorname{rank}(P-P_0)}{(1-t)^2}
 = O(da^2).
$$
The same argument with $U^\top$ bounds $|J|$. In particular, if
no output constraint binds at this minimum, all flags can agree.
For the initial call the remaining question is whether the choice
of signs or the special box constraints can avoid a loss of order
$d/W_N$ in the general case.
