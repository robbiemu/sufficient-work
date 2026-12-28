# Support prices at arbitrary amplitudes on reducing planes

Internal Codex AI argument for [weighted support (P)](../../plans/weighted-planes.md). Independent review pending.

Let $M,N$ be real matrices with the same output coordinates and arbitrary private widths. Suppose the output space decomposes orthogonally into planes $E_i$ and a remainder. On $E_i$ the left Grams are $a_i^2 u_i u_i^\top$ and $b_i^2 v_i v_i^\top$, where $a_i,b_i>0$ include any positive objective multipliers. The unit vectors satisfy
$$
c_i=\langle u_i,v_i\rangle\in(0,1),\qquad
s_i=\sqrt{1-c_i^2},\qquad w_i=c_i+s_i-1.
$$
Both Grams preserve every plane and commute on the remainder. Thus the remainder splits into common eigenlines, including any unused dimensions. Endpoint angles can be put there.

Write $e(M)=\sum_{jk}|M_{jk}|-\|M\|_*$, and likewise for $N$. **For all these spectra, angles and axes,**
$$
                  e(M)+e(N)\ge\sum_i\min(a_i,b_i)w_i.             \tag{P}
$$
At equality the two costs are exactly those of assigning each plane to a task of smaller priced amplitude, with either choice allowed at ties. The proof gives a cost for each singular direction in its own plane. It uses the [complementary bound](../diagonal-cost/README.md) under its [checked hypotheses](../../reviews/second-cost/review.md).

## A bound for one matrix

Let $t_{ji}=\|\Pi_{E_i}e_j\|^2$ be the squared mass of coordinate axis $e_j$ on plane $i$. For a line $u$ in that plane define
$$
 z_{ji}(u)=|\langle e_j,u\rangle|^2/t_{ji},\qquad
 g(z)=\sqrt z+\sqrt{1-z}-1,\qquad
 H_i(u)=\frac12\sum_j t_{ji}g(z_{ji}(u)).
$$
Use unit representatives and ignore zero masses. We claim
$$
                          e(M)\ge\sum_i a_i H_i(u_i).              \tag{1}
$$

In the proof include the common eigenlines as additional indices. Use their squared masses for $t_{ji}$, set $a_i$ equal to the singular value there and set $z_{ji}=1$ on active lines and $0$ on inactive ones. These terms have zero cost. On the planes abbreviate $z_{ji}(u_i)$ to $z_{ji}$. For one row suppress $j$ and write
$$
 \sum_i t_i=1,\qquad p=\sum_i t_i z_i,\qquad
 D=\sum_i a_i t_i z_i,\qquad L=\sqrt{\sum_i a_i^2t_i z_i}.
$$
These last three quantities are the image projector diagonal, the diagonal of $(MM^\top)^{1/2}$ and the row length, respectively.

Put $h(z)=\sqrt{1-z}/(1+\sqrt{1-z})$. The scalar step is
$$
 \sum_i t_i\big[1+\sqrt{z_i}(h(z_i)-h(p))\big]^2\le1,             \tag{2}
$$
with equality only when every positive mass has $z_i=p$. At $p=1$ this is automatic. For $0\le p<1$ bound the squared bracket as a function of $z$ by
$$
                1+2\sqrt p\,h'(p)(z-p).
$$
Indeed set $x=\sqrt p$, $y=\sqrt z$, $r=\sqrt{1-p}$, $s=\sqrt{1-z}$. The upper bound minus the squared bracket, multiplied by $(1+r)^2$, equals
$$
       2(s-r)(x-y)+(s-r)^2\left[\frac{x}{r}
                                  +\frac{2y-1+s}{1+s}\right].
$$
Both terms are nonnegative since $y+s\ge1$, and the first is positive when $z\ne p$. Averaging the affine bound proves (2).

The identity $g(z)=\sqrt z-z+z h(z)$ and Cauchy–Schwarz using (2) now give
$$
 \begin{aligned}
 \sum_i a_i t_i g(z_i)
 &=\sum_i a_i t_i\sqrt{z_i}
     \big[1+\sqrt{z_i}(h(z_i)-h(p))\big]-(1-h(p))D\\
 &\le L-D+h(p)D .                                                  \tag{3}
 \end{aligned}
$$
Sum over rows. The sum of $L-D$ is bounded by $e(M)$ since $\sum_j D_j=\|M\|_*$ and each absolute row sum bounds its length. The sum of $h(p)D$ is bounded by $e(M)$ by [the complementary estimate (1)](../diagonal-cost/README.md). Dividing by two proves (1).

If (1) is tight, every row has equality in (3). All positive masses in the row have the same $z_i=p$. For $p=0$ this is immediate, and for $p>0$ we have $L>0$, so (2) must be tight. In the latter case equality in Cauchy–Schwarz also forces the same $a_i$ on all those masses.

## The two costs on one plane

Measure distance between lines in the plane modulo a right angle. This is the circle distance with period $\pi/2$, valued in $[0,\pi/4]$. Set $f(\theta)=\cos\theta+\sin\theta-1$ there. In $H_i(u)$ the summand $g(z_{ji}(u))$ equals $f$ of the distance from the projected axis to $u$. The distance between $u_i,v_i$ is the folded principal angle $\phi_i$, with $f(\phi_i)=w_i$.

For projected-axis distances $\theta,\psi$ to these two lines, $\theta+\psi\ge\phi_i$. Since $f$ is strictly increasing and strictly concave from zero, $f(\theta)+f(\psi)\ge w_i$, with equality only at $(0,\phi_i)$ or $(\phi_i,0)$. Indeed one can decrease the arguments to sum to $\phi_i$ and minimize on that segment at the endpoints. As $\sum_j t_{ji}=2$, this gives
$$
                     H_i(u_i)+H_i(v_i)\ge w_i .                    \tag{4}
$$
Apply (1) to the two products, lower both coefficients on each plane to their minimum and use (4). This proves (P). A zero objective multiplier gives the trivial bound by nonnegativity.

## Why contacts have whole-plane costs

At equality in (P) all the inequalities just used are equalities. In plane $i$ every nonzero projected axis lies on one of $u_i,u_i^\perp,v_i,v_i^\perp$, where the perpendiculars are within that plane. Let the total squared masses on these four lines be $\delta,\delta',\nu,\nu'$. The sum of the outer products of the projected axes is the plane identity. In the $u_i,u_i^\perp$ frame its off-diagonal entry gives $c_i s_i(\nu-\nu')=0$ up to sign. The diagonal entries then give $\delta=\delta'=1-\nu$. Thus
$$
 H_i(u_i)=(1-\delta_i)w_i,\qquad H_i(v_i)=\delta_i w_i,
 \qquad 0\le\delta_i=\delta\le1.
$$
Lowering the coefficients forces $\delta_i=1$ if $a_i>b_i$ and $\delta_i=0$ if $a_i<b_i$.

Consider any axis projecting onto the line $u_i$ with positive mass. Its two projector diagonals must be $1,c_i^2$ by row equality in (3) for each product. Thus every other positive mass in this row is on a plane $k$ along $u_k$ with $c_k=c_i$. No common eigenline has the second diagonal fraction $c_i^2\in(0,1)$. Both diagonals are positive, so row equality also forces $a_k=a_i$ and $b_k=b_i$. The entire unit mass of the row lies in one group of equal triples $(a_i,b_i,c_i)$. Therefore $\sum_{i\in G}\delta_i$ in each such group $G$ is the integer number of these rows. Assign that many whole planes in $G$ to the second cost and the rest to the first. This gives exactly $e(M),e(N)$, even if individual $\delta_i$ were fractional.

Conversely choose axes on each plane aligned with the line of the task paying zero there. Use the common eigenlines on the remainder and private rotations isolating each active direction in its own column. The other task pays exactly its scale times $w_i$.

## Conditional randomized frontier

Use the [free-transform in-range ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula). Let $C_t=AB_t$ have operator norm at most one, with common $m\times k$ weight and private widths $n_1,n_2$. Use common orthogonal output, private orthogonal input and common invertible inner transforms. Require adjacent rounding in range, the prescribed scalar means, one reused weight and correct product means conditional on each supplied mode. In the transformed coordinates define $E_t$ as expected squared Frobenius loss less $\|C_t\|_*-\|C_t\|_F^2$. For each conditional mode the integer product entries satisfy $Z^2\ge |Z|$, so its excesses dominate the corresponding entrywise excesses.

Write $A_i,B_i$ for the unpriced plane scales. At each $\lambda>0$ apply (P) to $a_i=A_i$, $b_i=\lambda B_i$, using homogeneity and then averaging over modes. Hence $E_1+\lambda E_2\ge\sum_i\min(A_i,\lambda B_i)w_i$. In second, first excess coordinates start at $(0,\sum_i A_iw_i)$. In decreasing order of $A_i/B_i$ add $(B_iw_i,-A_iw_i)$. Interpolate linearly at the unconditional second excess ceiling and continue at zero after the last point. A negative ceiling is infeasible. Each declining edge is supported at its switch price, proving the lower bound.

Whole-plane assignments attain the vertices by the [partial identity construction](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family). The active axes lie in the weight image. Extend there first, lift through the weight and complete the inner basis by scaling kernel vectors to keep both private inputs in range. This makes the weight a deterministic partial identity. Adjacent private rounding gives the required second moments. Mix adjacent vertices using one supplied mode bit in addition to $2k(m+n_1+n_2)$ scalar bits. Real transforms are free.

Deterministic contact on a declining edge requires equality at the positive switch price, hence exactly the whole-plane costs in switch order with any subset of ties. This also covers infima. Along any sequence approaching such contact both nonnegative excess gaps over the entrywise bounds must vanish. Take a convergent subsequence of the outer orthogonal transformations and apply the equality argument to the limiting matrices.

## A tie with fractional masses

Take four planes with
$$
 (c_i,s_i)=(3,4)/5,\ (3,4)/5,\ (5,12)/13,\ (7,24)/25,\qquad
 A=(3/4,3/4,1,1/4),\qquad B=(1/2,1/2,1/4,1).
$$
At price $3/2$ mix the first two planes using coefficient rows $(3,4)/5$ and $(-4,3)/5$. Use the first row on the two $u$ lines and their perpendiculars, the second on the two $v$ lines and their perpendiculars. These four axes are orthonormal since the angle is common. Rotate the two tied private directions by the same coefficient rows on both products. Align with $u_3$ and $v_4$ on the last two planes. The resulting $\delta$ list is $(9/25,16/25,1,0)$, giving one whole tied plane on each cost.

The excess points in order are
$$
 (0,629/650),\quad(1/13,33/50),\quad(18/65,9/25),\quad
 (31/65,3/50),\quad(233/325,0).
$$
The middle point is the mixed-basis contact above. The point $(23/130,51/100)$ halfway between the second and third points requires randomization for contact. This leaves the minimum deterministic excess away from contacts open. Does rotating at most one plane between whole-plane assignments attain that minimum? The result concerns this reducing family in the stated scalar model, within the [wider finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay

From the repository root with Python 3.11 and assertions, run

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/weighted-global
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
