# Independent check of the mixed principal cosine bound

**Supported under the stated assumptions.** This internal Codex AI review checks
[the row proof](../../axes/flat-rows/README.md) at SHA-256
`b6bf8957948245f654e4c83af9fa64f0867b45444c5ff636b7a0ee03caf66281`,
source manifest `6b3f4c79843e66b77518620149b796717f226b5cba2acd4b57f9b7bc14c7719a`.
The [input hashes](inputs.sha256) pin the references. I reproduced the submitted transcript and checked the polynomial inequalities independently. The all-rank comparison holds at every choice of axes under the restriction on **ordinary** cosines. It proves [the weighted target (P)](../../plans/weighted-planes.md) for the specified family with at most one larger singular value per product.

## From rank to a single coordinate

Fix a threshold with $d$ retained pairs. Write $H_j=(a_jb_j^\top+b_ja_j^\top)/2$ for the scaled row contribution and $q_j$ for the trace of its positive part. The two scaled frames have cross-Gram $I_d$, so $\sum H_j=I_d$. On the span of $a_j,b_j$ the possible nonzero eigenvalues are $(a_j^\top b_j\pm\|a_j\|\|b_j\|)/2$. Even for dependent vectors the plus sign gives $q_j$, possibly zero. Let $E$ project off the positive eigendirections of the $k$ terms with $q_j>1$. Then
$$
d-k\le \operatorname{tr}E=\sum_j\operatorname{tr}(EH_j)
\le \sum_{q_j\le1}q_j .
$$
This works for coincident directions as well. Integrating the resulting bound on $\sum\min(1,q_j)$ pays $\sum\lambda_i$. The plane masses sum over rows to two on an interior pair and one on a common line. The signed products sum to $c_i$. Thus (2) pays $1+c_i+s_i$ for an interior pair and two for a common line. Each unmatched or orthogonal line costs one. This gives (1) even for unequal ranks.

With $t=0$ the surviving projection is a weighted root mean square of $s_i$, ones on the surviving single lines and zeros elsewhere. With $t>0$ the split at $\mu$ adds at most $\mu$ and the surviving arithmetic-geometric mean terms have coefficients $(\lambda_i-\mu)_+/c_i$. Distributing $z/2-\mu$ across all masses is safe since $\mu\le2t/5\le\min(x,y)/2$. Single lines then receive at least $(m+1/m)/2$ for $m=\max(x,y)$. Scaling a plane component to unit length yields (3).

For $c=1$ the claimed square identity holds and $k\le1/4$. For $x\le y$, $(x-y)^2\le y^2(1-x)^2$, so the first square pays the subtraction. For $c\le\mu$ the coefficient $c/m-h$ is nonnegative. Using $XY\ge-(1-c)/2$ leaves the stated expression, decreasing up to $m=1$ because $t\ge c$. Its value there is
$$
t/2-\mu-c/2+(1+c)h/2\ge t/2-5\mu/4\ge0 .
$$

## Determinants

For $\mu<c\le3/5$ I obtain the matrix in the note by replacing $j$ with $j(X^2+Y^2-2cXY)/s^2$ in twice the slack. Expanding its determinant gives
$$
ts^2\det M=(s^2+jz)(1-kz/2)
+t\big[(j-ch)^2-h^2+k(1+c)(j+(1-c)h)\big].
$$
Since $j-ch=-l$, this is (4). For $t\le48/73$, $k\le1$ and $z\le1+t<2$. At $x\ne y$ the unequal diagonals keep the matrix nonzero throughout scaling toward zero. It starts positive definite at sufficiently small scale. A zero trace with nonnegative determinant would force the zero matrix. Continuity gives the result at $x=y$ by decreasing one coordinate. Scaling only decreases $\mu$ in this branch.

When $v\le u/16$, $\mu/c\le u(1+u^2)/256\le10/6912$. The decreasing factor $(1-2u-u^2)/(1+u^2)$ takes values $31/109$ and $1/5$ at $u=3/10$ and $1/3$. After subtraction of $1/8$ these suffice for the two bounds on $(l-h)/u$. For $u\ge3/10$, $2h-k(1+c)\ge 2+3/5-1/200-(1+109/60)/4>9/5$. In the smaller range $2u\ge c$ gives at least $99/100$. Both products beat $25/192$ after the factor $u$ is removed, and $2vz\le25u/192$.

For the remaining lower branch write $r=r_*$. Substituting $z=(1+c)(1-r)-w$ and $\mu=1-s-cr$ gives
$$
(z-s)^2-2\mu z=w^2-2cw+2rw+s^2r^2,\qquad
L=A+k(w+(1+c)r).
$$
Combining the linear terms in $w$ uses $t-c=-c(1-uv)r/(u+v)$, valid also at $r=0$. This gives (5). The coefficient $Ls^2$ is positive. The determinant in (6) has quadratic coefficient $-k^2c^2$ in $z$, so the two endpoints suffice.

Above $48/73$ the capped branch starts afresh at $\mu=1/4$. No continuity across the jump is needed. Here $k=0$ when $c>\mu$. The first diagonal is positive from $z\ge2\sqrt t>3/2$. Completing the square gives (7) with a concave remainder in $t$. At $t=81/100$ the comparison for the center of the square follows from
$$
(31/20-81/181)^2-1-(81/181)^2=1101/72400>0.
$$
The derivative comparison in the note extends this to one. The minimum over feasible $z$ occurs at $x=y=\sqrt t$ in this last interval. Both eigenvalues there have derivative in $\sqrt t$ at least $5/4-100/81>0$.

## Independent polynomial check

The [check](check.py) evaluates (6) from its rational definition. It imports no part of the submitted calculation. Put $K=2uD$. For $z=0,1+t$, numerator degree bounds in $(u,v)$ follow by clearing these denominators.

| Quantity | Denominator | Numerator degrees at most |
| --- | --- | --- |
| $k$ | $K$ | $(2,2)$ |
| $L$ | $KD$ | $(2,4)$ |
| $d$ | $CD$ | $(2,2)$ |
| $A$ | $KC$ | $(4,2)$ |
| $R$ | $DC^2(u+v)$ | $(5,3)$ |
| $L+R$ | $KDC^2(u+v)$ | $(7,5)$ |

In $R$ the factor $c$ cancels $2u$ from the denominator of $A$. The determinant times $(KDC^2(u+v))^2$ has degrees at most $(14,10)$. For $L+2d$ use denominator $KDC$ and numerator degrees $(4,4)$. The first term then needs a further factor $C(u+v)^2$ after including $Ls^2$.

The four domains in the note cover all cases. Indeed $c\ge1/4$ implies $u\ge1/8$, and $c\le1/4$ gives $u\le1/(4+\sqrt{15})<16/125$. When $u\le v$ and $c>\mu$, $u>64v^2/73>7v^2/8$. At $v\ge9/32$ the top half of that interpolation interval has $u\ge9/64>16/125$. The check reverses both unit parameters. After substitution the first two domains have degree bounds $(24,10)$, the other two $(38,14)$ since $u$ has degrees $(2,1)$ and $v$ has degrees $(1,0)$ there. The two upper remainders times $C^2(2u)^2$ have degree at most eight. The eigenvalues times $2u(C\pm2u)$ have degree at most four.

For each unit-square polynomial $P$ with degree bounds $(n,m)$ the script reconstructs
$$
(1+p)^n(1+q)^m P\left(\frac p{1+p},\frac q{1+q}\right)
$$
by exact Lagrange interpolation on positive integer nodes $1,\ldots,n+1$ and $1,\ldots,m+1$. The degree bounds make this an identity. Two extra evaluations check the implementation. All 3,468 power coefficients are nonnegative, including 220 zeros. This proves positivity or equality on the closed square by continuity. The cleared denominators are positive wherever the physical branch requires them.

## Complementary axes and the shared factor

On each principal plane $P+Q-I$ has eigenvalues $\pm c$ and $P-Q$ has eigenvalues $\pm s$. Each remaining coordinate in the principal decomposition contributes one to their combined nuclear norms. Subtracting the ambient dimension gives $2F$. For a given axis the two column lengths are half the norm of the sum and difference of the reflected unit vectors. Their sum minus one is $f$ of half the acute line angle. The line triangle inequality through the axis and subadditivity of the capped concave $f$ give the claimed symmetric test. Complementing one space interchanges the interior cosine and sine lists by compression of $I-P$ to the other space. Thus the second test works when every interior cosine is at least $4/5$ and the chosen complement costs no more at those axes.

I used the [leading-line estimate](../../axes/polar-support/README.md) under its [reviewed hypotheses](../leading-charge/review.md). Clipping the single larger scale $A$ to $a$ leaves left Gram $a^2P_S$. Subtracting the nuclear baseline gives $aD(S)+(A-a)f(\eta)$ as a lower bound. At a threshold with just a line on one side, either its capped charge is maximal or moving it to a nearest axis costs $\eta$. Splitting an opposite rank-$d$ frame at that axis gives two nuclear norms summing to $d-1+q+\sqrt{1-q^2}$ for axis projection length $q$. The frame's row sum dominates this. For two isolated lines move both. Empty spaces cost zero. When both images are full use (1).

On the reducing planes with $0<c_i\le3/5$ and zero products elsewhere, the selected cross-Gram at each level retains exactly the jointly active pairs. Integrating gives the minimum priced scale on each plane, even if the two largest scales occur on different planes. A positive price scales the entrywise excess linearly. A zero price makes (P) immediate.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md), conditional product means and integrality give $\mathbb E Z^2\ge|\mathbb E Z|$ entrywise for each mode. The resulting excess over the separate nuclear-minus-squared-Frobenius floors supports the polygon at all prices. All active planes lie in the shared factor's image since the two active lines span each plane. Align the desired lines, isolate private singular columns, lift an image basis and scale a kernel basis to put both private inputs in range. This yields a common deterministic partial identity. The active inputs are in range by the **unpriced** operator norm bound of one. Adjacent unbiased ternary rounding attains $\mathbb E Z^2=|\mathbb E Z|$. Free supplied transforms and $2k(m+n_1+n_2)$ scalar bits plus one mode bit suffice for mixtures of neighboring vertices under an unconditional budget.

I enumerated the eight assignments in the three-plane example. Their supporting prices are $2,1,2/3$ at the successive edges. At $4/3$ the minimum is $527/975$, beating the common minimum estimate by $1/15$. This resolves the randomized support for this subclass. General (P), exact deterministic interior values and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Equality and a nearby failure of the cap

In nine dimensions take $S=\langle e_1,e_3,e_5,e_6,e_7\rangle$ and
$$
T=\left\langle(3e_1+4e_2)/5,\ (16e_3+63e_4)/65,\ e_5,\ e_8\right\rangle .
$$
Here $D(S)=0$ and $D(T)=F=8/13$. The only positive $B$ values occur on $e_1,e_3,e_5$ and are $1/4,16/65,1/4$. The two thresholds account for both tilted lines and the common line despite the unequal ranks.

The cap in (2) fails already at $c=5/8$. On the internal bisector $X^2=Y^2=13/16$ and $B=1/4$. The charge is $(163-3\sqrt{39})/80$, strictly above $z=\sqrt{13}/2$ since $\sqrt{39}<25/4$ and $\sqrt{13}<577/160$. The summed inequality still holds for this pair of lines. Can a variable cap cover this cosine together with very small cosines?

## Replay

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/flat-rows
d=artifacts/tc-followup/reviews/flat-rows-check
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
for directory in "$p" "$d"
do
  (cd "$directory" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$directory/check.py" | diff -u "$directory/check.txt" -
done
~~~
